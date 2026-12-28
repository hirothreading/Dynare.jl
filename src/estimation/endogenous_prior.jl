# The option endogenous_prior of the estimation command (Christiano, Trabandt and Walentin, 2011): the prior of the parameters is multiplied by a
# density of the variances of the observed variables in the model, around those of the data.
#
# Ported from MATLAB Dynare 7.2 (Dynare Team, GPL-3+): matlab/estimation/endogenous_prior.m, its call in matlab/estimation/dsge_likelihood.m (lines
# 834-840) and the checks of matlab/estimation/dynare_estimation_init.m.
#
# How it enters the estimation: as for a DSGE-VAR (dsge_var.jl), the observations are wrapped in a type, `EndogenousPriorSample`, and the
# methods below add the term to the log posterior: the mode searches, the Hessian, the MCMC and mode_check call `newrat_objective` and
# `DSGELogPosteriorDensity`. The likelihood of the other estimations isn't touched.

"""
    EndogenousPriorSample(observations)

The observations (variables × periods) of an estimation with `endogenous_prior`, with the moments of the data that endogenous_prior.m computes at each
evaluation (they don't depend on the parameters): `T`, the number of observations after the last missing one, `Fhat`, the variances of the observed variables, `Shat`,
the sampling uncertainty of these variances (the long-run variance of the squared deviations, two lags). MATLAB's error if fewer than 10
observations follow the last missing one.
"""
struct EndogenousPriorSample <: AbstractMatrix{Union{Missing, Float64}}
    data::Matrix{Union{Missing, Float64}}
    T::Int
    Fhat::Vector{Float64}
    Shat::Matrix{Float64}
end
Base.size(s::EndogenousPriorSample) = size(s.data)
Base.getindex(s::EndogenousPriorSample, i::Int, j::Int) = s.data[i, j]

function EndogenousPriorSample(observations::AbstractMatrix)
    n, nobs = size(observations)
    first = 1
    last_missing = findlast(t -> any(ismissing, view(observations, :, t)), 1:nobs)
    if last_missing !== nothing
        # describe_missing_data.m: no_more_missing_observations
        first = last_missing + 1
        if first < nobs - 10
            println("\nestimation: There are missing observations in the data.")
            println("estimation: I am computing the moments for the endogenous prior only")
            println("estimation: on the observations after the last missing one, i.e. $first.")
        else
            println("\nestimation: There are too many missing observations in the data.")
            println("estimation: The endogenous_prior-option needs a consistent sample of")
            println("estimation: at least 10 full observations at the end.")
            error("estimation: The endogenous_prior-option does not support your missing data.")
        end
    end
    Y = Matrix{Float64}(observations[:, first:end])
    T = size(Y, 2)
    Y .-= sum(Y; dims = 2) ./ T
    Fhat = vec(sum(abs2, Y; dims = 2)) ./ T
    h = Y .^ 2 .- Fhat
    C(k) = h[:, k+1:T] * transpose(h[:, 1:T-k]) ./ (T - k)
    C1, C2 = C(1), C(2)
    Shat = C(0) + (1 - 1 / 3) * (C1 + C1') + (1 - 2 / 3) * (C2 + C2')
    return EndogenousPriorSample(Matrix{Union{Missing, Float64}}(observations), T, Fhat, Shat)
end

"""
    endogenous_prior_density(context, sample) -> Float64

The log density of the variances of the observed variables that the model implies at the parameters and the solution in `context` (endogenous_prior.m):
`n/2 log(T/2π) - log(det(Shat))/2 - T/2 (Fhat - Ftheta)' Shat⁻¹ (Fhat - Ftheta)`, `Ftheta` the unconditional variances of the observed variables, with their
measurement errors.
"""
function endogenous_prior_density(context::Context, s::EndogenousPriorSample)
    results = context.results.model_results[1].linearrationalexpectations
    # the unconditional variance, which the OccBin filter leaves elsewhere
    isempty(context.work.occbin.constraints) ||
        compute_variance!(results, context.models[1].Sigma_e, workspace(LinearRationalExpectations.VarianceWs, context))
    k = [context.symboltable[String(v)].orderintype for v in context.work.observed_variables]
    Ftheta = [results.endogenous_variance[i, i] for i in k]
    if context.work.likelihood.loglinear
        Ftheta ./= context.results.model_results[1].trends.endogenous_steady_state[k] .^ 2
    end
    Ftheta .+= diag(context.work.Sigma_m)
    d = s.Fhat - Ftheta
    return 0.5 * length(k) * log(s.T / (2π)) - 0.5 * log(det(s.Shat)) - 0.5 * s.T * dot(d, s.Shat \ d)
end

"""
    newrat_objective(context, sample::EndogenousPriorSample, varobs; ...)

The objective of the mode searches ([`newrat_objective`](@ref)) less the endogenous prior density. As in dsge_likelihood.m the contributions of the
periods, for newrat's outer product of the gradients, leave it out.
"""
function newrat_objective(context::Context, sample::EndogenousPriorSample, varobs; kwargs...)
    f = invoke(newrat_objective, Tuple{Context, Any, Any}, context, sample, varobs; kwargs...)
    return function (x)
        fval, code, penalty, dlik = f(x)
        code == 0 || return fval, code, penalty, dlik
        return fval - endogenous_prior_density(context, sample), code, penalty, dlik
    end
end

"The log posterior density with `endogenous_prior`: what `DSGELogPosteriorDensity(context, sample, varobs)` gives for an [`EndogenousPriorSample`](@ref)."
struct EndogenousPriorLogPosteriorDensity{P}
    problem::P
    sample::EndogenousPriorSample
end

DSGELogPosteriorDensity(context, sample::EndogenousPriorSample, obsvarnames) =
    EndogenousPriorLogPosteriorDensity(DSGELogPosteriorDensity(context, sample.data, obsvarnames), sample)

LogDensityProblems.capabilities(::EndogenousPriorLogPosteriorDensity) = LogDensityProblems.LogDensityOrder{0}()
LogDensityProblems.dimension(p::EndogenousPriorLogPosteriorDensity) = LogDensityProblems.dimension(p.problem)
LogDensityProblems.logdensity(p::EndogenousPriorLogPosteriorDensity, θ) = p(θ)

function (p::EndogenousPriorLogPosteriorDensity)(θ)
    lpd = p.problem(θ)
    return isfinite(lpd) ? lpd + endogenous_prior_density(p.problem.context, p.sample) : lpd
end

# the smoothers, on the observations
estimation_smoother!(context, θ, sample::EndogenousPriorSample, varobs, options::EstimationOptions; kwargs...) =
    estimation_smoother!(context, θ, sample.data, varobs, options; kwargs...)
posterior_smoother(context::Context, draws::AbstractMatrix, sample::EndogenousPriorSample, varobs; kwargs...) =
    posterior_smoother(context, draws, sample.data, varobs; kwargs...)

"""
    endogenous_prior_sample(context, options, observations) -> EndogenousPriorSample or observations

The [`EndogenousPriorSample`](@ref) of an estimation with `endogenous_prior`, after the checks; `observations` without the option. Errors of MATLAB:
`analytic_derivation`, `lik_init = 2` or 3. Not ported: `lik_init = 4` and 5 (MATLAB uses their initial variance in the place of the
unconditional one). `dsge_var` and the inversion filter of OccBin, whose objectives ignore the option in MATLAB, are errors too.
"""
function endogenous_prior_sample(context::Context, options::EstimationOptions, observations)
    options.endogenous_prior || return observations
    options.analytic_derivation && error("estimation: The analytic_derivation and endogenous_prior options are not compatible")
    options.dsge_var && error("estimation: endogenous_prior has no effect with dsge_var")
    lik_init = context.work.likelihood.lik_init
    lik_init in (2, 3) && error("estimation: Endogenous prior not supported with non-stationary models")
    lik_init == 1 || error("estimation: endogenous_prior with lik_init = $lik_init is not supported yet")
    !isempty(context.work.occbin.constraints) && context.work.occbin.inversion_filter &&
        error("estimation: endogenous_prior has no effect with the inversion filter of OccBin")
    return EndogenousPriorSample(observations)
end
