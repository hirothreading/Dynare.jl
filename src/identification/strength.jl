# The identification strength (Ratto and Iskrev, 2011): the information matrix of the parameters, and what follows from it for the parameters, the moments, the
# reduced form and the dynamic model. Ported from MATLAB Dynare 7.2 (Dynare Team, GPL-3): matlab/+identification/analysis.m (the identification strength),
# simulated_moment_uncertainty.m, and the parts of matlab/stochastic_solver/simult.m and matlab/moments/disp_moments.m that they use.

"""
    IdentificationDraws(; rng, prior, data, normals)

The random numbers of an `identification` command. The first draws are those of the lists, in the order in which MATLAB Dynare makes them (the tests give MATLAB's), the
following ones come from `rng`, with a fixed seed by default (so that a command always gives the same results; not MATLAB's numbers):

- `prior`: draws of the studied parameters from their priors;
- `data`: simulated samples of the observed variables (periods x variables) for the information matrix, one for each point analysed;
- `normals`: standard normal numbers (shocks x periods), one matrix for each replication of the simulated moments.
"""
Base.@kwdef struct IdentificationDraws
    rng::Random.AbstractRNG = Random.Xoshiro(20261228)
    prior::Vector{Vector{Float64}} = Vector{Float64}[]
    data::Vector{Matrix{Float64}} = Matrix{Float64}[]
    normals::Vector{Matrix{Float64}} = Matrix{Float64}[]
end

# the shocks that are drawn and the Cholesky factor of their covariance matrix (simult.m)
function drawn_shocks(Σ::Matrix{Float64})
    drawn = findall(!iszero, diag(Σ))
    return drawn, cholesky(Symmetric(Σ[drawn, drawn])).U
end

# the observed variables (obs: in declaration order) simulated from the steady state: periods x variables
function simulated_observed(dr::StochSimulDecisionRule, Σ::Matrix{Float64}, normals::Matrix{Float64}, obs::Vector{Int}, drop::Int)
    drawn, U = drawn_shocks(Σ)
    size(normals, 1) == length(drawn) || error("identification: $(length(drawn)) normal numbers are needed for each period, not $(size(normals, 1))")
    ex = zeros(size(normals, 2), size(Σ, 1))
    ex[:, drawn] = normals'*U
    return permutedims(simult_(dr.ys, dr, ex; order = 1, pruning = false)[obs, 2+drop:end])
end

next_normals(draws::IdentificationDraws, n::Int, periods::Int) = isempty(draws.normals) ? randn(draws.rng, n, periods) : popfirst!(draws.normals)
next_data(draws::IdentificationDraws, dr, Σ, obs, periods) =
    isempty(draws.data) ? simulated_observed(dr, Σ, randn(draws.rng, count(!iszero, diag(Σ)), periods + 100), obs, 100) : popfirst!(draws.data)

"""
    asymptotic_information(context, p, params, dr, obs, o, start, draws) -> matrix or nothing

The asymptotic information matrix of the parameters: the sum over the periods of the expectation of the second derivatives of minus the log likelihood of a sample
of `periods` observations, simulated at the point ([`likelihood_derivatives`](@ref)). The sample enters by the derivatives of the predicted state.

`nothing` where MATLAB has none, so that the moments are simulated instead ([`simulated_information`](@ref)): no `estimated_params` block or no priors (`dsge_likelihood.m`
and `prior_bounds.m` stop there), a likelihood that can't be evaluated, or a singular variance of the forecast errors (fewer shocks than observed variables): the univariate filter
that takes over there ends in MATLAB with an error or with a matrix, by the sign of a rounding error; the information is infinite. Also with `lik_init` 3 (the diffuse filter), 4 and 5, where MATLAB takes the
derivatives of the initial variance of the filter as zero: a wrong matrix. At orders 2 and 3 there is no such matrix.
"""
function asymptotic_information(context::Context, p::IdentificationParameters, params::Vector{Float64}, dr::StochSimulDecisionRule, obs::Vector{Int},
                                o::IdentificationOptions, bayesian::Bool, start::Vector{Float64}, draws::IdentificationDraws)
    bayesian && o.lik_init <= 2 && o.order == 1 || return nothing
    data = next_data(draws, dr, context.models[1].Sigma_e, obs, o.periods)
    observations = Matrix{Union{Float64, Missing}}(permutedims(data))
    before = context.work.likelihood
    given(x, default) = something(x, default)
    algo = given(o.kalman_algo, before.kalman_algo)
    context.work.likelihood =
        LikelihoodOptions(presample = before.presample, lik_init = o.lik_init, harvey_scale_factor = before.harvey_scale_factor, kalman_algo = algo > 2 ? 1 : algo,
                          use_univariate_filters_if_singularity_is_detected = false,
                          kalman_tol = given(o.kalman_tol, before.kalman_tol), diffuse_kalman_tol = before.diffuse_kalman_tol, riccati_tol = before.riccati_tol)
    try
        lb, ub = prior_bounds(context.work.estimated_parameters, o.prior_trunc)
        θ = params[invperm(p.perm)]
        all(lb .<= θ .<= ub) || return nothing
        ssws = SSWs(context, observations, context.work.observed_variables)
        reset_steady_state_start!(context, start)
        isfinite(loglikelihood(θ, context, observations, ssws)) || return nothing
        # the univariate filter leaves out an observed variable that the others determine: its contribution is zero
        algo == 2 && any(iszero, ssws.lik) && return nothing
        H = likelihood_derivatives(context, θ, observations, ssws; hessian = :asymptotic, mode = o.analytic_derivation_mode, steady_state_start = start).hessian[p.perm, p.perm]
        # a sum of positive semi-definite matrices, but for the rounding errors
        all(isfinite, H) && eigmin(Symmetric(H)) >= -sqrt(eps())*opnorm(H) || return nothing
        return H
    catch e
        # as MATLAB's try, but for faults of the program
        e isa Union{InterruptException, ModelFunctionsError, MethodError, UndefVarError, BoundsError, DimensionMismatch, KeyError, TypeError} && rethrow()
        return nothing
    finally
        context.work.likelihood = before
    end
end

"""
    simulated_moment_uncertainty(dr, Σ, obs, rows, nlags, useautocorr, periods, replic, draws) -> matrix

The covariance matrix of the moments `rows` over `replic` simulations of `periods` periods, the first 100 left out: the mean, the upper triangle of the covariance matrix
and the autocovariances at lags 1 to `nlags`. Ported from matlab/+identification/simulated_moment_uncertainty.m (Dynare 7.2). Difference, a fault: with
`useautocorr` MATLAB simulates the autocovariances also then, although the Jacobian is that of the autocorrelations; here the autocorrelations. At orders 2 and 3 the simulated model is, as in
MATLAB, the one of order 1.
"""
function simulated_moment_uncertainty(dr::StochSimulDecisionRule, Σ::Matrix{Float64}, obs::Vector{Int}, rows::Vector{Int}, nlags::Int, useautocorr::Bool, periods::Int,
                                      replic::Int, draws::IdentificationDraws)
    drop = 100
    periods > drop + nlags + 1 ||
        error("identification: The horizon of simulation (periods = $periods) is shorter than the number of observations to be dropped ($drop). Increase periods.")
    println("Evaluating simulated moment uncertainty ... please wait\nDoing $replic replicas of length $periods periods.")
    n = count(!iszero, diag(Σ))
    moments = zeros(length(rows), replic)
    for j in 1:replic
        y = simulated_observed(dr, Σ, next_normals(draws, n, periods), obs, drop)
        T = size(y, 1)
        m = vec(mean(y; dims = 1))
        y .-= m'
        V = y'*y ./ T
        σ = sqrt.(diag(V))
        all = [m; identification_vech(V)]
        late = y[nlags+1:end, :]
        for i in 1:nlags
            lagged = y[nlags+1-i:end-i, :]
            c = late'*lagged ./ ((T - nlags) .* vec(std(late; dims = 1)) .* vec(std(lagged; dims = 1))')
            append!(all, vec(useautocorr ? c : c .* (σ*σ')))
        end
        moments[:, j] = all[rows]
    end
    println("Simulated moment uncertainty ... done!")
    return cov(moments; dims = 2)
end

# the information matrix from the Jacobian of the moments and the covariance matrix of the simulated moments
function simulated_information(si_dMOMENTS::Matrix{Float64}, cmm::Matrix{Float64}, tol_deriv::Float64)
    σ = sqrt.(diag(cmm))
    all(x -> isfinite(x) && x > 0, σ) || error("identification: the simulated moments have no uncertainty (a moment is constant): the identification strength can't be computed. " *
                                               "Use no_identification_strength.")
    F = eigen(Symmetric(cmm ./ (σ*σ')))
    kept = F.values .> tol_deriv
    X = F.vectors[:, kept]'*(si_dMOMENTS ./ σ)
    H = X'*(X ./ F.values[kept])
    return (H + H')/2
end

"""
    InformationInverse(H, tol_rank)

`H⁻¹`, for a positive semi-definite `H`, as the quadratic form of [`inverse_form`](@ref). `H` can be singular within the rounding errors, or `tol_rank` if it is given (normalized by its diagonal): then what depends on
the directions of its null space, `null`, has an infinite variance. MATLAB divides by the singular matrix, which gives about the same: a number divided by a rounding error.
"""
struct InformationInverse
    δ::Vector{Float64}
    values::Vector{Float64}
    vectors::Matrix{Float64}
    null::Matrix{Float64}
end
function InformationInverse(H::Matrix{Float64}, tol_rank::Union{Nothing, Float64})
    δ = sqrt.(diag(H))
    F = eigen(Symmetric(H ./ (δ*δ')))
    kept = isempty(δ) ? BitVector() : F.values .> max(length(δ)*eps(maximum(F.values)), something(tol_rank, 0.0))
    return InformationInverse(δ, F.values[kept], F.vectors[:, kept], F.vectors[:, .!kept])
end

"""
    inverse_form(I::InformationInverse, X) -> vector

The diagonal of `X H⁻¹ X'`: `Inf` for a row with more than rounding errors (1.5e-8 of its norm) in the null space of `H`.
"""
function inverse_form(I::InformationInverse, X::AbstractMatrix{Float64})
    isempty(I.δ) && return zeros(size(X, 1))
    Y = X ./ I.δ'
    variance = vec(sum(abs2, Y*I.vectors ./ sqrt.(I.values)'; dims = 2))
    if !isempty(I.null)
        unidentified = vec(sum(abs2, Y*I.null; dims = 2)) .> eps() .* vec(sum(abs2, Y; dims = 2))
        variance[unidentified] .= Inf
    end
    return variance
end

column_norms(X::AbstractMatrix{Float64}) = Float64[norm(c) for c in eachcol(X)]

"""
    sqrt_or_nan(x)

The square root of a variance, NaN if rounding made it negative (MATLAB: a complex number).
"""
sqrt_or_nan(x::Float64) = x < 0 ? NaN : sqrt(x)

"""
    information_checks(H, o) -> named tuple

The checks of the information matrix, or of the normalized one unless normalizing loses rank or a parameter has a zero (analysis.m).
"""
function information_checks(H::Matrix{Float64}, o::IdentificationOptions)
    n = size(H, 1)
    δ = sqrt.(diag(H))
    any(iszero, δ) && return identification_checks(H, 0, o.tol_rank, o.tol_sv, n)
    N = H ./ (δ*δ')
    return identification_checks(matlab_rank(H) > matlab_rank(N) ? H : N, 0, o.tol_rank, o.tol_sv, n)
end

# the standard deviations of the priors in MATLAB's order, NaN without priors
function identification_prior_std(context::Context, p::IdentificationParameters, bayesian::Bool)
    bayesian || return fill(NaN, length(p))
    return Float64.(context.work.estimated_parameters.declared_std)[p.perm]
end

"""
    identification_strength(context, p, params, dr, obs, si_dMOMENTS, ind_dMOMENTS, nlags, si_dREDUCEDFORM, si_dDYNAMIC, o, bayesian, start, draws)

The identification strength at the point `params` (`obs`: the observed variables in the order of the decision rule): named tuple with

- `ide_hess`: the information matrix `AHess` ([`asymptotic_information`](@ref), or with `flag_score = false` that of the simulated moments), its checks, the strength
  of each identified parameter relative to its value (`ide_strength_dMOMENTS`: the inverse of its relative standard error) and to the standard deviation of its prior
  (`ide_strength_dMOMENTS_prior`), the sensitivity components `deltaM` and `deltaM_prior` (the same with the other parameters known);
- `si_dMOMENTSnorm`, `si_dREDUCEDFORMnorm`, `si_dDYNAMICnorm`: the norms of the columns of the Jacobians, each row divided by the standard error that the
  uncertainty of the parameters implies, times the standard deviation of the prior;
- `reducedform_rows`, `dynamic_rows`: the rows of these two Jacobians that depend on an identified parameter, the ones their checks use.

Ported from matlab/+identification/analysis.m, lines 258 to 430 (Dynare 7.2). Differences, faults of MATLAB: with one identified parameter the reduced form keeps
all its rows (pydynare's DYNARE_BUGS.md #107); a parameter that the likelihood of the simulated sample can't handle doesn't stop the command (#982); a singular
matrix: [`InformationInverse`](@ref). Where the inverse of a matrix that is singular to rounding has a negative diagonal element, MATLAB's `sqrt` gives the
parameter a complex standard error and a complex strength; here both are NaN ([`sqrt_or_nan`](@ref)).
"""
function identification_strength(context::Context, p::IdentificationParameters, params::Vector{Float64}, dr::StochSimulDecisionRule, obs::Vector{Int},
                                 si_dMOMENTS::Matrix{Float64}, ind_dMOMENTS::Vector{Int}, nlags::Int, si_dREDUCEDFORM::Matrix{Float64}, si_dDYNAMIC::Matrix{Float64},
                                 o::IdentificationOptions, bayesian::Bool, start::Vector{Float64}, draws::IdentificationDraws)
    n, shocks = length(p), shocks_nbr(p)
    prior_std = identification_prior_std(context, p, bayesian)
    Σ = copy(context.models[1].Sigma_e)
    obs = dr.order_var[obs]
    H = asymptotic_information(context, p, params, dr, obs, o, bayesian, start, draws)
    flag_score = H !== nothing
    if !flag_score
        cmm = simulated_moment_uncertainty(dr, Σ, obs, ind_dMOMENTS, nlags, o.useautocorr, o.periods, max(o.replic, 3*length(ind_dMOMENTS)), draws)
        H = simulated_information(si_dMOMENTS, cmm, o.tol_deriv)
    end
    c = information_checks(H, o)
    indok = findall(j -> !any(view(c.indno, :, j)), 1:n)
    δ = sqrt.(diag(H))
    uncertainty = fill(NaN, n)
    if !isempty(indok)
        N = H[indok, indok] ./ (δ[indok]*δ[indok]')
        uncertainty[indok] = sqrt_or_nan.(diag(inv(N))) ./ δ[indok]
    end
    ind1 = findall(c.ind0)
    inverse = InformationInverse(H[ind1, ind1], o.tol_rank)
    moments_variance = flag_score ? inverse_form(inverse, si_dMOMENTS[:, ind1]) : diag(cmm)
    reducedform_variance = inverse_form(inverse, si_dREDUCEDFORM[:, ind1])
    model = filter(>(shocks), ind1)
    dynamic_variance = inverse_form(InformationInverse(H[model, model], o.tol_rank), si_dDYNAMIC[:, model .- shocks])
    norms(X, variance, scale) = column_norms(X ./ sqrt.(variance)) .* scale
    # MATLAB: a variance that isn't zero, which the rounding errors of a derivative that is zero can decide
    rows, dynamic_rows = nonzero_rows(si_dREDUCEDFORM[:, ind1], o.tol_deriv), nonzero_rows(si_dDYNAMIC[:, model .- shocks], o.tol_deriv)
    ide_hess = merge(c, (AHess = H, flag_score = flag_score, ide_strength_dMOMENTS = abs.(params) ./ uncertainty, ide_strength_dMOMENTS_prior = prior_std ./ uncertainty,
                         deltaM = δ .* abs.(params), deltaM_prior = δ .* prior_std, sensitivity_zero_pos = findall(isinf, δ), identified_parameter_indices = indok))
    return (ide_hess = ide_hess, si_dMOMENTSnorm = norms(si_dMOMENTS, moments_variance, prior_std), reducedform_rows = rows, dynamic_rows = dynamic_rows,
            si_dREDUCEDFORMnorm = isempty(rows) ? Float64[] : norms(si_dREDUCEDFORM[rows, :], reducedform_variance[rows], prior_std),
            si_dDYNAMICnorm = isempty(dynamic_rows) ? Float64[] : norms(si_dDYNAMIC[dynamic_rows, :], dynamic_variance[dynamic_rows], prior_std[shocks+1:end]))
end
