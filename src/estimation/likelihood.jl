# The likelihood of the estimation: the workspace of the state space (SSWs), the log likelihood
# (loglikelihood), the log prior and log posterior densities (DSGELogLikelihood,
# DSGELogPosteriorDensity), the setting of the estimated parameters and the penalty functions.
# Moved unchanged from estimation.jl on 2026-12-21 (included there at the same place).

struct SSWs{D<:AbstractFloat,I<:Integer}
    a0::Vector{D}
    dynamicws::Dynare.DynamicWs
    cssws::ComputeStochSimulWs
    stochsimulws::Dynare.StochSimulWs
    H::Matrix{D}
    lagged_state_ids::Vector{I}
    P::Matrix{D}
    Q::Matrix{D}
    R::Matrix{D}
    state_ids::Vector{I}
    stoch_simul_options::Dynare.StochSimulOptions
    T::Matrix{D}
    obs_idx::Vector{I}
    obs_idx_state::Vector{I}
    Y::Matrix{Union{D,Missing}}
    Z::Matrix{D}
    kalman_ws::KalmanLikelihoodWs{D, I}
    function SSWs(context, observations, varobs)
        model = context.models[1]
        D = eltype(context.work.params)
        symboltable = context.symboltable
        dynamicws = Dynare.DynamicWs(context)
        cssws = Dynare.ComputeStochSimulWs(context)
        stochsimulws = Dynare.StochSimulWs(context, 1)
        stoch_simul_options = Dynare.StochSimulOptions(Dict{String,Any}())
        obs_idx = [
            symboltable[String(v)].orderintype for
            v in varobs]
        state_ids = sort!(union(obs_idx, model.i_bkwrd_b))
        obs_idx_state = [Base.findfirst(isequal(i), 
        state_ids) for i in obs_idx]
        lagged_state_ids = findall(in(model.i_bkwrd_b), state_ids)
        np = model.exogenous_nbr
        ns = length(state_ids)
        ny = length(varobs)
        nobs = size(observations, 2)
        Y = similar(observations)
        Z = zeros(D, (ny, ns))
        H = zeros(D, (ny, ny))
        T = zeros(D, (ns, ns))
        R = zeros(D, (ns, np))
        Q = zeros(D, (np, np))
        a0 = zeros(D, ns)
        P = zeros(D, (ns, ns))
        T = zeros(D, (ns, ns))
        new{D,Int64}(
            a0,
            dynamicws,
            cssws,
            stochsimulws,
            H,
            lagged_state_ids,
            P,
            Q,
            R,
            state_ids,
            stoch_simul_options,
            T,
            obs_idx,
            obs_idx_state,
            Y,
            Z,
            KalmanLikelihoodWs(
                ny,
                ns,
                np,
                nobs
            )
        )
    end
end

## Estimation problems
struct DSGELogLikelihood{F<:Function, UT}
    dimension::Int
    context::Context
    observations::Matrix{UT}
    ssws::SSWs
end

struct DSGELogPosteriorDensity{UT}
    dimension::Integer
    context::Context
    observations::Matrix{Union{Missing, UT}}
    ssws::SSWs
end

function DSGELogPosteriorDensity(context, observations, obsvarnames)
    n = length(context.work.estimated_parameters)
    ssws = SSWs(context, observations, obsvarnames)
    DSGELogPosteriorDensity{eltype(observations)}(n, context, observations, ssws)
end

LogDensityProblems.capabilities(p::DSGELogPosteriorDensity) = LogDensityProblems.LogDensityOrder{0}()
LogDensityProblems.logdensity(p::DSGELogPosteriorDensity, θ) = p(θ) 

function logpriordensity(x, estimated_parameters)::Float64
    lpd = 0.0
    k = 1
    for (k, p) in enumerate(estimated_parameters.prior)
        lpd += logpdf(p, x[k])
    end
    return lpd
end

## Parameters transformation on ℝ
function DSGETransformation(ep::EstimatedParameters)
    tvec = []
    for p in ep.prior
        if typeof(p) <: Distributions.Beta
            push!(tvec, as𝕀)
        elseif typeof(p) <: Distributions.Gamma
            push!(tvec, asℝ₊)
        elseif typeof(p) <: Distributions.InverseGamma
            push!(tvec, asℝ₊)
        elseif typeof(p) <: InverseGamma1
            push!(tvec, asℝ₊)
        elseif typeof(p) <: Distributions.Normal
            push!(tvec, asℝ)
        elseif typeof(p) <: Distributions.Uniform
            push!(tvec, as(Real, p.a, p.b))
        elseif typeof(p) <: Distributions.Weibull
            push!(tvec, asℝ₊)
        else
            error("Unknown prior distribution")
        end 
    end
    return as((tvec...,))
end

function (problem::DSGELogLikelihood)(θ)
    @debug θ
    lpd = -Inf
    context = problem.context
    try
      lpd = logpriordensity(θ, context.work.estimated_parameters)
      lpd += loglikelihood(θ, context, problem.observations, problem.ssws)
    catch e
        @debug e
        lpd = -Inf
    end
    return lpd
end    

function (problem::DSGELogPosteriorDensity)(θ)
    @debug θ
    lpd = -Inf
    context = problem.context
    try
        lpd = logpriordensity(θ, context.work.estimated_parameters)
        if isempty(context.work.occbin.constraints)
            lpd += loglikelihood(θ, context, problem.observations, problem.ssws)
        elseif context.work.occbin.inversion_filter
            # occbin_setup(likelihood_inversion_filter): MATLAB's objective is occbin.IVF_posterior
            lpd += occbin_ivf_loglikelihood(θ, context, problem.observations)
        else
            # with OccBin constraints, MATLAB Dynare uses an OccBin filter (dsge_likelihood.m)
            lpd += occbin_pkf_loglikelihood(θ, context, problem.observations)
        end
    catch e
        e isa OccbinUnsupportedError && rethrow()
        @debug e
        lpd = -Inf
    end
    return lpd
end    

function set_estimated_parameters!(context::Context, value::AbstractVector{T}) where {T<:Union{Missing,Real}}
    ep = context.work.estimated_parameters
    for (k, p) in enumerate(zip(ep.index, ep.parametertype))
        set_estimated_parameters!(context, p[1], value[k], Val(p[2]))
    end
end

function set_estimated_parameters!(
    context::Context,
    index::N,
    value::T,
    ::Val{EstParameter},
) where {T<:Real, N<:Integer}
    context.work.params[index] = value
    return nothing
end

function set_estimated_parameters!(
    context::Context,
    index::Pair{N,N},
    value::T,
    ::Val{EstSDMeasurement},
) where {T<:Real, N<:Integer}
    context.work.Sigma_m[index[1], index[2]] = value*value
    return nothing
end

function set_estimated_parameters!(
    context::Context,
    index::Pair{N,N},
    value::T,
    ::Val{EstSDShock},
) where {T<:Real, N<:Integer}
    context.models[1].Sigma_e[index[1], index[2]] = value*value
    return nothing
end

function set_estimated_parameters!(
    context::Context,
    index::Pair{N,N},
    value::T,
    ::Val{EstVarMeasurement},
) where {T<:Real, N<:Integer}
    context.work.Sigma_m[index[1], index[2]] = value
    return nothing
end

function set_estimated_parameters!(
    context::Context,
    index::Pair{N,N},
    value::T,
    ::Val{EstVarShock},
) where {T<:Real, N<:Integer}
    context.models[1].Sigma_e[index[1], index[2]] = value
    return nothing
end

function set_covariance!(corr, covariance, index1, index2)
    V1 = covariance[index1, index1]
    V2 = covariance[index2, index2]
    covariance[index1, index2] = corr*sqrt(V1*V2)
    covariance[index2, index1] = corr*sqrt(V1*V2)
end

function set_estimated_parameters!(
    context::Context,
    index::Pair{N,N},
    value::T,
    ::Val{EstCorrMeasurement},
) where {T<:Real, N<:Integer}
    set_covariance!(value, context.work.Sigma_m,
    index[1], index[2])
    return nothing
end

function set_estimated_parameters!(
    context::Context,
    index::Pair{N,N},
    value::T,
    ::Val{EstCorrShock},
) where {T<:Real, N<:Integer}
    set_covariance!(value, context.models[1].Sigma_e,
    index[1], index[2])
    return nothing
end

function loglikelihood(
    θ,
    context::Context,
    observations::AbstractMatrix{D},
    ssws::SSWs{T,I},
)::T where {T<:Real,D<:Union{Missing,<:Real},I<:Integer}
    @debug θ
    parameters = collect(θ)
    model = context.models[1]
    results = context.results.model_results[1]
    work = context.work
    estimated_parameters = work.estimated_parameters
    model_parameters = work.params
    set_estimated_parameters!(context, parameters)
    fill!(context.results.model_results[1].trends.exogenous_steady_state, 0.0)
    #compute steady state and first order solution
    compute_steady_state!(context)
    compute_stoch_simul!(
        context,
        ssws.dynamicws,
        ssws.cssws,
        model_parameters,
        ssws.stoch_simul_options;
        variance_decomposition = false,
    )
    LRE = LinearRationalExpectations
    LRE_results = results.linearrationalexpectations
    # the unconditional variance is the initial state variance only with lik_init = 1
    work.likelihood.lik_init == 1 &&
        compute_variance!(LRE_results, model.Sigma_e, workspace(LRE.VarianceWs, context))
    likelihood_options = work.likelihood
    # build state space representation
    ssws.Y .= observations
    loglinear = likelihood_options.loglinear
    ys = results.trends.endogenous_steady_state
    if loglinear
        # dsge_likelihood.m with loglinear: the constant of the measurement equation is log(ys)
        # (the observations are already in logs)
        loglinear_check(context)
        for (i, k) in enumerate(ssws.obs_idx), t in axes(ssws.Y, 2)
            ismissing(ssws.Y[i, t]) || (ssws.Y[i, t] -= log(ys[k]))
        end
    else
        detrend_data!(
            ssws.Y,
            context,
            context.work.observed_variables,
            dim = 1
        )
    end
    ns = length(ssws.state_ids)
    np = model.exogenous_nbr
    ny, nobs = size(ssws.Y)
    obs_idx_state = ssws.obs_idx_state
    for i = 1:ny
        ssws.Z[i, obs_idx_state[i]] = T(1)
    end
    ssws.H .= work.Sigma_m
    vg1 = view(LRE_results.g1_1, ssws.state_ids, :)
    view(ssws.T, :, ssws.lagged_state_ids) .= vg1
    vg2 = view(LRE_results.g1_2, ssws.state_ids, :)
    ssws.R .= vg2
    ssws.Q .= model.Sigma_e
    fill!(ssws.a0, T(0))
    if likelihood_options.lik_init == 1
        ssws.P .= view(
            LRE_results.endogenous_variance,
            ssws.state_ids,
            ssws.state_ids,
        )
    else
        # lik_init = 2 (MATLAB's dsge_likelihood.m): Harvey_scale_factor * I for the states of the
        # likelihood (observed and lagged variables); a_0 = 0, and with Harvey_scale_factor > 0
        # this is the variance of the prediction for period 1 (no T P T' + R Q R' step)
        fill!(ssws.P, T(0))
        for i in 1:ns
            ssws.P[i, i] = likelihood_options.harvey_scale_factor
        end
    end
    if loglinear
        # the first-order solution of the logarithms (stochastic_solvers.m with loglinear:
        # ghx[i, j] * ys[j] / ys[i], ghu[i, :] / ys[i]) and its unconditional variance (the
        # Lyapunov equation of the rescaled system, which MATLAB solves directly)
        for (jj, j) in enumerate(ssws.state_ids), (ii, i) in enumerate(ssws.state_ids)
            ssws.T[ii, jj] *= ys[j] / ys[i]
            likelihood_options.lik_init == 1 && (ssws.P[ii, jj] /= ys[i] * ys[j])
        end
        for (ii, i) in enumerate(ssws.state_ids)
            view(ssws.R, ii, :) ./= ys[i]
        end
    end
    start = 1
    last = nobs
    # the first presample periods are filtered but left out of the likelihood (kalman_filter.m)
    presample = likelihood_options.presample
    # workspace for kalman_likelihood
    klws = ssws.kalman_ws
    Y = ssws.Y
    if any(ismissing.(Y))
        # indices of non-missing observations are in data_pattern
        data_pattern = Vector{Vector{Int}}(undef, 0)
        for i = 1:nobs
            push!(data_pattern, findall(.!ismissing.(view(Y[:, i]))))
        end
        return Dynare.kalman_likelihood(
            Y,
            ssws.Z,
            ssws.H,
            ssws.T,
            ssws.R,
            ssws.Q,
            ssws.a0,
            ssws.P,
            start,
            last,
            presample,
            klws,
            data_pattern,
        )
    else
        return Dynare.kalman_likelihood(
            Y,
            ssws.Z,
            ssws.H,
            ssws.T,
            ssws.R,
            ssws.Q,
            ssws.a0,
            ssws.P,
            start,
            last,
            presample,
            klws,
        )
    end
end

## Smooth penalty functions
"""
function penalty(e::UndeterminateSystemException, eigenvalues, backward_nbr)

returns the sum of the modulus of the forward_nbr largest eigenvalues smaller or equal to 1.0 in modulus 
"""      
function smooth_penalty(e::UndeterminateSystemException,  
                 eigenvalues::AbstractVector{<:Union{T,Complex{T}}},
                 backward_nbr::Integer,
                 ) where {T<:Real}
    n = length(eigenvalues)
    sort!(eigenvalues, by=abs)
    first_unstable_root = findfirst(x -> x > 1.0, eigenvalues)
    return sum(eigenvalues, backward_nbr + 1, first_unstable_root)
end

"""
function penalty(e::UnstableSystemException, eigenvalues, backward_nbr)

returns the sum of the modulus of the backward_nbr smallest eigenvalues larger than 1.0 in modulus 
"""      
function smooth_penalty(e::UnstableSystemException,  
                 eigenvalues::AbstractVector{<:Union{T,Complex{T}}},
                 backward_nbr::Integer,
                 ) where {T<:Real}
    n = length(eigenvalues)
    sort!(eigenvalues, by=abs)
    first_unstable_root = findfirst(x -> x > 1.0, eigenvalues)
    return sum(view(eigenvalues, first_unstable_root, backward_nbr))
end


"""
function penalty(e::DomainError, eigenvalues, backward_nbr)

returns the absolute value of the argument triggering a DomainError exception
"""      
function smooth_penalty(e::DomainError, 
                 eigenvalues::AbstractVector{<:Union{T,Complex{T}}},
                 backard_nbr::Integer,
                 ) where {T<:Real}
    msg = sprint(showerror, e, catch_backtrace())
    x = parse(Float64, rsplit(rsplit(msg, ":")[1], " ")[3])
    return abs(x)
end

"""
function penalty(e::LinearAlgebra.LAPACKException, eigenvalues, backward_nbr)

catches unexpected exceptions and rethrow
"""      
function smooth_penalty(e::LinearAlgebra.LAPACKException, 
                 eigenvalues::AbstractVector{<:Union{T,Complex{T}}},
                 backard_nbr::Integer,
                 ) where {T<:Real}
    return -Inf
end

"""
function penalty(e::Exception, eigenvalues, backward_nbr)

catches unexpected exceptions and rethrow
"""      
function smooth_penalty(e::Exception, 
                 eigenvalues::AbstractVector{<:Union{T,Complex{T}}},
                 backard_nbr::Integer,
                 ) where {T<:Real}
    return -Inf
end
