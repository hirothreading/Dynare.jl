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
    # MATLAB's DLIK(2:end) of dsge_likelihood after the last evaluation: minus the log density of
    # each period after the presample (of each period and observed variable, period fastest, with
    # the univariate filters)
    lik::Vector{D}
    # copies of the initial state of the filter (kept for a univariate rerun)
    a1::Vector{D}
    P1::Matrix{D}
    # the first period of MATLAB's steady-state filter in the last evaluation (riccati_tol >= 0;
    # nobs + 1: none)
    steady_state_start::Base.RefValue{Int}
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
            ),
            D[],
            zeros(D, ns),
            zeros(D, (ns, ns)),
            Ref(0)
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
        lpd += prior_logpdf(p, x[k])
    end
    return lpd
end

## Parameters transformation on ℝ
function DSGETransformation(ep::EstimatedParameters)
    tvec = []
    for (k, p) in enumerate(ep.prior)
        if typeof(p) <: Distributions.Beta
            push!(tvec, as𝕀)
        elseif typeof(p) <: Distributions.Gamma
            push!(tvec, asℝ₊)
        elseif typeof(p) <: Distributions.InverseGamma
            push!(tvec, asℝ₊)
        elseif typeof(p) <: InverseGamma1
            push!(tvec, asℝ₊)
        elseif typeof(p) <: Distributions.Normal || p isa GeneralizedPrior
            # within the bounds p3 and p4 of estimated_params
            push!(tvec, prior_transformation(prior_support(ep, k)...))
        elseif typeof(p) <: Distributions.Uniform
            push!(tvec, as(Real, p.a, p.b))
        elseif typeof(p) <: Distributions.Weibull
            push!(tvec, asℝ₊)
        elseif p isa Distributions.LocationScale && p.ρ isa Distributions.Weibull
            # Weibull prior shifted by its lower bound (p3 in estimated_params)
            push!(tvec, as(Real, minimum(p), TransformVariables.∞))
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
    # outside the try: a ModelFunctionsError is not a failure of the model at θ
    ensure_model_functions!(context)
    try
      lpd = logpriordensity(θ, context.work.estimated_parameters)
      lpd += loglikelihood(θ, context, problem.observations, problem.ssws)
    catch e
        e isa ModelFunctionsError && rethrow()
        @debug e
        lpd = -Inf
    end
    return lpd
end    

function (problem::DSGELogPosteriorDensity)(θ)
    @debug θ
    lpd = -Inf
    context = problem.context
    # outside the try: a ModelFunctionsError is not a failure of the model at θ
    ensure_model_functions!(context)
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
        e isa Union{OccbinUnsupportedError, ModelFunctionsError} && rethrow()
        @debug e
        lpd = -Inf
    end
    return lpd
end    

"""
    set_estimated_parameters!(context, value)

Sets the estimated parameters to `value` (in the order of `context.work.estimated_parameters`), then
rebuilds the covariance matrices of the shocks (`Sigma_e`) and of the measurement errors
(`Sigma_m`) from the standard deviations and correlations (`rebuild_covariances!`), as
matlab/set_all_parameters.m (Dynare 7.2). Every evaluation of the likelihood, the mode search, the
MCMC, the smoothers and the OccBin filters set the parameters through this function.
"""
function set_estimated_parameters!(context::Context, value::AbstractVector{T}) where {T<:Union{Missing,Real}}
    ep = context.work.estimated_parameters
    for (k, p) in enumerate(zip(ep.index, ep.parametertype))
        set_estimated_parameters!(context, p[1], value[k], Val(p[2]))
    end
    rebuild_covariances!(context, value)
    return nothing
end

"""
    rebuild_covariances!(context, value)

The covariance matrices after the estimated standard deviations (or variances) are on their
diagonals. Ported from matlab/set_all_parameters.m and
matlab/estimation/check_for_calibrated_covariances.m (Dynare 7.2):

- Shocks, when a standard deviation or a correlation of the shocks is estimated:
  `Sigma_e = D*C*D`, `D = diag(sqrt(diag(Sigma_e)))`, where `C` holds the correlations of the
  shocks blocks (`corr`; `Work.Correlation_matrix`) and the estimated correlations. So a calibrated
  `corr` keeps its correlation while the standard deviations change, and a calibrated covariance
  (`var e, u = c`) becomes 0. When at least one correlation of the shocks is estimated, every
  non-zero off-diagonal entry of the calibrated `Sigma_e` (as the shocks blocks left it,
  `Work.calibrated_Sigma_e`) that is not estimated keeps its calibrated value (a covariance, also
  when it came from a `corr`).
- Measurement errors, when a standard deviation or a correlation of the measurement errors is
  estimated: the same with `Work.Correlation_matrix_ME`, except that the non-zero calibrated
  off-diagonal entries of `Sigma_m` that are not estimated always keep their calibrated value.

The result depends on `value` only, not on the previous evaluation, nor on the order of the
estimated parameters.
"""
function rebuild_covariances!(context::Context, value::AbstractVector)
    ep = context.work.estimated_parameters
    work = context.work
    types = ep.parametertype
    if any(t -> t == EstSDShock || t == EstVarShock || t == EstCorrShock, types)
        rebuild_covariance!(context.models[1].Sigma_e, work.Correlation_matrix, work.calibrated_Sigma_e,
                            ep, value, EstCorrShock, any(==(EstCorrShock), types))
    end
    if any(t -> t == EstSDMeasurement || t == EstVarMeasurement || t == EstCorrMeasurement, types)
        rebuild_covariance!(work.Sigma_m, work.Correlation_matrix_ME, work.calibrated_Sigma_m,
                            ep, value, EstCorrMeasurement, true)
    end
    return nothing
end

function rebuild_covariance!(Σ::AbstractMatrix, C::AbstractMatrix, Σcalibrated::AbstractMatrix,
                             ep::EstimatedParameters, value::AbstractVector, corrtype::EstimatedParameterType,
                             keep_calibrated::Bool)
    n = size(Σ, 1)
    # D*C*D, entry by entry as MATLAB's product: (sqrt(Σ_ii)*C_ij)*sqrt(Σ_jj); the diagonal last
    for j = 1:n, i = 1:n
        i == j && continue
        Σ[i, j] = (sqrt(Σ[i, i]) * C[i, j]) * sqrt(Σ[j, j])
    end
    if keep_calibrated
        # the calibrated covariances (the estimated correlations replace theirs below)
        for j = 1:n, i = j+1:n
            if Σcalibrated[i, j] != 0
                Σ[i, j] = Σcalibrated[i, j]
                Σ[j, i] = Σcalibrated[j, i]
            end
        end
    end
    for (k, t) in enumerate(ep.parametertype)
        t == corrtype || continue
        k1, k2 = ep.index[k]
        Σ[k1, k2] = (sqrt(Σ[k1, k1]) * value[k]) * sqrt(Σ[k2, k2])
        Σ[k2, k1] = (sqrt(Σ[k2, k2]) * value[k]) * sqrt(Σ[k1, k1])
    end
    for i = 1:n
        s = sqrt(Σ[i, i])
        Σ[i, i] = (s * C[i, i]) * s
    end
    return Σ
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

# the estimated correlations enter the covariance matrices in rebuild_covariances!, once all the
# standard deviations are set (MATLAB's set_all_parameters.m)
function set_estimated_parameters!(
    context::Context,
    index::Pair{N,N},
    value::T,
    ::Val{EstCorrMeasurement},
) where {T<:Real, N<:Integer}
    return nothing
end

function set_estimated_parameters!(
    context::Context,
    index::Pair{N,N},
    value::T,
    ::Val{EstCorrShock},
) where {T<:Real, N<:Integer}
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
    # MATLAB's check_bounds_and_definiteness_estimation.m (dsge_likelihood.m): Sigma_e and H
    check_definiteness_estimation!(context)
    # exogenous steady state as set by initval/endval (MATLAB: oo_.exo_steady_state in dynare_resolve.m)
    #compute steady state and first order solution
    compute_steady_state!(context)
    # (again with MATLAB's qz_criterium of lik_init = 1 where a unit root counted as stable is all that is missing: newrat.jl)
    retry_with_matlab_qz_criterium(context, ssws.stoch_simul_options) do options
        compute_stoch_simul!(
            context,
            ssws.dynamicws,
            ssws.cssws,
            model_parameters,
            options;
            variance_decomposition = false,
        )
    end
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
            dim = 1,
            first_period = likelihood_first_period(context)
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
    elseif likelihood_options.lik_init == 2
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
    if likelihood_options.lik_init in (4, 5)
        # from the matrices of the state space, in logarithms with loglinear (initial_variance.jl)
        ssws.P .= likelihood_initial_variance(context, ssws.T, ssws.R, ssws.Q, ssws.Z, ssws.H, ssws.state_ids)
    end
    return filter_loglikelihood!(ssws, likelihood_options, nobs, heteroskedastic_covariances(context, ssws.Q, nobs))
end

# the row of the data file of the first observation of the sample (MATLAB's options_.first_obs),
# which dates the observation and deterministic trends (compute_trend_coefficients.m): the first
# row label of the sample in context.work.data when the data are undated, else 1
function likelihood_first_period(context::Context)
    data = context.work.data
    (isempty(data) || size(data, 1) == 0) && return 1
    label = row_labels(data)[1]
    return label isa Undated ? Int(label) : 1
end

"""
    set_riccati_tol!(context, value::Real)
    set_riccati_tol!(context, statement::AbstractString)

Sets MATLAB's `options_.riccati_tol` (`context.work.likelihood.riccati_tol`; default 1e-6, MATLAB's,
matlab/default_option_values.m, Dynare 7.2): the tolerance of the switch of the likelihood's
Kalman filters to the steady-state filter (kalman_filter.m, univariate_kalman_filter.m); a
negative value runs the full filter in every period. The `estimation` command keeps the value set
before it, as MATLAB does. The second form is MATLAB's line `options_.riccati_tol = <value>;` of a
`.mod` file (which the preprocessor passes as a native statement); the value is evaluated as the
other native statements are (a number, or an expression of numbers and parameters).
"""
function set_riccati_tol!(context::Context, value::Real)
    o = context.work.likelihood
    names = fieldnames(LikelihoodOptions)
    nt = NamedTuple{names}(Tuple(name == :riccati_tol ? Float64(value) : getfield(o, name) for name in names))
    context.work.likelihood = LikelihoodOptions(; nt...)
    return context
end

function set_riccati_tol!(context::Context, statement::AbstractString)
    m = match(r"^\s*options_\.riccati_tol\s*=\s*(.+?)\s*;?\s*$"s, statement)
    m === nothing && error("options_.riccati_tol: expected `options_.riccati_tol = <value>;`, got `$(strip(statement))`")
    value = dynare_parse_eval(String(m.captures[1]), context)
    value isa Real ||
        error("options_.riccati_tol: the value must be a number, got `$(m.captures[1])`")
    return set_riccati_tol!(context, value)
end

"""
    check_likelihood_options(options::LikelihoodOptions) -> LikelihoodOptions

Validates the Kalman filter options of the likelihood and returns them as the estimation uses
them, following matlab/estimation/dynare_estimation_init.m (Dynare 7.2): `diffuse_filter` or
`kalman_algo` 3 or 4 imply `lik_init = 3` (an error with `lik_init = 2`). `kalman_algo` 0 to 4 and
`lik_init` 1 to 5 are supported; `kalman_algo = 5` (pruned skewed filter) raises an error, as do
non-positive tolerances. `riccati_tol` is passed through (negative: no
switch to the steady-state filter).
"""
function check_likelihood_options(options::LikelihoodOptions)
    options.kalman_algo in 0:4 ||
        error("estimation: kalman_algo = $(options.kalman_algo) is not supported yet")
    options.lik_init in 1:5 ||
        error("estimation: lik_init = $(options.lik_init) is not supported yet")
    options.kalman_tol > 0 || error("estimation: kalman_tol must be positive")
    options.diffuse_kalman_tol > 0 || error("estimation: diffuse_kalman_tol must be positive")
    lik_init = options.lik_init
    if options.diffuse_filter || options.kalman_algo in (3, 4)
        lik_init == 2 && error("options diffuse_filter, lik_init and/or kalman_algo have contradictory settings")
        lik_init = 3
    end
    lik_init == 3 && options.kalman_algo in (1, 2) &&
        error("The model requires Diffuse filter, but you specified a different Kalman filter. You must set options_.kalman_algo to 0 (default), 3 or 4")
    return LikelihoodOptions(presample = options.presample, lik_init = lik_init,
                             harvey_scale_factor = options.harvey_scale_factor,
                             loglinear = options.loglinear, prefilter = options.prefilter,
                             kalman_algo = options.kalman_algo,
                             use_univariate_filters_if_singularity_is_detected = options.use_univariate_filters_if_singularity_is_detected,
                             kalman_tol = options.kalman_tol, diffuse_filter = options.diffuse_filter || lik_init == 3,
                             diffuse_kalman_tol = options.diffuse_kalman_tol, riccati_tol = options.riccati_tol)
end

# the variance of the measurement errors for the univariate filters (dsge_likelihood.m): its
# diagonal, or, for a correlated one, the state vector augmented with the measurement errors
# (Durbin and Koopman (2012) section 6.4.3): returns (H1, Z, T, R, Q, expanded)
function univariate_measurement(H, Z, T, R, Q)
    ny = size(Z, 1)
    if all(abs(H[i, j]) < 1e-14 for i in 1:ny, j in 1:ny if i != j)
        return (Vector{Float64}(diag(H)), Z, T, R, Q, false)
    end
    ns, np = size(R)
    Z1 = hcat(Z, Matrix{Float64}(I, ny, ny))
    T1 = cat(T, zeros(ny, ny); dims = (1, 2))
    R1 = cat(R, Matrix{Float64}(I, ny, ny); dims = (1, 2))
    Q1 = append_measurement_errors(Q, H)
    return (zeros(ny), Z1, T1, R1, Q1, true)
end

"""
    filter_loglikelihood!(ssws, options, nobs, Qvec = nothing)

The log likelihood of the state space in `ssws` (`Y` detrended, `Z`, `H`, `T`, `R`, `Q`, the
initial variance `P` for `lik_init` 1, 2, 4 and 5) with the filters of MATLAB Dynare 7.2's
dsge_likelihood.m (sections 3 and 4): the multivariate filter
(KalmanFilterTools' `kalman_likelihood`, which stops at a badly conditioned forecast error
variance, `kalman_tol`), and then, with `use_univariate_filters_if_singularity_is_detected`, the
univariate filter from the start (otherwise `-Inf`, MATLAB's info 50); the univariate filter
(`kalman_algo = 2`; with `lik_init` 1, 2, 4 and 5 every other `kalman_algo` runs the multivariate
filter); with `lik_init = 3` the diffuse filter (`compute_Pinf_Pstar`, `kalman_algo` 3: the
multivariate diffuse filter, the univariate one when `Finf` is singular; 4: the univariate
diffuse filter) on the first periods. A correlated measurement error goes into the state vector
for the univariate filters. With `options.riccati_tol >= 0` the multivariate and univariate
filters that follow the diffuse periods switch to MATLAB's steady-state filter once the gain has
converged (kalman_filter_ss.m, univariate_kalman_filter_ss.m; the test of kalman_filter.m,
missing_observations_kalman_filter.m and univariate_kalman_filter.m, made only after the last
period with a missing observation; the diffuse filters never switch); the first period of the
steady-state filter goes to `ssws.steady_state_start[]` (`nobs + 1`: none). Returns the log
likelihood (`NaN` for MATLAB's info 45: a negative forecast error variance, or a diffuse filter
that never ends; `-Inf` for info 50), throws a [`ComplexLikelihoodError`](@ref) for info 46 (a
forecast error variance with a negative determinant) and stores MATLAB's per-period contributions in `ssws.lik`.

With `Qvec` (the option `heteroskedastic_filter`: the covariance matrix of the shocks of each period,
[`heteroskedastic_covariances`](@ref)), the filters use it from the prediction for period 2 on, and never switch to the
steady-state filter; the initial variance is that of `ssws.Q`.
"""
function filter_loglikelihood!(ssws::SSWs, options::LikelihoodOptions, nobs::Integer,
                               Qvec::Union{Nothing, Array{Float64, 3}} = nothing)
    Y = ssws.Y
    ny = size(Y, 1)
    ns = size(ssws.T, 1)
    presample = options.presample
    kalman_tol = options.kalman_tol
    klws = ssws.kalman_ws
    missing_observations = any(ismissing, Y)
    # the observed rows of each period (built only where a filter needs them)
    pattern() = [findall(!ismissing, view(Y, :, t)) for t in 1:nobs]
    lik_init = options.lik_init
    kalman_algo = options.kalman_algo
    riccati_tol = options.riccati_tol
    ssws.steady_state_start[] = nobs + 1
    empty!(ssws.lik)
    Z, T, R, Q, H = ssws.Z, ssws.T, ssws.R, ssws.Q, ssws.H
    a = ssws.a0
    P = ssws.P
    d = 0
    dloglik = 0.0
    dlik = Float64[]                    # diffuse periods: a vector or (univariate) a matrix
    dlik_univariate = false
    expanded = false
    H1 = Float64[]
    # a complex likelihood of the diffuse periods (kalman_filter_d.m: Fstar with a negative determinant)
    complex_dlik = Ref(false)
    if lik_init in (1, 2, 4, 5)
        kalman_algo = kalman_algo == 2 ? 2 : 1
    elseif lik_init == 3
        kalman_algo == 0 && (kalman_algo = 3)
        kalman_algo in (3, 4) ||
            error("The model requires Diffuse filter, but you specified a different Kalman filter. You must set options_.kalman_algo to 0 (default), 3 or 4")
        Pstar, Pinf = compute_Pinf_Pstar(ssws.obs_idx_state, T, R, Q, 1 + 1e-6;
                                         restrict_columns = ssws.lagged_state_ids)
        Qvec === nothing || (Q = Qvec)
        singular_diffuse_filter = false
        if kalman_algo == 3
            dl, dv, a1, Pstar1, d1 = filter_d_likelihood(Y, Z, H, T, R, Q, zeros(ns), Pinf, Pstar, 1, nobs,
                                                         presample, kalman_tol, options.diffuse_kalman_tol,
                                                         pattern(); missing_observations = missing_observations,
                                                         complex_likelihood = complex_dlik)
            if dl == -Inf
                singular_diffuse_filter = true
            else
                dloglik, dlik, a, P, d = dl, dv, a1, Pstar1, d1
            end
        end
        if singular_diffuse_filter || kalman_algo == 4
            H1, Z, T, R, Q, expanded = univariate_measurement(H, Z, T, R, Q)
            if expanded
                Pstar = cat(Pstar, H; dims = (1, 2))
                Pinf = cat(Pinf, zeros(ny, ny); dims = (1, 2))
            end
            dl, dv, a1, Pstar1, d1 = univariate_filter_d_likelihood(Y, Z, H1, T, R, Q, zeros(size(T, 1)), Pinf,
                                                                    Pstar, 1, nobs, presample, kalman_tol,
                                                                    options.diffuse_kalman_tol, pattern())
            dloglik, dlik, a, P, d = dl, dv, a1, Pstar1, d1
            dlik_univariate = true
            complex_dlik[] = false
        end
        isnan(dloglik) && return NaN
    else
        error("estimation: lik_init = $lik_init is not supported yet")
    end
    # (with lik_init = 3, Q is already Qvec, augmented where the state vector is)
    Qvec === nothing || lik_init == 3 || (Q = Qvec)
    # presample periods left after the diffuse periods (dsge_likelihood.m: presample - diffuse_periods)
    presample1 = max(presample - d, 0)
    if kalman_algo in (1, 3)
        # KalmanFilterTools' filter changes a and P: copies, the originals kept for the univariate filter
        same = size(T, 1) == ns
        a1 = same ? copyto!(ssws.a1, a) : copy(a)
        P1 = same ? copyto!(ssws.P1, P) : copy(P)
        # after the univariate diffuse filter with a correlated measurement error, the state vector
        # holds the measurement errors (and, as in MATLAB, H is still added to F)
        ws = same ? klws : KalmanLikelihoodWs(ny, size(T, 1), size(R, 2), nobs)
        # a forecast error variance with a negative determinant after the presample: MATLAB's likelihood
        # is complex (info 46)
        complex_likelihood = Ref(false)
        data_pattern = missing_observations ? pattern() : Vector{Int}[]
        ll = if Z === ssws.Z
            # Z selects the observed states: given as their positions, KalmanFilterTools copies the elements that the
            # products with Z would give (x*1 plus zeros: the same numbers) as long as the state's mean and variance
            # are finite. A value that isn't stays (every later period's product with T has it in each element): the
            # test at the end is enough, and the filter then runs with the products, as it does after an exception
            l = try
                multivariate_loglikelihood(Y, ssws.obs_idx_state, H, T, R, Q, a1, P1, d + 1, nobs, presample1, ws,
                                           data_pattern, options, ssws.steady_state_start, complex_likelihood;
                                           lagged_states = lagged_range(ssws))
            catch e
                e isa InterruptException && rethrow()
                NaN
            end
            if isnan(l) || !all(isfinite, a1) || !all(isfinite, P1)
                copyto!(a1, a)
                copyto!(P1, P)
                l = multivariate_loglikelihood(Y, Z, H, T, R, Q, a1, P1, d + 1, nobs, presample1, ws, data_pattern,
                                               options, ssws.steady_state_start, complex_likelihood)
            end
            l
        else
            multivariate_loglikelihood(Y, Z, H, T, R, Q, a1, P1, d + 1, nobs, presample1, ws, data_pattern, options,
                                       ssws.steady_state_start, complex_likelihood)
        end
        if ll == -Inf
            options.use_univariate_filters_if_singularity_is_detected || return -Inf
            kalman_algo = kalman_algo == 1 ? 2 : 4
        else
            # dsge_likelihood.m tests NaN (45) before the imaginary part (46)
            (complex_likelihood[] || complex_dlik[]) && !isnan(ll) && throw(ComplexLikelihoodError())
            # minus the log density of each period: KalmanFilterTools' lik holds log det F + v'iFv
            # (with the constant ndata*log(2π) when there are missing observations)
            dv = dlik_univariate ? vec(sum(dlik; dims = 2)) : dlik
            c = missing_observations ? 0.0 : ny * log(2π)
            for k in (presample + 1):nobs
                push!(ssws.lik, k <= d ? dv[k] : 0.5 * (ws.lik[k] + c))
            end
            return ll + dloglik
        end
    end
    # univariate filter (kalman_algo 2 and 4)
    if !expanded
        H1, Z, T, R, Q, expanded = univariate_measurement(H, Z, T, R, Q)
        if expanded
            a = vcat(a, zeros(ny))
            P = cat(P, H; dims = (1, 2))
        end
    end
    ll, lik = Q isa Array{Float64, 3} ?
              heteroskedastic_univariate_likelihood(Y, Z, H1, T, R, Q, a, P, d + 1, nobs, presample1, kalman_tol, pattern()) :
              univariate_kalman_likelihood(Y, Z, H1, T, R, Q, a, P, d + 1, nobs, presample1, kalman_tol, pattern();
                                           riccati_tol = riccati_tol, steady_state_start = ssws.steady_state_start)
    isnan(ll) && return NaN
    complex_dlik[] && throw(ComplexLikelihoodError())
    # after the multivariate diffuse filter MATLAB's [dlik; lik] is a vector over a matrix (an error
    # in MATLAB when there are diffuse periods and several observed variables): the contribution
    # of each diffuse period is put in the first column
    dm = dlik_univariate ? dlik : hcat(dlik, zeros(length(dlik), size(lik, 2) - 1))
    store_lik!(ssws, d == 0 ? lik : vcat(dm, lik), presample)
    return ll + dloglik
end

# the smallest range of positions in the state vector that contains the lagged states. The states outside it are observed
# variables that are not lagged, with zero columns in T: KalmanFilterTools leaves them out of its products. (An observed
# variable that isn't lagged but stands between lagged ones stays in)
lagged_range(ssws::SSWs) = isempty(ssws.lagged_state_ids) ? nothing : UnitRange(extrema(ssws.lagged_state_ids)...)

# KalmanFilterTools' multivariate filter (`Z`: a matrix, or the positions of the observed states), with `data_pattern`
# if it isn't empty (missing observations)
function multivariate_loglikelihood(Y, Z, H, T, R, Q::AbstractMatrix, a, P, start, last, presample, ws, data_pattern::Vector{Vector{Int}},
                                    options::LikelihoodOptions, steady_state_start, complex_likelihood;
                                    lagged_states = nothing)
    kalman_tol, riccati_tol = options.kalman_tol, options.riccati_tol
    if isempty(data_pattern)
        return kalman_likelihood(Y, Z, H, T, R, Q, a, P, start, last, presample, ws; kalman_tol = kalman_tol,
                                 riccati_tol = riccati_tol, steady_state_start = steady_state_start,
                                 complex_likelihood = complex_likelihood, lagged_states = lagged_states)
    end
    return kalman_likelihood(Y, Z, H, T, R, Q, a, P, start, last, presample, ws, data_pattern; kalman_tol = kalman_tol,
                             riccati_tol = riccati_tol, steady_state_start = steady_state_start,
                             complex_likelihood = complex_likelihood, lagged_states = lagged_states)
end

multivariate_loglikelihood(Y, Z, H, T, R, Q::Array{Float64, 3}, a, P, start, last, presample, ws,
                           data_pattern::Vector{Vector{Int}}, options::LikelihoodOptions, steady_state_start,
                           complex_likelihood; lagged_states = nothing) =
    heteroskedastic_multivariate_loglikelihood(Y, Z, H, T, R, Q, a, P, start, last, presample, ws, data_pattern, options,
                                               steady_state_start, complex_likelihood; lagged_states = lagged_states)

# MATLAB's DLIK(2:end): lik(presample + 1:end, :)(:)
store_lik!(ssws::SSWs, lik::AbstractVector, presample) = append!(ssws.lik, view(lik, (presample + 1):length(lik)))
store_lik!(ssws::SSWs, lik::AbstractMatrix, presample) = append!(ssws.lik, vec(lik[(presample + 1):end, :]))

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
