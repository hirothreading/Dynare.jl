# Estimation of a DSGE-VAR: `estimation(dsge_var = <weight>, dsge_varlag = <n>)`, a VAR whose prior is given by the artificial
# observations of the DSGE model (Del Negro and Schorfheide, 2004), with the weight of the prior (the parameter
# `dsge_prior_weight`) calibrated, or estimated (`estimation(dsge_var)`, Adjemian, Darracq Paries and Moyen, 2008).
#
# Ported from Dynare 7.2 (Dynare Team, GPL-3+): matlab/estimation/dsge_var_likelihood.m, check_dsge_var_model.m,
# matlab/var_sample_moments.m, the DSGE-VAR parts of dynare_estimation_init.m, dynare_estimation_1.m, dynare_estimation.m,
# matlab/check_list_of_variables.m, matlab/utilities/dataset/makedataset.m, PosteriorIRF.m, PosteriorIRF_core1.m and
# PosteriorIRF_core2.m.
#
# How it enters the estimation: the observations are wrapped in a `DsgeVarSample`, which holds the sample moments of the VAR.
# The mode searches, the Hessian, the Laplace approximation, mode_check and the MCMC take their objective from
# `newrat_objective` and `DSGELogPosteriorDensity`, whose methods for a `DsgeVarSample` (below) give that of the DSGE-VAR.
# The smoothers and the forecasts are those of the DSGE model, as in MATLAB, on the same observations.
# Parity test: test/parity/dsge_var.

using SpecialFunctions: loggamma

const DSGE_PRIOR_WEIGHT = "dsge_prior_weight"

"""
    DsgeVarSample

The observations of a DSGE-VAR with `lags` lags (observed variables × periods), an `AbstractMatrix`, and the moments of its
sample: `mYY = Y'Y`, `mYX = Y'X` and `mXX = X'X`, where the rows of `Y` are the observations after the first `lags`, and those of
`X` the `lags` observations before (the first lag first) and 1, the constant.

As in MATLAB (makedataset.m, dynare_estimation_init.m), the sample starts `lags` periods before `first_obs`, and the number of
observations of the formulas (`size(sample, 2)`, MATLAB's `dataset_.nobs`) counts these initial observations,
although the sums of the moments don't.
"""
struct DsgeVarSample <: AbstractMatrix{Union{Missing, Float64}}
    data::Matrix{Union{Missing, Float64}}
    lags::Int
    mYY::Matrix{Float64}
    mYX::Matrix{Float64}
    mXX::Matrix{Float64}
end

Base.size(s::DsgeVarSample) = size(s.data)
Base.getindex(s::DsgeVarSample, i::Int, j::Int) = s.data[i, j]

"""
    DsgeVarSample(observations, lags)

The sample of a DSGE-VAR from the observations (observed variables × periods, the `lags` initial ones included). Ported from
matlab/var_sample_moments.m (Dynare 7.2), with a constant: dynare_estimation_init.m always sets `options_.noconstant = 0`.
"""
function DsgeVarSample(observations::AbstractMatrix, lags::Integer)
    any(ismissing, observations) &&
        error("Estimation::DsgeVarLikelihood: I cannot estimate a DSGE-VAR model with missing observations!")
    n, T = size(observations)
    T > lags || error("estimation: dsge_varlag = $lags: the sample has $T observations only")
    y = Matrix{Float64}(observations)
    Y = permutedims(y[:, (lags + 1):T])
    X = ones(T - lags, n*lags + 1)
    for l in 1:lags
        X[:, (l - 1)*n .+ (1:n)] = permutedims(y[:, (lags + 1 - l):(T - l)])
    end
    return DsgeVarSample(Matrix{Union{Missing, Float64}}(observations), lags, Y'*Y, Y'*X, X'*X)
end

#
# The options
#

"""
    dsge_var_options!(context, opt, options)

The options `dsge_var` and `dsge_varlag` in `opt`, the keyword arguments of [`EstimationOptions`](@ref); `options` are those of
the preprocessor. A DSGE-VAR is estimated when the model has the parameter `dsge_prior_weight` (dynare_estimation.m), which the
preprocessor adds for the option `dsge_var`: also in a later `estimation` command without the option. `dsge_varlag` keeps the
value of an earlier command (4 by default). Raises MATLAB's errors for `presample` and observation trends, and errors for what
Dynare.jl doesn't support with `dsge_var`.
"""
function dsge_var_options!(context::Context, opt::Dict{String, Any}, options)
    dsge_var = haskey(context.symboltable, DSGE_PRIOR_WEIGHT)
    opt["dsge_var"] = dsge_var
    lags = context.workspaces[:dsge_varlag] = get(opt, "dsge_varlag", get(context.workspaces, :dsge_varlag, 4))
    opt["dsge_varlag"] = lags
    dsge_var || return opt
    # dynare_estimation_init.m
    get(opt, "presample", 0) == 0 || error("DSGE-VAR does not support the presample option.")
    # check_dsge_var_model.m
    isempty(get(context.workspaces, :observation_trends, ())) ||
        error("Estimation::DsgeVarLikelihood: Linear trend is not yet implemented!")
    get(options, "analytic_derivation", 0) in (0, false) ||
        error("estimation: analytic_derivation is not available with dsge_var (the likelihood of a DSGE-VAR has no analytic derivatives)")
    isempty(context.work.occbin.constraints) || error("estimation: dsge_var with OccBin constraints is not supported")
    get(opt, "heteroskedastic_filter", false) && error("estimation: heteroskedastic_filter with dsge_var is not supported")
    if get(opt, "bayesian_irf", false)
        lags > 0 || error("estimation: bayesian_irf with dsge_varlag = 0 is not supported")
        context.work.params[context.symboltable[DSGE_PRIOR_WEIGHT].orderintype] == Inf &&
            error("estimation: bayesian_irf with dsge_var = inf is not supported (the posterior distribution of the VAR is a point)")
    end
    return opt
end

"""
    dsge_var_data_options!(context, opt)

The options that give the sample ([`data_command_options!`](@ref) after a `data` command). For a DSGE-VAR the sample starts
`dsge_varlag` periods before `first_obs`; an error if the data don't have them (makedataset.m, Dynare 7.2).
"""
function dsge_var_data_options!(context::Context, opt::Dict{String, Any})
    opt["dsge_var"] && opt["dsge_varlag"] > 0 || return data_command_options!(context, opt)
    lags = opt["dsge_varlag"]
    too_early(first_obs, start) =
        error("makedataset: first_obs ($first_obs) - $lags cannot be less than the first date in the dataset ($start)!\n" *
              "Reduce the number of lags in the VAR model or increase the value of first_obs\nto at least first_obs=$(lags + 1).")
    command = get(context.workspaces, :data_command, nothing)
    if command === nothing
        first_obs = get(opt, "first_obs", 1)
        first_obs > lags || too_early(first_obs, 1)
        opt["first_obs"] = first_obs - lags
        get(opt, "nobs", 0) > 0 && (opt["nobs"] += lags)
        return opt
    end
    command.first_obs === nothing && too_early("the first period", "the first period")
    P = typeof(command.first_obs).parameters[1]
    context.workspaces[:data_command] =
        DataCommand(file = command.file, first_obs = command.first_obs - P(lags), last_obs = command.last_obs,
                    nobs = command.nobs > 0 ? command.nobs + lags : 0)
    try
        return data_command_options!(context, opt)
    finally
        context.workspaces[:data_command] = command
    end
end

"""
    dsge_var_variables(context, options, variables)

The variables of the posterior analyses: with `dsge_var` and `bayesian_irf`, the observed variables, whatever the list of
the command (matlab/check_list_of_variables.m, Dynare 7.2).
"""
function dsge_var_variables(context::Context, options, variables::Vector{String})
    options.dsge_var && options.bayesian_irf || return variables
    varobs = String.(context.work.observed_variables)
    isempty(variables) || Set(variables) == Set(varobs) ||
        println("\nPosterior IRFs will be computed for all observed variables.\n")
    return varobs
end

"""
    dsge_var_sample(context, options, observations) -> DsgeVarSample or observations

The [`DsgeVarSample`](@ref) of the estimation of a DSGE-VAR, after MATLAB's checks of the model (measurement errors and
correlated shocks are errors; ported from matlab/estimation/check_dsge_var_model.m, Dynare 7.2); `observations` without `dsge_var`.
"""
function dsge_var_sample(context::Context, options, observations)
    options.dsge_var || return observations
    types = context.work.estimated_parameters.parametertype
    if any(in((EstSDMeasurement, EstVarMeasurement, EstCorrMeasurement)), types) || any(!iszero, context.work.Sigma_m)
        error("Estimation::DsgeVarLikelihood: Measurement errors are not allowed!")
    end
    Sigma_e = context.models[1].Sigma_e
    if EstCorrShock in types || any(!iszero, Sigma_e[i, j] for j in axes(Sigma_e, 2) for i in (j + 1):size(Sigma_e, 1))
        error("Estimation::DsgeVarLikelihood: Structural innovations cannot be correlated using Dynare's interface! " *
              "Introduce the correlations in the model block instead.")
    end
    return DsgeVarSample(observations, options.dsge_varlag)
end

#
# The likelihood
#

# log(det(A)) as MATLAB computes it for a real matrix, complex if the determinant is negative; from the LU decomposition, without
# the product of its diagonal, which is Inf or 0 in MATLAB when the determinant is not a floating-point number
function logdet_complex(A::AbstractMatrix)
    l, s = logabsdet(A)
    return complex(l, s < 0 ? Float64(π) : 0.0)
end

# the smallest weight for which the prior of the VAR is proper
dsge_var_minimum_weight(s::DsgeVarSample) = (size(s.mXX, 1) + size(s, 1))/size(s, 2)

# get_error_message.m, code 51
dsge_var_weight_message(context::Context, s::DsgeVarSample) =
    @sprintf("\n The dsge_prior_weight is dsge_var=%5.4f, but must be at least %5.4f for the prior to be proper.\n You are estimating a DSGE-VAR model, but the value of the dsge prior weight is too low!",
             context.work.params[context.symboltable[DSGE_PRIOR_WEIGHT].orderintype], dsge_var_minimum_weight(s))

"""
    dsge_var_evaluation(θ, context, sample, ssws) -> NamedTuple

The DSGE-VAR at the estimated parameters `θ`. Ported from matlab/estimation/dsge_var_likelihood.m (Dynare 7.2), the prior density of
the parameters left out. The equation numbers are those of Del Negro and Schorfheide (2004). Returns

- `loglik`: the log likelihood, (A.2), or (33) for an infinite weight;
- `PHI_tilde`, `SIGMA_u_tilde`: the coefficients (rows: the observed variables at lag 1, at lag 2, ..., the constant; columns: the
  equations), (28), and the covariance matrix of the innovations, (29), of the VAR; `iXX`: the inverse of `λ T Γ_XX* + X'X`;
- the prior: `PHI_star`, (22), `SIGMA_u_star`, (23), and `iGXX_star`, the inverse of `Γ_XX*`;
- `weight`: λ.

Throws a [`CovarianceMatrixError`](@ref) with MATLAB's code and penalty where the prior is not proper (51), and where
the covariance matrix of the innovations is not positive definite, that of the VAR (52) or that of the prior (53), and the exceptions of
[`loglikelihood`](@ref) where the DSGE model has no solution. `ssws`: the workspace of the solution.
"""
function dsge_var_evaluation(θ, context::Context, sample::DsgeVarSample, ssws::SSWs)
    LRE = LinearRationalExpectations
    model = context.models[1]
    results = context.results.model_results[1]
    n, T = size(sample)              # MATLAB's NumberOfObservedVariables and NumberOfObservations
    p = sample.lags
    k = n*p + 1                      # NumberOfParameters
    set_estimated_parameters!(context, collect(θ))
    check_definiteness_estimation!(context)
    λ = context.work.params[context.symboltable[DSGE_PRIOR_WEIGHT].orderintype]
    λ < (k + n)/T && throw(CovarianceMatrixError(51, abs(T*λ - (k + n))))
    # the solution of the DSGE model, as loglikelihood
    compute_steady_state!(context)
    retry_with_matlab_qz_criterium(context, ssws.stoch_simul_options) do options
        compute_stoch_simul!(context, ssws.dynamicws, ssws.cssws, context.work.params, options; variance_decomposition = false)
    end
    solution = results.linearrationalexpectations
    # a unit root with lik_init = 1 is MATLAB's error 3 (qz_criterium = 1 - 1e-6), as in newrat_objective
    matlab_blanchard_kahn_holds(context) || occbin_check_unit_roots(context)
    compute_variance!(solution, model.Sigma_e, workspace(LRE.VarianceWs, context))
    obs = ssws.obs_idx
    ys = results.trends.endogenous_steady_state[obs]
    loglinear = context.work.likelihood.loglinear
    loglinear && loglinear_check(context)
    constant = loglinear ? log.(ys) : ys
    # the autocovariances of the observed variables, E(y_t y_{t-l}') = Γ[l + 1] - constant*constant'
    states = model.i_bkwrd_b
    M = solution.endogenous_variance[:, obs]
    all(isfinite, view(M, obs, :)) && all(isfinite, view(M, states, :)) ||
        error("estimation: dsge_var with a model that has unit roots is not supported (the moments of the DSGE model don't exist)")
    Γ = Vector{Matrix{Float64}}(undef, p + 1)
    for l in 0:p
        l > 0 && (M = solution.g1_1*M[states, :])
        Γ[l + 1] = M[obs, :]
        # the logarithms: the deviations of the variables divided by the steady state
        loglinear && (Γ[l + 1] ./= ys .* ys')
        Γ[l + 1] .+= constant .* constant'
    end
    # the moments of the regressors of the VAR in the DSGE model
    GYX = zeros(n, k)
    GXX = zeros(k, k)
    block(i) = ((i - 1)*n + 1):(i*n)
    for i in 1:p
        GYX[:, block(i)] = Γ[i + 1]
        GXX[block(i), k] = constant
        GXX[k, block(i)] = constant
        for j in 1:p
            GXX[block(i), block(j)] = j >= i ? Γ[j - i + 1] : Γ[i - j + 1]'
        end
    end
    GYX[:, k] = constant
    GXX[k, k] = 1
    GYY = Γ[1]
    iGXX = inv(GXX)
    PHI_star = iGXX*GYX'                             # (22)
    SIGMA_u_star = GYY - GYX*PHI_star                # (23)
    ok, penalty = ispd(SIGMA_u_star)
    ok || throw(CovarianceMatrixError(53, penalty))
    if isinf(λ)
        # (33)
        S = sample.mYY - (sample.mYX*PHI_star)' - sample.mYX*PHI_star + PHI_star'*sample.mXX*PHI_star
        lik = 0.5*(T*(logdet_complex(SIGMA_u_star) + n*log(2π)) + tr(inv(SIGMA_u_star)*S))
        SIGMA_u_tilde, PHI_tilde, iXX = SIGMA_u_star, PHI_star, iGXX
    else
        XX = λ*T*GXX + sample.mXX
        YX = λ*T*GYX + sample.mYX
        iXX = inv(XX)
        S = λ*T*GYY + sample.mYY - YX*iXX*YX'
        ok, penalty = ispd(S)
        ok || throw(CovarianceMatrixError(52, penalty))
        SIGMA_u_tilde = S/(T*(1 + λ))                # (29)
        PHI_tilde = iXX*YX'                          # (28)
        # (A.2)
        lik = 0.5*n*logdet_complex(XX) + 0.5*((λ + 1)*T - k)*logdet_complex(S) -
              0.5*n*logdet_complex(λ*T*GXX) - 0.5*(λ*T - k)*logdet_complex(λ*T*SIGMA_u_star) +
              0.5*n*T*log(2π) - 0.5*log(2)*n*((λ + 1)*T - k) + 0.5*log(2)*n*(λ*T - k) -
              sum(loggamma(0.5*((1 + λ)*T - k + 1 - i)) for i in 1:n) + sum(loggamma(0.5*(λ*T - k + 1 - i)) for i in 1:n)
    end
    # infinite (MATLAB's code 50), not a number (45) or complex (46)
    loglik = isinf(lik) ? -Inf : isnan(lik) ? NaN : imag(lik) != 0 ? throw(ComplexLikelihoodError()) : -real(lik)
    return (loglik = loglik, PHI_tilde = PHI_tilde, SIGMA_u_tilde = SIGMA_u_tilde, iXX = iXX, PHI_star = PHI_star,
            SIGMA_u_star = SIGMA_u_star, iGXX_star = iGXX, weight = λ)
end

"""
    loglikelihood(θ, context, sample::DsgeVarSample, ssws)

The log likelihood of a DSGE-VAR ([`dsge_var_evaluation`](@ref)); it has no contributions per period (`ssws.lik` is empty).
"""
function loglikelihood(θ, context::Context, sample::DsgeVarSample, ssws::SSWs{T, I})::T where {T<:Real, I<:Integer}
    empty!(ssws.lik)
    return dsge_var_evaluation(θ, context, sample, ssws).loglik
end

"""
    newrat_objective(context, sample::DsgeVarSample, varobs; ...)

The objective of the mode searches for a DSGE-VAR: that of the DSGE model ([`newrat_objective`](@ref)) with the likelihood of the
DSGE-VAR and MATLAB's codes 51 to 53, without contributions per period (dsge_var_likelihood.m returns an empty fourth
output): newrat then uses no outer product of the gradients.
"""
function newrat_objective(context::Context, sample::DsgeVarSample, varobs; kwargs...)
    f = invoke(newrat_objective, Tuple{Context, Any, Any}, context, sample, varobs; kwargs...)
    return function (x)
        fval, code, penalty, _ = f(x)
        return fval, code, penalty, Float64[]
    end
end

"""
    DsgeVarLogPosteriorDensity

The log posterior density of the parameters of a DSGE-VAR, `θ -> ` log prior + log likelihood, `-Inf` where the model or the weight of
the prior is not admissible: what `DSGELogPosteriorDensity(context, sample, varobs)` gives for a [`DsgeVarSample`](@ref).
"""
struct DsgeVarLogPosteriorDensity
    dimension::Int
    context::Context
    sample::DsgeVarSample
    ssws::SSWs{Float64, Int}
end

DSGELogPosteriorDensity(context, sample::DsgeVarSample, obsvarnames) =
    DsgeVarLogPosteriorDensity(length(context.work.estimated_parameters), context, sample, SSWs(context, sample.data, obsvarnames))

LogDensityProblems.capabilities(::DsgeVarLogPosteriorDensity) = LogDensityProblems.LogDensityOrder{0}()
LogDensityProblems.dimension(p::DsgeVarLogPosteriorDensity) = p.dimension
LogDensityProblems.logdensity(p::DsgeVarLogPosteriorDensity, θ) = p(θ)

function (problem::DsgeVarLogPosteriorDensity)(θ)
    context = problem.context
    # outside the try: a ModelFunctionsError is not a failure of the model at θ
    ensure_model_functions!(context)
    try
        return logpriordensity(θ, context.work.estimated_parameters) + loglikelihood(θ, context, problem.sample, problem.ssws)
    catch e
        e isa Union{ModelFunctionsError, InterruptException} && rethrow()
        @debug e
        return -Inf
    end
end

#
# The results at the posterior mode
#

"""
    DsgeVarResults

The DSGE-VAR at the posterior mode (MATLAB's `oo_.dsge_var.posterior_mode`): see [`dsge_var_evaluation`](@ref). In addition,
`artificial_sample_size`, the number of artificial observations of the prior (its integer part), `df`, the degrees of freedom of the
prior, and `lags`.
"""
struct DsgeVarResults
    lags::Int
    weight::Float64
    PHI_tilde::Matrix{Float64}
    SIGMA_u_tilde::Matrix{Float64}
    iXX::Matrix{Float64}
    PHI_star::Matrix{Float64}
    SIGMA_u_star::Matrix{Float64}
    iGXX_star::Matrix{Float64}
    artificial_sample_size::Float64
    df::Float64
end

"""
    dsge_var_results(context = context) -> DsgeVarResults

The DSGE-VAR at the posterior mode of the last `estimation(dsge_var)`, `nothing` if there is none.
"""
dsge_var_results(context::Context = context) = get(context.workspaces, :dsge_var, nothing)

# after the mode search (dynare_estimation_1.m); nothing for the estimation of a DSGE model
store_dsge_var_mode!(context::Context, mode, observations, varobs) = nothing

function store_dsge_var_mode!(context::Context, mode, sample::DsgeVarSample, varobs)
    v = dsge_var_evaluation(mode, context, sample, SSWs(context, sample.data, varobs))
    artificial = trunc(v.weight*size(sample, 2))
    context.workspaces[:dsge_var] =
        DsgeVarResults(sample.lags, v.weight, v.PHI_tilde, v.SIGMA_u_tilde, v.iXX, v.PHI_star, v.SIGMA_u_star, v.iGXX_star,
                       artificial, artificial - size(sample.mXX, 1) - size(sample, 1))
    return nothing
end

#
# After the estimation: the smoothers of the DSGE model, on the sample with its initial observations (MATLAB's dataset_)
#

estimation_smoother!(context, θ, sample::DsgeVarSample, varobs, options::EstimationOptions; kwargs...) =
    estimation_smoother!(context, θ, sample.data, varobs, options; kwargs...)

posterior_smoother(context::Context, draws::AbstractMatrix, sample::DsgeVarSample, varobs; kwargs...) =
    posterior_smoother(context, draws, sample.data, varobs; kwargs...)

"""
    posterior_irf_bvardsge_results(context = context) -> PosteriorIRFResults

The posterior IRFs of the VAR of the last `estimation(dsge_var, bayesian_irf)` (MATLAB's `oo_.PosteriorIRF.bvardsge`), `nothing` if
there are none; those of the DSGE model are in [`posterior_irf_results`](@ref).
"""
posterior_irf_bvardsge_results(context::Context = context) = get(context.workspaces, :posterior_irf_bvardsge, nothing)

"""
    posterior_irf(context, draws, sample::DsgeVarSample, varobs; variables, rng = Random.default_rng(), normal = nothing, ...)

The posterior IRFs of a DSGE-VAR: returns those of the DSGE model, as for its estimation, and stores those of the VAR
([`posterior_irf_bvardsge_results`](@ref)), ported from matlab/estimation/PosteriorIRF_core1.m (Dynare 7.2): at each parameter draw, a
draw of the covariance matrix of the innovations (inverse Wishart) and of the coefficients (normal) of the VAR, again until the VAR
is not explosive. The impact of the shocks is the Cholesky factor of the covariance matrix times the rotation of the DSGE model: the
orthogonal matrix of the QR decomposition of its impact matrix. `relative_irf` doesn't change the IRFs of the VAR (as in MATLAB), and
a response whose range over the periods is at most 1e-10 is zero. As many shocks as observed variables are needed, and `variables` must
be the observed variables. `normal(m, n)`: the source of the standard normal draws, MATLAB's `randn(m, n)` ([`BvarSampler`](@ref)).
"""
function posterior_irf(context::Context, draws::AbstractMatrix, sample::DsgeVarSample, varobs; variables::Vector{String},
                       irf::Integer = 40, irf_shocks::Vector{String} = String[], conf_sig::Real = 0.9, display::Bool = true,
                       rng = Random.default_rng(), normal = nothing, kwargs...)
    variables == String.(varobs) || error("PosteriorIRF: with dsge_var the variables are the observed variables, in their order")
    dsge = invoke(posterior_irf, Tuple{Context, AbstractMatrix, Any, Any}, context, draws, sample, varobs; variables = variables,
                  irf = irf, irf_shocks = irf_shocks, conf_sig = conf_sig, display = display, kwargs...)
    model = context.models[1]
    n, T = size(sample)
    model.exogenous_nbr == n || error("estimation: bayesian_irf with dsge_var needs as many shocks as observed variables")
    H = irf > 0 ? Int(irf) : 40
    exo = String.(get_exogenous(context.symboltable))
    ishocks = [findfirst(==(s), exo) for s in dsge.shocks]
    ssws = SSWs(context, sample.data, varobs)
    start = mode_search_steady_state_start(context)
    B = size(draws, 1)
    stock = zeros(H, n, length(ishocks), B)
    source = normal === nothing ? (r, c) -> randn(rng, r, c) : normal
    for b in 1:B
        reset_steady_state_start!(context, start)
        v = dsge_var_evaluation(collect(Float64, draws[b, :]), context, sample, ssws)
        impact = context.results.model_results[1].linearrationalexpectations.g1_2[ssws.obs_idx, :] .* sqrt.(diag(model.Sigma_e))'
        F = qr(Matrix(impact'))
        rotation = Matrix(F.Q) .* map(x -> x < 0 ? -1.0 : 1.0, diag(F.R))'        # qr2.m: a positive diagonal of R
        df = floor(Int, T*(1 + v.weight)) - size(v.PHI_tilde, 1)
        sampler = BvarSampler(BvarDistribution(df, v.SIGMA_u_tilde*T*(v.weight + 1), v.iXX, v.PHI_tilde), n, sample.lags, source)
        local SIGMA_lower_chol
        while true
            SIGMA_lower_chol = draw!(sampler)[2]
            any(>(1.000000001), abs.(eigvals(sampler.companion))) || break
        end
        response = zeros(n*sample.lags, n)
        response[1:n, :] = SIGMA_lower_chol*rotation'
        responses = zeros(H, n, n)
        for h in 1:H
            h > 1 && (response = sampler.companion*response)
            responses[h, :, :] = view(response, 1:n, :)
        end
        for (k, i) in enumerate(ishocks), j in 1:n
            r = view(responses, :, j, i)
            maximum(r) - minimum(r) > 1e-10 && (stock[:, j, k, b] .= r)
        end
    end
    display && println("Posterior (bvar-dsge) IRFs: $B parameter draws")
    context.workspaces[:posterior_irf_bvardsge] =
        PosteriorIRFResults(copy(variables), copy(dsge.shocks), posterior_moments_array(stock, conf_sig), Matrix{Float64}(draws))
    return dsge
end

# after the MCMC: the graphs of the posterior IRFs again, with those of the VAR; nothing for the estimation of a DSGE model
plot_dsge_var_irf!(context::Context, observations, options) = nothing

function plot_dsge_var_irf!(context::Context, ::DsgeVarSample, options)
    options.bayesian_irf && !options.nograph && !options.posterior_nograph || return nothing
    dsge, var = posterior_irf_results(context), posterior_irf_bvardsge_results(context)
    (dsge === nothing || var === nothing) && return nothing
    figs = dsge_var_irf_figures(dsge, var, String.(get_exogenous(context.symboltable)); threshold = options.irf_plot_threshold,
                                relative_irf = options.relative_irf)
    draw_graph_figures!(figs, context, options.graph_format)
    context.workspaces[:posterior_irf_graphs] = figs
    return nothing
end

"""
    dsge_var_irf_figures(dsge, var, exogenous_names; threshold = 1e-10, relative_irf = false) -> Vector{GraphFigure}

The figures of the posterior IRFs of a DSGE-VAR (ported from matlab/estimation/PosteriorIRF_core2.m, Dynare 7.2): those of the DSGE model
([`posterior_irf_figures`](@ref)), the areas from the smallest lower bound of the two HPD bands, and in dashed lines the mean
(width 2) and the HPD band (width 1) of the IRFs of the VAR.
"""
function dsge_var_irf_figures(dsge, var, exogenous_names::Vector{String}; threshold::Real = 1e-10, relative_irf::Bool = false)
    H = size(var.irf.mean, 1)
    x = collect(1.0:H)
    all_figs = GraphFigure[]
    for shock in exogenous_names
        figs = posterior_irf_figures(dsge, [shock]; threshold = threshold, relative_irf = relative_irf)
        k = findfirst(==(shock), var.shocks)
        value(a, j) = k === nothing ? zeros(H) : a[:, j, k]
        for fig in figs
            fig.panels = map(fig.panels) do panel
                j = findfirst(==(panel.title), var.variables)
                m, lo, hi = value(var.irf.mean, j), value(var.irf.hpd_inf, j), value(var.irf.hpd_sup, j)
                ylo, yhi = min(panel.ylim[1], minimum(m)), max(panel.ylim[2], maximum(m))
                band = any(s -> s.kind == :area, panel.series)      # none when the HPD bounds are NaN
                band && (ylo = min(ylo, minimum(lo)); yhi = max(yhi, maximum(hi)))
                series = [s.kind == :area ? graph_area(s.x, s.y, min(s.base, minimum(lo)); color = s.color) : s for s in panel.series]
                push!(series, GraphSeries(x, m; color = MATLAB_BLACK, linestyle = "--", width = 2))
                band && append!(series, [GraphSeries(x, y; color = MATLAB_BLACK, linestyle = "--", width = 1) for y in (lo, hi)])
                GraphPanel(panel.position, panel.title, series, panel.xlim, (ylo, yhi))
            end
        end
        append!(all_figs, figs)
    end
    return all_figs
end
