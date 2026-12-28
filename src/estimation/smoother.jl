# The smoother of the estimation command (option `smoother`) for linear models.
# Ported from matlab/kalman/DsgeSmoother.m, matlab/kalman/store_smoother_results.m and
# matlab/kalman/save_display_classical_smoother_results.m (Dynare 7.2): the classical smoother at
# the posterior mode (or at the mode file's point) after the mode search, without MCMC.

"""
    SmootherResults

The smoother's results, in levels (the steady state added), as MATLAB Dynare's `oo_` fields
(matlab/kalman/store_smoother_results.m, Dynare 7.2). Periods are in rows, variables in columns,
in the order of `endogenous_names` (all endogenous variables, auxiliary ones included, in
declaration order) and `exogenous_names`.

- `smoothed_variables`: `oo_.SmoothedVariables`, E(y_t | all data).
- `updated_variables`: `oo_.UpdatedVariables`, E(y_t | data up to t).
- `filtered_variables`: `oo_.FilteredVariables`; row t is E(y_{t+1} | data up to t).
- `filter_step_ahead`, `filtered_variables_k_step_ahead`: `options_.filter_step_ahead` and
  `oo_.FilteredVariablesKStepAhead`, an array (step, variable, period) over T + max(steps)
  periods; entry (k, :, t + k) is E(y_{t+k} | data up to t), and the steady state where no
  forecast exists.
- `smoothed_shocks`: `oo_.SmoothedShocks`.
- `smoothed_measurement_errors`: `oo_.SmoothedMeasurementErrors` (columns: observed variables); NaN where
  the variable is not observed, except with the univariate smoother and correlated measurement errors.
- `state_uncertainty`: `oo_.Smoother.State_uncertainty` (variable, variable, period), the
  variance of y_t given all data, or `nothing` without `smoothed_state_uncertainty`.
- `initial_state`: `oo_.Smoother.Init_State_Vector`, E(y_0 | all data) (declaration order).
"""
struct SmootherResults
    endogenous_names::Vector{String}
    exogenous_names::Vector{String}
    observed_names::Vector{String}
    smoothed_variables::Matrix{Float64}
    updated_variables::Matrix{Float64}
    filtered_variables::Matrix{Float64}
    filter_step_ahead::Vector{Int}
    filtered_variables_k_step_ahead::Array{Float64, 3}
    smoothed_shocks::Matrix{Float64}
    smoothed_measurement_errors::Matrix{Float64}
    state_uncertainty::Union{Nothing, Array{Float64, 3}}
    initial_state::Vector{Float64}
end

"""
    smoother_state_space(context, observations, varobs; loglinear = false)

The state space of the linear smoother of the estimation command, all endogenous variables in
declaration order as state, at the current solution of `context` (MATLAB: DsgeSmoother.m's
`dynare_resolve` and `kalman_transition_matrix`, Dynare 7.2): `Y` the observations in deviations
from the constant of the measurement equation, `Z`, `H`, `T`, `R`, `Q`, the initial variance `P0`
(`lik_init` 1, 2, 4 or 5), `obs_ids`, `ys` (the steady state, in levels) and `constant` (the constant of
every variable: `ys`, or `log.(ys)` with `loglinear`).

With `loglinear` (MATLAB's options_.loglinear: stochastic_solvers.m and dsge_likelihood.m), the
state is the logarithm of the variables: the first-order solution in levels is rescaled,
`T[i, j] * ys[j] / ys[i]` and `R[i, :] / ys[i]` (as stochastic_solvers.m rescales `ghx`, `ghu`),
the unconditional variance `P0[i, j] / (ys[i] ys[j])` (the Lyapunov equation of the rescaled
system; MATLAB solves that equation directly), and the observations (already in logs) are taken
in deviations from `log(ys)`. As in MATLAB, every variable must have a positive steady state;
auxiliary variables for lagged or leaded exogenous variables (which MATLAB doesn't log) raise an
error.
"""
function smoother_state_space(context::Context, observations, varobs; loglinear::Bool = false)
    model = context.models[1]
    symboltable = context.symboltable
    results = context.results.model_results[1]
    LRE_results = results.linearrationalexpectations
    context.work.likelihood.lik_init in (1, 2, 4, 5) ||
        error("estimation: the smoother with lik_init = $(context.work.likelihood.lik_init) is not supported yet")
    context.work.likelihood.lik_init != 1 || count(LRE_results.stationary_variables) == model.endogenous_nbr ||
        error("estimation: the smoother of models with unit roots (diffuse filter) is not supported yet")
    ns = model.endogenous_nbr
    ys = Vector{Float64}(results.trends.endogenous_steady_state)
    Y = Matrix{Union{Missing, Float64}}(observations)
    ny, nobs = size(Y)
    obs_ids = [symboltable[String(v)].orderintype for v in varobs]
    if loglinear
        loglinear_check(context)
        for t in 1:nobs, i in 1:ny
            ismissing(Y[i, t]) || (Y[i, t] -= log(ys[obs_ids[i]]))
        end
    else
        detrend_data!(Y, context, varobs, dim = 1)
    end
    Z = zeros(ny, ns)
    for i in 1:ny
        Z[i, obs_ids[i]] = 1.0
    end
    H = Matrix{Float64}(context.work.Sigma_m)
    T = zeros(ns, ns)
    T[:, model.i_bkwrd_b] .= LRE_results.g1_1
    R = Matrix{Float64}(LRE_results.g1_2)
    Q = Matrix{Float64}(model.Sigma_e)
    # the variance of the state in period 1 (DsgeSmoother.m): with lik_init = 1 the unconditional
    # variance, with lik_init = 2 Harvey_scale_factor * I over all the smoother's variables (here
    # all endogenous variables; a_0 = 0 and no T P T' + R Q R' step)
    likelihood_options = context.work.likelihood
    P0 = likelihood_options.lik_init == 1 ? Matrix{Float64}(LRE_results.endogenous_variance) :
         likelihood_options.harvey_scale_factor * Matrix{Float64}(I, ns, ns)
    if loglinear
        T .= T .* transpose(ys) ./ ys
        R ./= ys
        likelihood_options.lik_init == 1 && (P0 ./= ys .* transpose(ys))
    end
    # lik_init 4 and 5: from the matrices of the state space (initial_variance.jl)
    likelihood_options.lik_init in (4, 5) && (P0 = smoother_initial_variance(context, T, R, Q, Z, H))
    constant = loglinear ? log.(ys) : copy(ys)
    # the covariance matrix of the shocks of each period (heteroskedastic_filter; else Q itself): only the initial
    # variance is that of Q
    Qvec = heteroskedastic_covariances(context, Q, nobs)
    return (Y = Y, Z = Z, H = H, T = T, R = R, Q = Qvec === nothing ? Q : Qvec, P0 = P0, obs_ids = obs_ids, ys = ys,
            constant = constant)
end

"""
    loglinear_check(context)

The conditions of MATLAB's `loglinear` option (stochastic_solvers.m, Dynare 7.2): a strictly
positive steady state, and no auxiliary variables for lagged or leaded exogenous variables
(MATLAB doesn't take their logarithm; not ported).
"""
function loglinear_check(context::Context)
    for a in context.models[1].auxiliary_variables
        get(a, "type", -1) in (2, 3) &&
            error("estimation: loglinear with auxiliary variables for lagged exogenous variables is not supported yet")
    end
    any(<=(0), context.results.model_results[1].trends.endogenous_steady_state) &&
        error("estimation: the loglinearization of the model cannot be performed, because the steady state is not strictly positive")
    return nothing
end

# the covariance matrices of the shocks for KalmanFilterTools' smoothers, whose shocks of period t move the state from t
# to t + 1
next_period_shocks(Q::AbstractMatrix) = Q
next_period_shocks(Q::AbstractArray{Float64, 3}) = Q[:, :, 2:end]

# the constant of each variable in the smoother's results (store_smoother_results.m): `constant`,
# except for the observed variables with prefilter = 1, whose constant is the mean of the data
function smoother_constants(constant, obs_ids, observed_constant)
    c = copy(constant)
    observed_constant === nothing || (c[obs_ids] .= observed_constant)
    return c
end

# oo_.FilteredVariablesKStepAhead (store_smoother_results.m): step × variable × (nobs + max step),
# the k-step ahead forecasts `aK` (deviations) plus the constant of each variable. As MATLAB, the
# constant `observed` of the observed variables (the mean of the data with prefilter = 1) is only
# added where a forecast exists (periods k + 1 to nobs + k of step k); elsewhere, as for the other
# variables, the entry is `constant` (the steady state, or its log)
function kstep_levels(aK, steps, constant, observed, nobs)
    isempty(steps) && return zeros(0, size(aK, 2), 0)
    kstep = aK[steps, :, :] .+ reshape(constant, 1, :, 1)
    for (j, k) in enumerate(steps), i in eachindex(constant)
        observed[i] == constant[i] && continue
        for t in (k + 1):(nobs + k)
            kstep[j, i, t] = aK[k, i, t] + observed[i]
        end
    end
    return kstep
end

"""
    univariate_smoother_needed(context, e::Exception) -> true

What MATLAB's DsgeSmoother.m (Dynare 7.2) does when its multivariate smoother stops at a forecast error
variance (the exception `e` of KalmanFilterTools' smoothers): the univariate smoother runs instead (`true`),
except where the variance is singular (or negative) after the diffuse periods: then MATLAB stops with the
error of get_error_message.m (code 422), raised here, unless `noprint` is set
(`context.workspaces[:noprint]`, MATLAB's `options_.noprint`). Other exceptions are rethrown.
"""
function univariate_smoother_needed(context::Context, e::Exception)
    e isa UnivariateSmootherRequired && return true
    e isa SingularForecastVariance || throw(e)
    get(context.workspaces, :noprint, false) === true && return true
    error("Kalman filter: F is singular in stationary period. Stochastic singularity detected.")
end

"""
    run_univariate_smoother(Y, Z, H, T, R, Q, a1, Pinf, Pstar, kalman_tol, diffuse_kalman_tol; kwargs...)

The univariate smoother (KalmanFilterTools' `univariate_kalman_smoother`, a port of
matlab/kalman/missing_DiffuseKalmanSmootherH3_Z.m) as DsgeSmoother.m (Dynare 7.2) calls it: with correlated
measurement errors the state vector is augmented with them (Durbin and Koopman (2012) section 6.4.3), and they
are taken out of the results again; the smoothed measurement errors are then those of the state vector, also in
periods without observation, otherwise `Y - Z alphahat` (NaN where not observed). `Pinf`: the diffuse initial
variance (zeros without diffuse filter); `Pinf_Pstar` computes the initial variances of the augmented state
vector from its `T`, `R`, `Q` (the diffuse filter), otherwise they are augmented with zeros and `H`.
`Q` may be an array with the matrix of each period ([`heteroskedastic_covariances`](@ref)), then the initial variances are
those of `Q0`, the shocks' own covariance matrix.
"""
function run_univariate_smoother(Y, Z, H, T, R, Q, a1, Pinf, Pstar, kalman_tol, diffuse_kalman_tol;
                                 Pinf_Pstar = nothing, Q0 = Q, kwargs...)
    ny, nobs = size(Y)
    ns, np = size(R)
    H1, Z1, T1, R1, Q1, expanded = univariate_measurement(H, Z, T, R, Q)
    if expanded
        a1 = vcat(a1, zeros(ny))
        if Pinf_Pstar === nothing
            Pstar = cat(Pstar, H; dims = (1, 2))
            Pinf = cat(Pinf, zeros(ny, ny); dims = (1, 2))
        else
            Pstar, Pinf = Pinf_Pstar(T1, R1, append_measurement_errors(Q0, H))
        end
    end
    data_pattern = [findall(!ismissing, view(Y, :, t)) for t in 1:nobs]
    s = univariate_smoother(Y, Z1, H1, T1, R1, Q1, a1, Pinf, Pstar, kalman_tol, diffuse_kalman_tol,
                            data_pattern; kwargs...)
    expanded || return s
    k = 1:ns
    kv = size(s.V, 1) == ns + ny ? k : vcat(k, (ns + ny) .+ (1:np))
    return (a1 = s.a1[k, :], att = s.att[k, :], alphahat = s.alphahat[k, :], etahat = s.etahat[1:np, :],
            epsilonhat = s.etahat[(np + 1):end, :], aK = s.aK[:, k, :], P1 = s.P1[k, k, :], V = s.V[kv, kv, :],
            alphahat0 = s.alphahat0[k], d = s.d, PK = s.PK === nothing ? nothing : s.PK[:, k, k, :],
            decomp = s.decomp === nothing ? nothing : s.decomp[:, k, 1:np, :],
            aalphahat = isempty(s.aalphahat) ? s.aalphahat : s.aalphahat[k, :],
            eetahat = isempty(s.eetahat) ? s.eetahat : s.eetahat[1:np, :],
            aalphahat0 = isempty(s.aalphahat0) ? s.aalphahat0 : s.aalphahat0[k])
end

"""
    missing_measurement_errors!(epsilonh, Y, H, univariate)

The smoothed measurement errors (observed variable × period) where `Y` is `missing` or NaN, as DsgeSmoother.m
(Dynare 7.2): NaN (`Y - Z alphahat`), but with the univariate smoother (`univariate`: `kalman_algo` 2 or 4) and
correlated measurement errors, which MATLAB then puts in the state vector, their expectation given those of the
variables observed in the period, `H[m, o] inv(H[o, o]) epsilonh[o]` (0 if there are none).
"""
function missing_measurement_errors!(epsilonh::AbstractMatrix, Y::AbstractMatrix, H::AbstractMatrix, univariate::Bool)
    # DsgeSmoother.m's test of a diagonal H
    expanded = univariate && !all(abs.(H .- Diagonal(diag(H))) .< 1e-14)
    unobserved(y) = ismissing(y) || isnan(y)
    for t in axes(Y, 2)
        any(unobserved, view(Y, :, t)) || continue
        m = findall(unobserved, view(Y, :, t))
        if expanded
            o = findall(!unobserved, view(Y, :, t))
            epsilonh[m, t] = isempty(o) ? zeros(length(m)) : H[m, o] * (pinv(H[o, o]) * epsilonh[o, t])
        else
            epsilonh[m, t] .= NaN
        end
    end
    return epsilonh
end

"""
    dsge_smoother(context, observations, varobs; filter_step_ahead = Int[],
                  state_uncertainty = false, a_initial = nothing, loglinear = false,
                  observed_constant = nothing, kalman_algo = context.work.likelihood.kalman_algo)

The Kalman smoother of a linear model at the current parameters of `context` (the model must
have been solved at them). The state vector is all endogenous variables, its initial variance
the unconditional one (`lik_init = 1`, MATLAB's default; models with unit roots raise an
error). `a_initial` (`calib_smoother` with a `filter_initial_state` block): the prediction of the
state for period 1, in deviations from the steady state (DsgeSmoother.m's `T*a_initial`); by
default 0. `loglinear`: the state space in logarithms, `observations` already in logs (see
[`smoother_state_space`](@ref)). `observed_constant` (estimation with `prefilter = 1`, the
observations demeaned): the constant added back to the observed variables, the mean of the data
(store_smoother_results.m); the other variables get their steady state. Returns a
[`SmootherResults`](@ref).

Where the forecast error variance of a period is not positive definite (a negative calibrated variance, an
indefinite covariance matrix), as MATLAB: an error if it is singular or a variance is negative
([`univariate_smoother_needed`](@ref)), otherwise its inverse is used whatever its signs; with `kalman_algo` 2
or 4 (the univariate smoother) the observations with such a variance are skipped
([`run_univariate_smoother`](@ref)).
Ported from matlab/kalman/DsgeSmoother.m and matlab/kalman/store_smoother_results.m (Dynare 7.2).
"""
function dsge_smoother(context::Context, observations, varobs; filter_step_ahead = Int[],
                       state_uncertainty::Bool = false, a_initial = nothing, loglinear::Bool = false,
                       observed_constant = nothing, kalman_algo::Int = context.work.likelihood.kalman_algo)
    # Var(y_t | all data) needs the KalmanFilterTools fork of [sources] (0.1.7-DEV): 0.1.6
    # computes it with N_t instead of N_{t-1} (Durbin and Koopman 4.44)
    model = context.models[1]
    symboltable = context.symboltable
    ss = smoother_state_space(context, observations, varobs; loglinear = loglinear)
    ns = model.endogenous_nbr
    np = model.exogenous_nbr
    Y, Z, H, T, R, Q, P0 = ss.Y, ss.Z, ss.H, ss.T, ss.R, ss.Q, ss.P0
    ny, nobs = size(Y)
    c = zeros(ny)
    d = zeros(ns)
    a = zeros(ns, nobs + 1)          # a[:, t]: E(y_t | data up to t - 1)
    a_initial === nothing || (a[:, 1] .= a_initial)
    att = zeros(ns, nobs)            # E(y_t | data up to t)
    P = zeros(ns, ns, nobs + 1)
    Ptt = zeros(ns, ns, nobs)
    P[:, :, 1] .= P0
    alphah = zeros(ns, nobs)
    epsilonh = zeros(ny, nobs)
    etah = zeros(np, nobs)
    Valpha = state_uncertainty ? zeros(ns, ns, nobs) : zeros(ns, ns, 0)
    Vepsilon = zeros(ny, ny, 0)
    Veta = zeros(np, np, 0)
    data_pattern = [findall(.!ismissing.(view(Y, :, t))) for t in 1:nobs]
    kws = KalmanSmootherWs{Float64, Int64}(ny, ns, np, nobs)
    kalman_tol = context.work.likelihood.kalman_tol
    univariate = nothing
    try
        kalman_smoother!(Y, c, Z, H, d, T, R, next_period_shocks(Q), a, att, P, Ptt, alphah, epsilonh, etah, Valpha,
                         Vepsilon, Veta, 1, nobs, 0, kws, data_pattern; kalman_tol = kalman_tol,
                         univariate = kalman_algo in (2, 4))
    catch e
        univariate_smoother_needed(context, e)
        univariate = run_univariate_smoother(Y, Z, H, T, R, Q, a_initial === nothing ? zeros(ns) : a_initial,
                                             zeros(ns, ns), P0, kalman_tol, context.work.likelihood.diffuse_kalman_tol;
                                             state_uncertainty = state_uncertainty)
        a, att, alphah, epsilonh, Valpha = univariate.a1, univariate.att, univariate.alphahat, univariate.epsilonhat, univariate.V
    end
    # KalmanFilterTools dates shocks as Durbin and Koopman (eta_t moves the state from t to t + 1,
    # eta_t = Q R' r_t); Dynare dates them by the period they hit (y_t = T y_{t-1} + R e_t), so
    # e_t = eta_{t-1} and e_1 = Q R' r_0, r_0 being left in the workspace's r_1 at the end
    shocks = zeros(nobs, np)
    if univariate === nothing
        shocks[1, :] .= shock_covariance(Q, 1) * transpose(R) * kws.r_1
        for t in 2:nobs
            shocks[t, :] .= view(etah, :, t - 1)
        end
        missing_measurement_errors!(epsilonh, Y, H, kalman_algo in (2, 4))
    else
        shocks .= transpose(univariate.etahat)
    end
    # the constant of each variable (store_smoother_results.m): the steady state (its log with
    # loglinear), the mean of the data for the observed variables with prefilter = 1
    cst = smoother_constants(ss.constant, ss.obs_ids, observed_constant)
    # k-step ahead forecasts: entry (k, :, t + k) = T^(k-1) a[:, t + 1] (DsgeSmoother's aK)
    steps = collect(Int, filter_step_ahead)
    K = isempty(steps) ? 1 : maximum(steps)
    aK = zeros(K, ns, nobs + K)
    for t in 1:nobs
        aK[1, :, t + 1] .= view(a, :, t + 1)
        for k in 2:K
            aK[k, :, t + k] .= T * view(aK, k - 1, :, t + k - 1)
        end
    end
    kstep = kstep_levels(aK, steps, ss.constant, cst, nobs)
    filtered = transpose(aK[1, :, 2:(nobs + 1)]) .+ transpose(cst)
    # smoothed state in period 0 (missing_DiffuseKalmanSmootherH1_Z.m): a_0 + P_0 T' r_0, with
    # a_0 = 0 (or, as MATLAB, the prediction a_initial for period 1) and P_0 the initial variance above
    if univariate === nothing
        alphahat0 = P0 * (transpose(T) * kws.r_1)
        a_initial === nothing || (alphahat0 .+= a_initial)
    else
        alphahat0 = univariate.alphahat0
    end
    return SmootherResults(
        String.(get_endogenous(symboltable)),
        String.(get_exogenous(symboltable)),
        String.(varobs),
        transpose(alphah) .+ transpose(cst),
        transpose(att) .+ transpose(cst),
        filtered,
        steps,
        kstep,
        shocks,
        Matrix(transpose(epsilonh)),
        state_uncertainty ? Valpha : nothing,
        # oo_.Smoother.Init_State_Vector: MATLAB adds the steady state in levels, also with
        # loglinear (store_smoother_results.m)
        alphahat0 .+ ss.ys,
    )
end

"""
    filter_moments(Y, Z, H, T, R, Q, P0, a, nk; covariance, decomposition, kalman_tol = nothing)

The variances of the filter and the decomposition of the filtered variables by shock that the
options `filter_covariance` and `filter_decomposition` ask for. Ported from
matlab/kalman/missing_DiffuseKalmanSmootherH1_Z.m (Dynare 7.2, non-diffuse filter), with the
arithmetic of `smoother_filter_moments` (src/calib_smoother.jl) for `calib_smoother`: `Y`
(observed variable × period, deviations, `missing` where not observed), the state space, and `a`
the predicted states E(y_t | data up to t - 1), deviations, state × (nobs + 1). Returns `P`
(variable × variable × (nobs + 1), Var(y_t | data up to t - 1)), `PK` (step × variable ×
variable × (nobs + nk); `PK[k, :, :, t + k]` the variance of the k-step ahead forecast made in t;
`nothing` without `covariance`) and `decomp` (step × variable × shock × (nobs + nk); `nothing`
without `decomposition`). `kalman_tol`: the univariate smoother is asked for (`kalman_algo` 2 or 4); its
moments ([`run_univariate_smoother`](@ref)) are returned if a forecast error variance is not positive definite.
"""
function filter_moments(Y, Z, H, T, R, Q, P0, a, nk::Int; covariance::Bool, decomposition::Bool,
                        kalman_tol::Union{Nothing, Float64} = nothing)
    ny, nobs = size(Y)
    ns = size(T, 1)
    np = size(Q, 1)
    # with a covariance matrix per period, that of period t + 1 in every step of the forecasts made in t, and that of
    # the period after the sample in the decomposition, as MATLAB
    QQ = R * shock_covariance(Q, 1) * transpose(R)
    QRt = shock_covariance(Q, 1) * transpose(R)
    periods = Q isa AbstractArray{Float64, 3}
    data_index = [findall(!ismissing, view(Y, :, t)) for t in 1:nobs]
    P = zeros(ns, ns, nobs + 1)
    P[:, :, 1] .= P0
    PK = covariance ? zeros(nk, ns, ns, nobs + nk) : nothing
    iF = Vector{Matrix{Float64}}(undef, nobs)
    for t in 1:nobs
        Pt = P[:, :, t]
        Pt = tril(Pt) + transpose(tril(Pt, -1))      # make sure P is symmetric
        P[:, :, t] .= Pt
        di = data_index[t]
        periods && (QQ = R * shock_covariance(Q, t + 1) * transpose(R))
        if isempty(di)
            iF[t] = zeros(0, 0)
            P[:, :, t + 1] .= T * Pt * transpose(T) .+ QQ
        else
            ZZ = Z[di, :]
            F = ZZ * Pt * transpose(ZZ) + H[di, di]
            if kalman_tol !== nothing && !isposdef(Symmetric(F))
                m = run_univariate_smoother(Y, Z, H, T, R, Q, a[:, 1], zeros(ns, ns), P0, kalman_tol, 1.0; nk = nk,
                                            filter_covariance = covariance, decomposition = decomposition)
                return (P = m.P1, PK = m.PK, decomp = m.decomp)
            end
            sig = sqrt.(diag(F))
            S = sig * transpose(sig)
            iF[t] = inv(F ./ S) ./ S
            PZI = Pt * transpose(ZZ) * iF[t]
            K = T * PZI
            L = T - K * ZZ
            P[:, :, t + 1] .= T * Pt * transpose(L) .+ QQ
        end
        if covariance
            Pf = P[:, :, t + 1]
            for j in 1:nk
                j > 1 && (Pf = T * Pf * transpose(T) + QQ)
                PK[j, :, :, t + j] .= Pf
            end
        end
    end
    decomp = nothing
    if decomposition
        decomp = zeros(nk, ns, np, nobs + nk)
        ZRQinv = inv(Z * QQ * transpose(Z))
        for t in 1:nobs
            di = data_index[t]
            isempty(di) && continue
            ZZ = Z[di, :]
            v = Float64.(Y[di, t]) - ZZ * a[:, t]
            periods && (QRt = shock_covariance(Q, t) * transpose(R))
            eta_tm1t = QRt * transpose(ZZ) * iF[t] * v
            AAA = P[:, :, t] * transpose(ZZ) * ZRQinv[di, di] * ((ZZ * R) .* transpose(eta_tm1t))
            decomp[1, :, :, t + 1] .= AAA
            for h in 2:nk
                AAA = T * AAA
                decomp[h, :, :, t + h] .= AAA
            end
        end
    end
    return (P = P, PK = PK, decomp = decomp)
end

"""
    estimation_filter_moments(context, observations, varobs, s; loglinear, observed_constant,
                              filter_step_ahead, covariance, decomposition)

[`filter_moments`](@ref) for the smoother `s` (a [`SmootherResults`](@ref) of
[`dsge_smoother`](@ref) with the same options) of the estimation command: `(P, PK, decomp)`, `PK`
and `decomp` restricted to the steps of `filter_step_ahead` (as MATLAB stores
oo_.FilteredVariablesKStepAheadVariances and oo_.FilteredVariablesShockDecomposition), `nothing`
when not asked for or without steps.
"""
function estimation_filter_moments(context::Context, observations, varobs, s::SmootherResults; loglinear::Bool,
                                   observed_constant, filter_step_ahead, covariance::Bool, decomposition::Bool)
    ss = smoother_state_space(context, observations, varobs; loglinear = loglinear)
    cst = smoother_constants(ss.constant, ss.obs_ids, observed_constant)
    nobs = size(ss.Y, 2)
    steps = collect(Int, filter_step_ahead)
    nk = isempty(steps) ? 1 : maximum(steps)
    # the predicted states, deviations (a_1 = 0: no filter_initial_state block in estimation)
    a = zeros(size(ss.T, 1), nobs + 1)
    for t in 1:nobs
        a[:, t + 1] .= view(s.filtered_variables, t, :) .- cst
    end
    m = filter_moments(ss.Y, ss.Z, ss.H, ss.T, ss.R, ss.Q, ss.P0, a, nk;
                       covariance = covariance, decomposition = decomposition && !isempty(steps),
                       kalman_tol = context.work.likelihood.kalman_algo in (2, 4) ? context.work.likelihood.kalman_tol : nothing)
    return (P = covariance ? m.P : nothing,
            PK = (covariance && !isempty(steps)) ? m.PK[steps, :, :, :] : nothing,
            decomp = (decomposition && !isempty(steps)) ? m.decomp[steps, :, :, :] : nothing)
end

"""
    redux_kalman_smoother(Y, data_index, Z, H, T, R, Q, a0, P0, nk; state_uncertainty = false, kalman_tol = 1e-10,
                          univariate = false)

Ported from matlab/kalman/missing_DiffuseKalmanSmootherH1_Z.m (Dynare 7.2, non-diffuse, with
`smoother_redux`): the multivariate Kalman filter and smoother of the state space
`y_t = Z α_t + ε_t`, `α_t = T α_{t-1} + R e_t`, with what `smoother_redux` needs besides the
smoothed states and shocks: `aalphahat` (E(α_{t-1} | y_1..y_t)), `eetahat` (E(e_t | y_1..y_t)),
`aalphahat0`, and the variance of the smoothed `[α_t; e_t]` (`V`, (mm + rr) × (mm + rr) × T).
`a0`, `P0`: mean and variance of the state in period 1 (MATLAB's `a_initial`, `Pstar`); `Y` in
deviations from the steady state, `data_index[t]` the observed rows of period t. Shocks are
dated as Dynare (`etahat[:, t]` moves the state from t - 1 to t). Throws KalmanFilterTools'
`SingularForecastVariance` where MATLAB's smoother stops (code 422), and with `univariate` (MATLAB runs the
univariate smoother) `UnivariateSmootherRequired` where a forecast error variance is not positive definite.
`Q` may be an array with the covariance matrix of each period ([`heteroskedastic_covariances`](@ref)): then, unlike
MATLAB, `eetahat` and `V` use the matrix of their period (MATLAB takes that of period 1 there, so that with the option
its updated variables differ from those of the smoother without `smoother_redux`).
"""
function redux_kalman_smoother(Y, data_index, Z, H, T, R, Q, a0, P0, nk; state_uncertainty = false,
                               kalman_tol = 1e-10, univariate = false)
    # The products run in place in work arrays (plain matrices and vectors, so that `mul!` takes
    # the path `*` takes), with the operations of the allocating version in the same order: a
    # product of three matrices as `*` computes it here, (A*B)*C, and A*(B*x) for a vector.
    pp, smpl = size(Y)
    mm = size(T, 1)
    rr = size(Q, 1)
    nk = max(nk, 1)
    a = zeros(mm, smpl + 1)
    a[:, 1] = a0
    atilde = zeros(mm, smpl)
    aK = zeros(nk, mm, smpl + nk)
    v = zeros(pp, smpl)
    iF = [zeros(0, 0) for _ in 1:smpl]
    L = zeros(mm, mm, smpl)
    P = zeros(mm, mm, smpl + 1)
    P[:, :, 1] = P0
    periods = Q isa AbstractArray{Float64, 3}
    QQ = R * shock_covariance(Q, 1) * transpose(R)
    QRt = shock_covariance(Q, 1) * transpose(R)
    alphahat = zeros(mm, smpl)
    etahat = zeros(rr, smpl)
    aalphahat = zeros(mm, smpl)
    eetahat = zeros(rr, smpl)
    aalphahat0 = zeros(mm)
    # work arrays
    Pt = zeros(mm, mm)        # P[:, :, t] (or P[:, :, st])
    Lt = zeros(mm, mm)        # L[:, :, t]
    W = zeros(mm, mm)
    W2 = zeros(mm, mm)
    at = zeros(mm)
    ri = zeros(mm)
    rtmp = zeros(mm)
    rtmp2 = zeros(mm)
    xk = zeros(mm)
    zz = Dict{Vector{Int}, Matrix{Float64}}()     # Z[di, :] for each pattern of observations
    rows(di) = get!(() -> Z[di, :], zz, di)
    for t in 1:smpl
        # make sure P is symmetric: tril(P) + transpose(tril(P, -1)), element by element
        for j in 1:mm, i in 1:mm
            P[i, j, t] = i >= j ? P[i, j, t] + 0.0 : 0.0 + P[j, i, t]
        end
        copyto!(Pt, view(P, :, :, t))
        copyto!(at, view(a, :, t))
        if periods
            QQ = R * shock_covariance(Q, t + 1) * transpose(R)
            QRt = shock_covariance(Q, t) * transpose(R)
        end
        di = data_index[t]
        if isempty(di)
            atilde[:, t] = at
            L[:, :, t] = T
            mul!(W, T, Pt)
            mul!(W2, W, T')
            view(P, :, :, t+1) .= W2 .+ QQ
        else
            ZZ = rows(di)
            v[di, t] = Y[di, t] - ZZ * at
            F = ZZ * Pt * ZZ' + H[di, di]
            univariate && !isposdef(Symmetric(F)) && throw(UnivariateSmootherRequired(t))
            any(diag(F) .< kalman_tol) && throw(SingularForecastVariance(t))
            sig = sqrt.(diag(F))
            S = sig * sig'
            1 / cond(F ./ S, 1) < kalman_tol && throw(SingularForecastVariance(t))   # MATLAB: rcond
            iF[t] = inv(F ./ S) ./ S
            PZI = Pt * ZZ' * iF[t]
            atilde[:, t] = at + PZI * v[di, t]
            K = T * PZI
            mul!(W, K, ZZ)
            Lt .= T .- W
            L[:, :, t] = Lt
            mul!(W, T, Pt)
            mul!(W2, W, Lt')
            view(P, :, :, t+1) .= W2 .+ QQ
        end
        # the smoother recursions from t back to t - 1 (aalphahat, eetahat)
        fill!(ri, 0.0)
        for st in t:-1:max(1, t - 1)
            dst = data_index[st]
            if isempty(dst)
                # MATLAB uses L(:,:,t) here, also for st = t - 1
                copyto!(Lt, view(L, :, :, t))
                mul!(rtmp, Lt', ri)
                copyto!(ri, rtmp)
            else
                ZZ = rows(dst)
                u = ZZ' * (iF[st] * v[dst, st])
                copyto!(Lt, view(L, :, :, st))
                mul!(rtmp, Lt', ri)
                ri .= u .+ rtmp
            end
            if st == t - 1
                copyto!(Pt, view(P, :, :, st))
                mul!(rtmp, Pt, ri)
                view(aalphahat, :, st) .= view(a, :, st) .+ rtmp
            else
                mul!(view(eetahat, :, st), QRt, ri)
            end
        end
        if t == 1
            mul!(rtmp, T', ri)
            copyto!(ri, rtmp)
            copyto!(Pt, view(P, :, :, 1))
            aalphahat0 = Pt * ri
        end
        copyto!(rtmp, view(atilde, :, t))
        mul!(rtmp2, T, rtmp)
        a[:, t+1] = rtmp2
        aK[1, :, t+1] = rtmp2
        for jnk in 2:nk
            copyto!(xk, view(aK, jnk - 1, :, t + jnk - 1))
            mul!(rtmp, T, xk)
            aK[jnk, :, t+jnk] = rtmp
        end
    end
    # backward pass
    r = zeros(mm, smpl + 1)
    N = zeros(mm, mm, smpl + 1)
    V = state_uncertainty ? zeros(mm + rr, mm + rr, smpl) : zeros(0, 0, 0)
    Q1 = shock_covariance(Q, 1)
    RQ = R * Q1
    if state_uncertainty
        ptmp = [zeros(mm, mm) RQ; RQ' Q1]
        ntmp = zeros(mm + rr, mm + rr)
        Nt = zeros(mm, mm)
        Wv = zeros(mm + rr, mm + rr)
        Wv2 = zeros(mm + rr, mm + rr)
    end
    rnext = zeros(mm)
    for t in smpl:-1:1
        di = data_index[t]
        copyto!(Lt, view(L, :, :, t))
        copyto!(rnext, view(r, :, t + 1))
        if isempty(di)
            mul!(view(r, :, t), Lt', rnext)
            if state_uncertainty
                copyto!(Nt, view(N, :, :, t + 1))
                mul!(W, Lt', Nt)
                mul!(view(N, :, :, t), W, Lt)
            end
        else
            ZZ = rows(di)
            u = ZZ' * (iF[t] * v[di, t])
            mul!(rtmp, Lt', rnext)
            view(r, :, t) .= u .+ rtmp
            if state_uncertainty
                ZiFZ = ZZ' * iF[t] * ZZ
                copyto!(Nt, view(N, :, :, t + 1))
                mul!(W, Lt', Nt)
                mul!(W2, W, Lt)
                view(N, :, :, t) .= ZiFZ .+ W2
            end
        end
        copyto!(Pt, view(P, :, :, t))
        copyto!(rtmp2, view(r, :, t))
        mul!(rtmp, Pt, rtmp2)
        view(alphahat, :, t) .= view(a, :, t) .+ rtmp
        if periods
            Qt = shock_covariance(Q, t)
            QRt = Qt * transpose(R)
            if state_uncertainty
                ptmp[1:mm, (mm + 1):end] = R * Qt
                ptmp[(mm + 1):end, 1:mm] = transpose(R * Qt)
                ptmp[(mm + 1):end, (mm + 1):end] = Qt
            end
        end
        mul!(view(etahat, :, t), QRt, rtmp2)
        if state_uncertainty
            ptmp[1:mm, 1:mm] = Pt
            ntmp[1:mm, 1:mm] = view(N, :, :, t)
            mul!(Wv, ptmp, ntmp)
            mul!(Wv2, Wv, ptmp)
            view(V, :, :, t) .= ptmp .- Wv2
        end
    end
    # period 0
    r0 = T' * r[:, 1]
    alphahat0 = a0 + P0 * r0
    V0 = zeros(0, 0)
    if state_uncertainty
        N0 = T' * N[:, :, 1] * T
        ptmp = [P0 RQ; RQ' Q1]
        ntmp = [N0 zeros(mm, rr); zeros(rr, mm + rr)]
        V0 = ptmp - ptmp * ntmp * ptmp
    end
    epsilonhat = Y - Z * alphahat
    return (alphahat = alphahat, etahat = etahat, epsilonhat = epsilonhat, ahat = atilde, aK = aK, V = V,
            alphahat0 = alphahat0, V0 = V0, aalphahat = aalphahat, eetahat = eetahat, aalphahat0 = aalphahat0)
end

"""
    dsge_smoother_redux(context, observations, varobs; filter_step_ahead = Int[], state_uncertainty = false)

The smoother with the estimation option `smoother_redux` for linear models. Ported from
matlab/kalman/DsgeSmoother.m (Dynare 7.2, the `smoother_redux` branches without OccBin): the
Kalman smoother runs on the restricted state vector of the likelihood (the observed variables and
the variables with a lag, MATLAB's `dr.restrict_var_list`), see [`redux_kalman_smoother`](@ref);
the other variables are reconstructed from it. With `C = T*(R) pinv(T)` and `D = R* - C R` (`T*`,
`R*` the rows of the other variables in the full transition and shock matrices), a variable that
`C` reproduces (`|C T - T*| <= 1e-12`) is `C α_t + D e_t`, one that depends on lagged states is
`T* α_{t-1} + R* e_t`; updated variables, k-step forecasts and the state uncertainty (only of the
former, as MATLAB) the same way. As in MATLAB, the initial state (`initial_state`) of the
reconstructed variables is their steady state (MATLAB leaves 0 deviations there). Returns a
[`SmootherResults`](@ref). `loglinear`, `observed_constant`, `kalman_algo` and a forecast error variance that is
not positive definite: as for [`dsge_smoother`](@ref).
"""
function dsge_smoother_redux(context::Context, observations, varobs; filter_step_ahead = Int[],
                             state_uncertainty::Bool = false, loglinear::Bool = false,
                             observed_constant = nothing, kalman_algo::Int = context.work.likelihood.kalman_algo)
    model = context.models[1]
    symboltable = context.symboltable
    ss = smoother_state_space(context, observations, varobs; loglinear = loglinear)
    n = model.endogenous_nbr
    np = model.exogenous_nbr
    Y = ss.Y
    ny, nobs = size(Y)
    obs_ids = ss.obs_ids
    # the full transition (MATLAB's kalman_transition_matrix) and the restricted state
    A = ss.T
    B = ss.R
    rv = sort(union(obs_ids, model.i_bkwrd_b))
    mm = length(rv)
    T = A[rv, rv]
    R = B[rv, :]
    Q = ss.Q
    H = ss.H
    Z = zeros(ny, mm)
    for i in 1:ny
        Z[i, findfirst(==(obs_ids[i]), rv)] = 1.0
    end
    P0 = ss.P0[rv, rv]
    data_index = [findall(!ismissing, view(Y, :, t)) for t in 1:nobs]
    Yf = Float64.(coalesce.(Y, NaN))
    steps = collect(Int, filter_step_ahead)
    nk = isempty(steps) ? 1 : maximum(steps)
    kalman_tol = context.work.likelihood.kalman_tol
    s = try
        s1 = redux_kalman_smoother(Yf, data_index, Z, H, T, R, Q, zeros(mm), P0, nk; state_uncertainty = state_uncertainty,
                                   kalman_tol = kalman_tol, univariate = kalman_algo in (2, 4))
        missing_measurement_errors!(s1.epsilonhat, Yf, H, kalman_algo in (2, 4))
        s1
    catch e
        univariate_smoother_needed(context, e)
        u = run_univariate_smoother(Y, Z, H, T, R, Q, zeros(mm), zeros(mm, mm), P0, kalman_tol,
                                    context.work.likelihood.diffuse_kalman_tol; nk = nk,
                                    state_uncertainty = state_uncertainty, redux = true)
        merge(u, (ahat = u.att,))
    end
    # reconstruction of the other variables (DsgeSmoother.m, lines ~686 to 819)
    others = setdiff(1:n, rv)
    Tstar = A[others, rv]
    Rstar = B[others, :]
    C = Tstar * pinv(T)
    D = Rstar - C * R
    ilagged = [any(abs.(C[i, :]' * T .- Tstar[i, :]') .> 1e-12) for i in eachindex(others)]
    st = others[.!ilagged]       # reproduced from the current state
    st0 = others[ilagged]        # from the lagged state
    Cs, Ds = C[.!ilagged, :], D[.!ilagged, :]
    Tl, Rl = Tstar[ilagged, :], Rstar[ilagged, :]
    alpha = zeros(n, nobs + 1)
    alpha[rv, 1] = s.alphahat0
    alpha[rv, 2:end] = s.alphahat
    for k in 1:nobs
        alpha[st, k+1] = Cs * s.alphahat[:, k] + Ds * s.etahat[:, k]
    end
    if !isempty(st0)
        for k in 2:nobs
            alpha[st0, k+1] = Tl * s.alphahat[:, k-1] + Rl * s.etahat[:, k]
        end
        alpha[st0, 2] = Tl * s.alphahat0 + Rl * s.etahat[:, 1]
    end
    upd = zeros(n, nobs)
    upd[rv, :] = s.ahat
    for k in 1:nobs
        upd[st, k] = Cs * s.ahat[:, k] + Ds * s.eetahat[:, k]
    end
    if !isempty(st0)
        upd[st0, 1] = Tl * s.aalphahat0 + Rl * s.eetahat[:, 1]
        for k in 2:nobs
            upd[st0, k] = Tl * s.aalphahat[:, k-1] + Rl * s.eetahat[:, k]
        end
    end
    aK = zeros(nk, n, nobs + nk)
    aK[:, rv, :] = s.aK
    for k in 1:nobs, j in 1:nk
        aK[j, st, k+j] = Cs * s.aK[j, :, k+j]
    end
    if !isempty(st0)
        for k in 1:nobs
            aK[1, st0, k+1] = Tl * s.ahat[:, k]
            for j in 2:nk
                aK[j, st0, k+j] = Tl * s.aK[j-1, :, k+j-1]
            end
        end
    end
    Vfull = nothing
    if state_uncertainty
        # only the variables reproduced from the current state get an uncertainty (as MATLAB)
        Vfull = zeros(n, n, nobs)
        CD = [Cs Ds]
        for k in 1:nobs
            Vk = s.V[:, :, k]
            Vfull[rv, rv, k] = Vk[1:mm, 1:mm]
            Vfull[st, st, k] = CD * Vk * CD'
            tmp = CD * Vk
            Vfull[st, rv, k] = tmp[:, 1:mm]
            Vfull[rv, st, k] = transpose(tmp[:, 1:mm])
        end
    end
    ys = ss.ys
    cst = smoother_constants(ss.constant, obs_ids, observed_constant)
    kstep = kstep_levels(aK, steps, ss.constant, cst, nobs)
    return SmootherResults(
        String.(get_endogenous(symboltable)),
        String.(get_exogenous(symboltable)),
        String.(varobs),
        transpose(alpha[:, 2:end]) .+ transpose(cst),
        transpose(upd) .+ transpose(cst),
        transpose(aK[1, :, 2:(nobs + 1)]) .+ transpose(cst),
        steps,
        kstep,
        Matrix(transpose(s.etahat)),
        Matrix(transpose(s.epsilonhat)),
        Vfull,
        # as dsge_smoother: the steady state in levels (store_smoother_results.m)
        alpha[:, 1] .+ ys,
    )
end

"""
    smoother2histval!(context, field)

Handles `smoother2histval` (preprocessor statement `smoother_2_histval`). Ported from
matlab/smoother2histval.m (Dynare 7.2): the smoothed variables and shocks of the last smoother
(`context.results.model_results[1].estimation.smoother`, levels; their exponential after a
`loglinear` estimation, as MATLAB with `oo_.Smoother.loglinear`) in period `period` (default: the
last observation) become the initial conditions (`histval`) of the simulations that follow
(`stoch_simul(periods = ...)`, ...). As in MATLAB, every endogenous variable starts at its steady
state and every shock at zero, then the variables of `invars` (default: all the smoothed
variables and shocks) are copied to `outvars` (default: `invars`); the code takes every variable,
not only the state variables and lagged shocks that the manual names.

With `outfile = FILENAME` nothing is set: the values go to the file `FILENAME.mat` (relative to
the current folder), which `histval_file` reads, in the layout of MATLAB's
`dseries(data, '1Y', invars)` saved by `dseries.save` (variables `INIT__ = '1Y'`, `FREQ__ = 1`,
`NAMES__`, `TEX__`, `OPS__`, `TAGS__`, `DATA__`): `orig_maximum_lag` rows (the periods up to
`period`), one column per variable of `invars`. As in MATLAB the columns are named after `invars`
(not `outvars`), and a directory in FILENAME is joined to the file name without a separator
(MATLAB's `[dir fname]`).
"""
function smoother2histval!(context::Context, field::Dict{String, Any})
    opts = get(field, "options", Dict{String, Any}())
    for k in keys(opts)
        k in ("period", "invars", "outvars", "outfile") || error("smoother2histval: option $k is not supported yet")
    end
    s = context.results.model_results[1].estimation.smoother
    ps = context.results.model_results[1].estimation.posterior_smoother
    model = context.models[1]
    symboltable = context.symboltable
    endo = String.(get_endogenous(symboltable))
    if s === nothing && ps !== nothing
        # after an MCMC: the posterior mean (MATLAB's post_metropolis case), of the variables that
        # MATLAB's posterior smoother keeps (prior_posterior_statistics.m:118-120: the var_list of
        # the estimation command, else the original endogenous variables, without the auxiliary
        # variables); smoother2histval.m then warns, and the other variables stay at their steady
        # state (PYDYNARE_TRIAGE.md #266)
        vars = get(context.workspaces, :posterior_smoother_variables, endo[1:model.original_endogenous_nbr])
        keep = [k for (k, v) in enumerate(ps.endogenous_names) if v in vars]
        s = (endogenous_names = ps.endogenous_names[keep], exogenous_names = ps.exogenous_names,
             smoothed_variables = ps.smoothed_variables.mean[:, keep], smoothed_shocks = ps.smoothed_shocks.mean)
        length(keep) == model.endogenous_nbr ||
            @warn "You are using smoother2histval although smoothed values have not been computed for all endogenous " *
                  "and auxiliary variables. The value of these variables will be set to their steady state."
    end
    s === nothing &&
        error("Could not find smoothed variables, did you compute them? (either by the \"smoother\" option of the \"estimation\" command, or the \"calib_smoother\" command")
    exo = String.(get_exogenous(symboltable))
    n = size(s.smoothed_variables, 1)
    n < model.maximum_endo_lag && error("Not enough observations to create initial conditions")
    symbols(v) = v isa AbstractDict ? String.(v["symbol_list"]) : String.(v)
    invars = haskey(opts, "invars") ? symbols(opts["invars"]) : vcat(s.endogenous_names, s.exogenous_names)
    period = get(opts, "period", n)
    period > n && error("The period that you indicated is beyond the data sample")
    period < model.maximum_endo_lag && error("The period that you indicated is too small to construct initial conditions")
    outvars = haskey(opts, "outvars") ? symbols(opts["outvars"]) : invars
    length(invars) == length(outvars) || error("The number of input and output variables is not the same")
    ys = context.results.model_results[1].trends.endogenous_steady_state
    xs = context.results.model_results[1].trends.exogenous_steady_state
    outfile = haskey(opts, "outfile") ? String(opts["outfile"]) : nothing
    # the values of an input variable in the `lags` periods up to `period`
    function smoothed_values(vin, lags)
        rows = (period - lags + 1):period
        k = findfirst(==(vin), s.endogenous_names)
        if k !== nothing
            # smoother2histval.m: the smoothed variables of a loglinear estimation are logarithms
            # (oo_.Smoother.loglinear)
            return context.work.likelihood.loglinear ? exp.(s.smoothed_variables[rows, k]) : s.smoothed_variables[rows, k]
        end
        kx = findfirst(==(vin), s.exogenous_names)
        kx === nothing && error("smoother2histval: unknown input variable")
        return s.smoothed_shocks[rows, kx]
    end
    if outfile !== nothing
        dir, file = splitdir(outfile)
        base, ext = splitext(file)
        (ext == ".mat" || isempty(ext)) || error("smoother2hisvtval: if outfile has an extension, it must be .mat")
        lags = model.orig_maximum_lag
        period < lags && error("The period that you indicated is too small to construct initial conditions")
        data = zeros(lags, length(invars))
        for (i, (vin, vout)) in enumerate(zip(invars, outvars))
            j = findfirst(==(vout), endo)
            j === nothing || (data[:, i] .= ys[j])
            data[:, i] .= smoothed_values(vin, lags)
        end
        write_dseries_mat(dir * base * ".mat", invars, data, "1Y", 1)
        return nothing
    end
    lags = model.maximum_lag
    # rows: lags (the last row is the period before the simulation), columns: endogenous then
    # exogenous variables, as the histval block stores them
    histval = Matrix{Union{Float64, Missing}}(undef, lags, length(endo) + length(exo))
    for l in 1:lags
        histval[l, 1:length(endo)] = ys
        histval[l, length(endo)+1:end] = isempty(xs) ? zeros(length(exo)) : xs
    end
    for (vin, vout) in zip(invars, outvars)
        values = smoothed_values(vin, lags)
        j = findfirst(==(vout), endo)
        jx = findfirst(==(vout), exo)
        j === nothing && jx === nothing && error("smoother2histval: output variable $vout does not exist.")
        j !== nothing && (histval[:, j] = values)
        jx !== nothing && (histval[:, length(endo) + jx] = values)
    end
    context.work.histval = histval
    context.modfileinfo.has_histval = true
    return nothing
end

"""
    write_dseries_mat(path, names, data, init, freq)

Writes `data` (observations × variables) to the MATLAB file `path` as MATLAB's `dseries.save`
(dseries/src/@dseries/save.m, format `mat`) does: `INIT__` (the first period, e.g. `"1Y"`),
`FREQ__`, `NAMES__`, `TEX__` (the names with `_` escaped, dseries' default), `OPS__` (empty),
`TAGS__` (an empty structure) and `DATA__`. As MATLAB, an existing file is first copied to
`<basename>.old.mat`.
"""
function write_dseries_mat(path::AbstractString, names::AbstractVector, data::AbstractMatrix, init::AbstractString, freq::Real)
    isfile(path) && cp(path, splitext(path)[1] * ".old.mat"; force = true)
    nv = length(names)
    cell(v) = reshape(Any[x for x in v], nv, 1)
    MAT.matwrite(path, Dict{String, Any}(
        "INIT__" => String(init),
        "FREQ__" => Float64(freq),
        "NAMES__" => cell(String.(names)),
        "TEX__" => cell([replace(String(n), "_" => "\\_") for n in names]),
        "OPS__" => cell([zeros(0, 0) for _ in 1:nv]),
        "TAGS__" => Dict{String, Any}(),
        "DATA__" => Matrix{Float64}(data),
    ))
    return path
end

"""
    diffuse_estimation_smoother(context, observations; filter_step_ahead = Int[], first_obs = 1)
        -> (s, trend_coeffs)

The smoother of the estimation command with the diffuse filter (`lik_init = 3`: `diffuse_filter`,
`kalman_algo` 3 or 4), at the current first-order solution of `context` (MATLAB:
matlab/kalman/DsgeSmoother.m with `lik_init = 3`, then store_smoother_results.m, Dynare 7.2). The
smoother is [`diffuse_smoother_results`](@ref) (KalmanFilterTools' diffuse smoother with the
initial variances of compute_Pinf_Pstar.m, MATLAB's missing_DiffuseKalmanSmootherH1_Z.m; it takes
univariate steps where `Finf` is singular, as MATLAB then switches to
missing_DiffuseKalmanSmootherH3_Z.m). Observation trends `g (first_obs + t - 1)` are removed from
the data and added back, as compute_trend_coefficients.m and store_smoother_results.m.

Returns a [`SmootherResults`](@ref) with smoothed, updated and filtered (one step ahead)
variables, smoothed shocks and measurement errors, and the k-step ahead forecasts of
`filter_step_ahead` (MATLAB's `aK`: `T^(k-1)` times the one-step ahead prediction; the steady
state plus, in periods k + 1 to nobs + k, the trend of the forecast period), and the trend
coefficients (declaration order). Not available on this path: the variances (`filter_covariance`,
`smoothed_state_uncertainty`) and `filter_decomposition`.
"""
function diffuse_estimation_smoother(context::Context, observations; filter_step_ahead = Int[], first_obs::Int = 1)
    s0, predicted, trend_coeffs = diffuse_smoother_results(context, observations; first_obs = first_obs)
    model = context.models[1]
    results = context.results.model_results[1]
    ns = model.endogenous_nbr
    nobs = size(observations, 2)
    ys = Vector{Float64}(results.trends.endogenous_steady_state)
    steps = collect(Int, filter_step_ahead)
    kstep = zeros(0, ns, 0)
    if !isempty(steps)
        K = maximum(steps)
        T = zeros(ns, ns)
        T[:, model.i_bkwrd_b] .= results.linearrationalexpectations.g1_1
        trend(j, p) = trend_coeffs[j] * (first_obs + p - 1)
        aK = zeros(K, ns, nobs + K)
        for t in 1:nobs
            # a_{t+1|t}, deviations: the prediction less the steady state and the trend of t + 1
            for j in 1:ns
                aK[1, j, t + 1] = predicted[t + 1, j] - ys[j] - trend(j, t + 1)
            end
            for k in 2:K
                aK[k, :, t + k] .= T * view(aK, k - 1, :, t + k - 1)
            end
        end
        kstep = zeros(length(steps), ns, nobs + K)
        for (i, k) in enumerate(steps), j in 1:ns, p in 1:(nobs + K)
            kstep[i, j, p] = aK[k, j, p] + ys[j] + ((k + 1 <= p <= nobs + k) ? trend(j, p) : 0.0)
        end
    end
    s = SmootherResults(s0.endogenous_names, s0.exogenous_names, s0.observed_names, s0.smoothed_variables,
                        s0.updated_variables, s0.filtered_variables, steps, kstep, s0.smoothed_shocks,
                        s0.smoothed_measurement_errors, nothing, s0.initial_state)
    return s, trend_coeffs
end
