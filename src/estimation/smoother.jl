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
- `smoothed_measurement_errors`: `oo_.SmoothedMeasurementErrors` (columns: observed variables).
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
    dsge_smoother(context, observations, varobs; filter_step_ahead = Int[],
                  state_uncertainty = false)

The Kalman smoother of a linear model at the current parameters of `context` (the model must
have been solved at them). The state vector is all endogenous variables, its initial variance
the unconditional one (`lik_init = 1`, MATLAB's default; models with unit roots raise an
error). Returns a [`SmootherResults`](@ref).
Ported from matlab/kalman/DsgeSmoother.m and matlab/kalman/store_smoother_results.m (Dynare 7.2).
"""
function dsge_smoother(context::Context, observations, varobs; filter_step_ahead = Int[],
                       state_uncertainty::Bool = false)
    # Var(y_t | all data) needs the KalmanFilterTools fork of [sources] (0.1.7-DEV): 0.1.6
    # computes it with N_t instead of N_{t-1} (Durbin and Koopman 4.44)
    model = context.models[1]
    symboltable = context.symboltable
    results = context.results.model_results[1]
    LRE_results = results.linearrationalexpectations
    context.work.likelihood.lik_init in (1, 2) ||
        error("estimation: the smoother with lik_init = $(context.work.likelihood.lik_init) is not supported yet")
    context.work.likelihood.lik_init == 2 || count(LRE_results.stationary_variables) == model.endogenous_nbr ||
        error("estimation: the smoother of models with unit roots (diffuse filter) is not supported yet")
    ns = model.endogenous_nbr
    np = model.exogenous_nbr
    Y = Matrix{Union{Missing, Float64}}(observations)
    detrend_data!(Y, context, varobs, dim = 1)
    ny, nobs = size(Y)
    obs_ids = [symboltable[String(v)].orderintype for v in varobs]
    Z = zeros(ny, ns)
    for i in 1:ny
        Z[i, obs_ids[i]] = 1.0
    end
    H = Matrix{Float64}(context.work.Sigma_m)
    T = zeros(ns, ns)
    T[:, model.i_bkwrd_b] .= LRE_results.g1_1
    R = Matrix{Float64}(LRE_results.g1_2)
    Q = Matrix{Float64}(model.Sigma_e)
    c = zeros(ny)
    d = zeros(ns)
    a = zeros(ns, nobs + 1)          # a[:, t]: E(y_t | data up to t - 1)
    att = zeros(ns, nobs)            # E(y_t | data up to t)
    P = zeros(ns, ns, nobs + 1)
    Ptt = zeros(ns, ns, nobs)
    # the variance of the state in period 1 (DsgeSmoother.m): with lik_init = 1 the unconditional
    # variance, with lik_init = 2 Harvey_scale_factor * I over all the smoother's variables (here
    # all endogenous variables; a_0 = 0 and no T P T' + R Q R' step)
    likelihood_options = context.work.likelihood
    P0 = likelihood_options.lik_init == 1 ? Matrix{Float64}(LRE_results.endogenous_variance) :
         likelihood_options.harvey_scale_factor * Matrix{Float64}(I, ns, ns)
    P[:, :, 1] .= P0
    alphah = zeros(ns, nobs)
    epsilonh = zeros(ny, nobs)
    etah = zeros(np, nobs)
    Valpha = state_uncertainty ? zeros(ns, ns, nobs) : zeros(ns, ns, 0)
    Vepsilon = zeros(ny, ny, 0)
    Veta = zeros(np, np, 0)
    data_pattern = [findall(.!ismissing.(view(Y, :, t))) for t in 1:nobs]
    kws = KalmanSmootherWs{Float64, Int64}(ny, ns, np, nobs)
    kalman_smoother!(Y, c, Z, H, d, T, R, Q, a, att, P, Ptt, alphah, epsilonh, etah, Valpha,
                     Vepsilon, Veta, 1, nobs, 0, kws, data_pattern)
    # KalmanFilterTools dates shocks as Durbin and Koopman (eta_t moves the state from t to t + 1,
    # eta_t = Q R' r_t); Dynare dates them by the period they hit (y_t = T y_{t-1} + R e_t), so
    # e_t = eta_{t-1} and e_1 = Q R' r_0, r_0 being left in the workspace's r_1 at the end
    shocks = zeros(nobs, np)
    shocks[1, :] .= Q * transpose(R) * kws.r_1
    for t in 2:nobs
        shocks[t, :] .= view(etah, :, t - 1)
    end
    ys = results.trends.endogenous_steady_state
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
    kstep = isempty(steps) ? zeros(0, ns, 0) : aK[steps, :, :] .+ reshape(ys, 1, ns, 1)
    filtered = transpose(aK[1, :, 2:(nobs + 1)]) .+ transpose(ys)
    # smoothed state in period 0 (missing_DiffuseKalmanSmootherH1_Z.m): a_0 + P_0 T' r_0, with
    # a_0 = 0 and P_0 the initial variance above
    alphahat0 = P0 * (transpose(T) * kws.r_1)
    return SmootherResults(
        String.(get_endogenous(symboltable)),
        String.(get_exogenous(symboltable)),
        String.(varobs),
        transpose(alphah) .+ transpose(ys),
        transpose(att) .+ transpose(ys),
        filtered,
        steps,
        kstep,
        shocks,
        Matrix(transpose(epsilonh)),
        state_uncertainty ? Valpha : nothing,
        alphahat0 .+ ys,
    )
end
