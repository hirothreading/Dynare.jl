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
                  state_uncertainty = false, a_initial = nothing)

The Kalman smoother of a linear model at the current parameters of `context` (the model must
have been solved at them). The state vector is all endogenous variables, its initial variance
the unconditional one (`lik_init = 1`, MATLAB's default; models with unit roots raise an
error). `a_initial` (`calib_smoother` with a `filter_initial_state` block): the prediction of the
state for period 1, in deviations from the steady state (DsgeSmoother.m's `T*a_initial`); by
default 0. Returns a [`SmootherResults`](@ref).
Ported from matlab/kalman/DsgeSmoother.m and matlab/kalman/store_smoother_results.m (Dynare 7.2).
"""
function dsge_smoother(context::Context, observations, varobs; filter_step_ahead = Int[],
                       state_uncertainty::Bool = false, a_initial = nothing)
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
    a_initial === nothing || (a[:, 1] .= a_initial)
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
    # a_0 = 0 (or, as MATLAB, the prediction a_initial for period 1) and P_0 the initial variance above
    alphahat0 = P0 * (transpose(T) * kws.r_1)
    a_initial === nothing || (alphahat0 .+= a_initial)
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

"""
    redux_kalman_smoother(Y, data_index, Z, H, T, R, Q, a0, P0, nk; state_uncertainty = false, kalman_tol = 1e-10)

Ported from matlab/kalman/missing_DiffuseKalmanSmootherH1_Z.m (Dynare 7.2, non-diffuse, with
`smoother_redux`): the multivariate Kalman filter and smoother of the state space
`y_t = Z α_t + ε_t`, `α_t = T α_{t-1} + R e_t`, with what `smoother_redux` needs besides the
smoothed states and shocks: `aalphahat` (E(α_{t-1} | y_1..y_t)), `eetahat` (E(e_t | y_1..y_t)),
`aalphahat0`, and the variance of the smoothed `[α_t; e_t]` (`V`, (mm + rr) × (mm + rr) × T).
`a0`, `P0`: mean and variance of the state in period 1 (MATLAB's `a_initial`, `Pstar`); `Y` in
deviations from the steady state, `data_index[t]` the observed rows of period t. Shocks are
dated as Dynare (`etahat[:, t]` moves the state from t - 1 to t).
"""
function redux_kalman_smoother(Y, data_index, Z, H, T, R, Q, a0, P0, nk; state_uncertainty = false,
                               kalman_tol = 1e-10)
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
    QQ = R * Q * transpose(R)
    QRt = Q * transpose(R)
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
            sig = sqrt.(diag(F))
            S = sig * sig'
            (any(diag(F) .< kalman_tol) || 1 / cond(F ./ S, 1) < kalman_tol) &&   # MATLAB: rcond
                error("estimation: smoother_redux: the forecast error variance is singular in period $t " *
                      "(MATLAB switches to the univariate smoother there, which is not ported for smoother_redux)")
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
    RQ = R * Q
    if state_uncertainty
        ptmp = [zeros(mm, mm) RQ; RQ' Q]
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
        ptmp = [P0 RQ; RQ' Q]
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
[`SmootherResults`](@ref).
"""
function dsge_smoother_redux(context::Context, observations, varobs; filter_step_ahead = Int[],
                             state_uncertainty::Bool = false)
    model = context.models[1]
    symboltable = context.symboltable
    results = context.results.model_results[1]
    LRE_results = results.linearrationalexpectations
    likelihood_options = context.work.likelihood
    likelihood_options.lik_init in (1, 2) ||
        error("estimation: the smoother with lik_init = $(likelihood_options.lik_init) is not supported yet")
    likelihood_options.lik_init == 2 || count(LRE_results.stationary_variables) == model.endogenous_nbr ||
        error("estimation: the smoother of models with unit roots (diffuse filter) is not supported yet")
    n = model.endogenous_nbr
    np = model.exogenous_nbr
    Y = Matrix{Union{Missing, Float64}}(observations)
    detrend_data!(Y, context, varobs, dim = 1)
    ny, nobs = size(Y)
    obs_ids = [symboltable[String(v)].orderintype for v in varobs]
    # the full transition (MATLAB's kalman_transition_matrix) and the restricted state
    A = zeros(n, n)
    A[:, model.i_bkwrd_b] .= LRE_results.g1_1
    B = Matrix{Float64}(LRE_results.g1_2)
    rv = sort(union(obs_ids, model.i_bkwrd_b))
    mm = length(rv)
    T = A[rv, rv]
    R = B[rv, :]
    Q = Matrix{Float64}(model.Sigma_e)
    H = Matrix{Float64}(context.work.Sigma_m)
    Z = zeros(ny, mm)
    for i in 1:ny
        Z[i, findfirst(==(obs_ids[i]), rv)] = 1.0
    end
    P0 = likelihood_options.lik_init == 1 ? Matrix{Float64}(LRE_results.endogenous_variance[rv, rv]) :
         likelihood_options.harvey_scale_factor * Matrix{Float64}(I, mm, mm)
    data_index = [findall(!ismissing, view(Y, :, t)) for t in 1:nobs]
    Yf = Float64.(coalesce.(Y, NaN))
    steps = collect(Int, filter_step_ahead)
    nk = isempty(steps) ? 1 : maximum(steps)
    s = redux_kalman_smoother(Yf, data_index, Z, H, T, R, Q, zeros(mm), P0, nk; state_uncertainty = state_uncertainty)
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
    ys = results.trends.endogenous_steady_state
    kstep = isempty(steps) ? zeros(0, n, 0) : aK[steps, :, :] .+ reshape(ys, 1, n, 1)
    return SmootherResults(
        String.(get_endogenous(symboltable)),
        String.(get_exogenous(symboltable)),
        String.(varobs),
        transpose(alpha[:, 2:end]) .+ transpose(ys),
        transpose(upd) .+ transpose(ys),
        transpose(aK[1, :, 2:(nobs + 1)]) .+ transpose(ys),
        steps,
        kstep,
        Matrix(transpose(s.etahat)),
        Matrix(transpose(s.epsilonhat)),
        Vfull,
        alpha[:, 1] .+ ys,
    )
end

"""
    smoother2histval!(context, field)

Handles `smoother2histval` (preprocessor statement `smoother_2_histval`). Ported from
matlab/smoother2histval.m (Dynare 7.2): the smoothed variables and shocks of the last smoother
(`context.results.model_results[1].estimation.smoother`, levels) in period `period` (default: the
last observation) become the initial conditions (`histval`) of the simulations that follow
(`stoch_simul(periods = ...)`, ...). As in MATLAB, every endogenous variable starts at its steady
state and every shock at zero, then the variables of `invars` (default: all the smoothed
variables and shocks) are copied to `outvars` (default: `invars`); the code takes every variable,
not only the state variables and lagged shocks that the manual names. `outfile` (MATLAB: a
`dseries` saved in a `.mat` file for `histval_file`) raises an error: Dynare.jl's parser has no
`histval_file` yet.
"""
function smoother2histval!(context::Context, field::Dict{String, Any})
    opts = get(field, "options", Dict{String, Any}())
    haskey(opts, "outfile") &&
        error("smoother2histval: the outfile option is not supported yet (Dynare.jl has no histval_file to read it)")
    for k in keys(opts)
        k in ("period", "invars", "outvars") || error("smoother2histval: option $k is not supported yet")
    end
    s = context.results.model_results[1].estimation.smoother
    ps = context.results.model_results[1].estimation.posterior_smoother
    if s === nothing && ps !== nothing
        # after an MCMC: the posterior mean (MATLAB's post_metropolis case)
        s = (endogenous_names = ps.endogenous_names, exogenous_names = ps.exogenous_names,
             smoothed_variables = ps.smoothed_variables.mean, smoothed_shocks = ps.smoothed_shocks.mean)
    end
    s === nothing &&
        error("Could not find smoothed variables, did you compute them? (either by the \"smoother\" option of the \"estimation\" command, or the \"calib_smoother\" command")
    model = context.models[1]
    symboltable = context.symboltable
    endo = String.(get_endogenous(symboltable))
    exo = String.(get_exogenous(symboltable))
    n = size(s.smoothed_variables, 1)
    lags = model.maximum_lag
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
    # rows: lags (the last row is the period before the simulation), columns: endogenous then
    # exogenous variables, as the histval block stores them
    histval = Matrix{Union{Float64, Missing}}(undef, lags, length(endo) + length(exo))
    for l in 1:lags
        histval[l, 1:length(endo)] = ys
        histval[l, length(endo)+1:end] = isempty(xs) ? zeros(length(exo)) : xs
    end
    rows = (period - lags + 1):period
    for (vin, vout) in zip(invars, outvars)
        k = findfirst(==(vin), s.endogenous_names)
        values = if k !== nothing
            s.smoothed_variables[rows, k]
        else
            kx = findfirst(==(vin), s.exogenous_names)
            kx === nothing && error("smoother2histval: unknown input variable")
            s.smoothed_shocks[rows, kx]
        end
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
