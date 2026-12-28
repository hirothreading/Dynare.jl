using FastLapackInterface

"""
    compute_Pinf_Pstar(mf, T, R, Q, qz_criterium)

Initial variances of the diffuse Kalman filter (Durbin and Koopman, 2003): `Pinf` for the
nonstationary part, `Pstar` for the stationary part, from a real Schur decomposition of the
transition matrix `T` with the unit roots first, the zero columns of `T` (static variables)
excluded and their variance projected on the stationary states. `mf`: indices of the observed
variables in the state vector; `restrict_columns`: the columns of the state variables (MATLAB's
sixth argument, otherwise the nonzero columns of `T`). Ported from
matlab/estimation/compute_Pinf_Pstar.m (Dynare 7.2).
"""
function compute_Pinf_Pstar(mf::AbstractVector{<:Integer}, T::AbstractMatrix{Float64},
                            R::AbstractMatrix{Float64}, Q::AbstractMatrix{Float64}, qz_criterium::Float64;
                            restrict_columns::Union{Nothing, AbstractVector{<:Integer}} = nothing)
    np = size(T, 1)
    iszero(Q) && return zeros(np, np), zeros(np, np)
    if restrict_columns === nothing
        colmax = vec(maximum(abs, T; dims = 1))
        indx = findall(>=(1e-10), colmax)
        indx0 = findall(<(1e-10), colmax)
    else
        # MATLAB's 6-argument call (the restricted state space of the likelihood): the columns
        # of the state variables
        indx = collect(restrict_columns)
        indx0 = findall(!in(indx), 1:np)
    end
    np0 = length(indx0)
    T0 = T[indx0, indx]             # static variables vs. dynamic ones
    R0 = R[indx0, :]                # shocks of the static variables
    Tn = T[indx, indx]
    Rn = R[indx, :]
    n = size(Tn, 1)
    F = schur(Tn)
    ordschur!(F, abs.(F.values) .> 2 - qz_criterium)
    QT = Matrix(F.Z)
    ST = Matrix(F.T)
    nk = count(abs.(F.values) .> 2 - qz_criterium)
    nk1 = nk + 1
    Pstar = zeros(n, n)
    R1 = transpose(QT) * Rn
    B = R1 * Q * transpose(R1)
    i = n
    while i >= nk + 2
        if ST[i, i - 1] == 0
            if i == n
                c = zeros(n - nk)
            else
                c = ST[nk1:i, :] * (Pstar[:, (i + 1):end] * ST[i, (i + 1):end]) .+
                    ST[i, i] .* (ST[nk1:i, (i + 1):end] * Pstar[(i + 1):end, i])
            end
            q = Matrix{Float64}(I, i - nk, i - nk) .- ST[nk1:i, nk1:i] .* ST[i, i]
            Pstar[nk1:i, i] = q \ (B[nk1:i, i] .+ c)
            Pstar[i, nk1:(i - 1)] = Pstar[nk1:(i - 1), i]
            i -= 1
        else
            if i == n
                c = zeros(n - nk)
                c1 = zeros(n - nk)
            else
                c = ST[nk1:i, :] * (Pstar[:, (i + 1):end] * ST[i, (i + 1):end]) .+
                    ST[i, i] .* (ST[nk1:i, (i + 1):end] * Pstar[(i + 1):end, i]) .+
                    ST[i, i - 1] .* (ST[nk1:i, (i + 1):end] * Pstar[(i + 1):end, i - 1])
                c1 = ST[nk1:i, :] * (Pstar[:, (i + 1):end] * ST[i - 1, (i + 1):end]) .+
                     ST[i - 1, i - 1] .* (ST[nk1:i, (i + 1):end] * Pstar[(i + 1):end, i - 1]) .+
                     ST[i - 1, i] .* (ST[nk1:i, (i + 1):end] * Pstar[(i + 1):end, i])
            end
            S = ST[nk1:i, nk1:i]
            Id = Matrix{Float64}(I, i - nk, i - nk)
            # the four blocks in parentheses: `a  .-S` inside an array literal is parsed as two
            # elements by Julia 1.12 and as `a .- S` by Julia 1.13
            q = [(Id .- S .* ST[i, i])  ((.-S) .* ST[i, i - 1]);
                 ((.-S) .* ST[i - 1, i])  (Id .- S .* ST[i - 1, i - 1])]
            z = q \ vcat(B[nk1:i, i] .+ c, B[nk1:i, i - 1] .+ c1)
            Pstar[nk1:i, i] = z[1:(i - nk)]
            Pstar[nk1:i, i - 1] = z[(i - nk + 1):end]
            Pstar[i, nk1:(i - 1)] = Pstar[nk1:(i - 1), i]
            Pstar[i - 1, nk1:(i - 2)] = Pstar[nk1:(i - 2), i - 1]
            i -= 2
        end
    end
    if i == nk + 1
        c = dot(ST[nk + 1, :], Pstar[:, (nk + 2):end] * ST[nk1, (nk + 2):end]) +
            ST[nk1, nk1] * dot(ST[nk1, (nk + 2):end], Pstar[(nk + 2):end, nk1])
        Pstar[nk1, nk1] = (B[nk1, nk1] + c) / (1 - ST[nk1, nk1] * ST[nk1, nk1])
    end
    Pinf = zeros(n, n)
    for j in 1:nk
        Pinf[j, j] = 1.0
    end
    perm = vcat(indx0, indx)
    if np0 > 0
        # the static variables: ss = s - A z (stationarized static variables); z - z(-1) (growth
        # of the unit roots) only depends on the stationary variables
        Pstar = cat(zeros(np0, np0), Pstar; dims = (1, 2))
        STf = hcat(zeros(np, np0), vcat(T0 * QT, ST))
        R1 = vcat(R0, R1)
        STinf = STf[(np0 + 1):(np0 + nk), (np0 + 1):(np0 + nk)]
        iSTinf = inv(STinf)
        ST0 = copy(STf)
        ST0[:, 1:(np0 + nk)] .= 0.0
        ST00 = STf[1:np0, (np0 + 1):(np0 + nk)]
        ST0[1:np0, (np0 + nk + 1):end] = STf[1:np0, (np0 + nk + 1):end] .-
                                         ST00 * (iSTinf * STf[(np0 + 1):(np0 + nk), (np0 + nk + 1):end])
        R10 = copy(R1)
        R10[1:np0, :] = R1[1:np0, :] .- ST00 * (iSTinf * R1[(np0 + 1):(np0 + nk), :])
        ST0[(np0 + 1):(np0 + nk), :] .= 0.0
        R10[(np0 + 1):(np0 + nk), :] .= 0.0
        Pstar = ST0 * Pstar * transpose(ST0) .+ R10 * Q * transpose(R10)
        STtriu = STinf - I
        STinf0 = ST00 * (I - iSTinf * STtriu)
        Pinf = cat(zeros(np0, np0), Pinf; dims = (1, 2))
        QTb = cat(Matrix{Float64}(I, np0, np0), QT; dims = (1, 2))
        QTinf = copy(QTb)
        QTinf[1:np0, (np0 + 1):(np0 + nk)] = STinf0
        QTinf[perm, :] = copy(QTinf)
        STinf1 = hcat(zeros(np, np0), vcat(STinf0, Matrix{Float64}(I, nk, nk), zeros(n - nk, nk)), zeros(np, n - nk))
        # as MATLAB: the mask of the observed variables is built in the order [indx0; indx]
        # and applied to the rows of QTinf, which are back in the original order
        mfb = [p in mf for p in perm]
        for k in 1:nk
            if norm(QTinf[mfb, :] * STf[perm, k + np0]) < 1e-8
                Pinf[k + np0, k + np0] = 0.0
            end
        end
        Pinf = STinf1 * Pinf * transpose(STinf1)
        QTb[perm, :] = copy(QTb)
        QT = QTb
    else
        for k in 1:nk
            if norm(QT[mf, :] * ST[:, k]) < 1e-8
                Pinf[k, k] = 0.0
            end
        end
    end
    Pinf = QT * Pinf * transpose(QT)
    Pstar = QT * Pstar * transpose(QT)
    return Pstar, Pinf
end

"""
    observation_trends!(context, field)

Handles the `observation_trends` block: a linear trend `g * (first_obs + t - 1)` in observed
variables (MATLAB's `options_.trend_coeffs`, compute_trend_coefficients.m, Dynare 7.2). Each
variable must be observed (`varobs`, as the MATLAB driver requires); a coefficient is a parameter
or a number, taken with the parameter values when the block is read (MATLAB evaluates it when the
smoother runs). The coefficients are kept in `context.workspaces[:observation_trends]` (all
endogenous variables, declaration order); unlike a `deterministic_trends` block they apply to the
observed data only (`calib_smoother`, `detrend_data!`), not to `stoch_simul`.
"""
function observation_trends!(context::Context, field::Dict{String, Any})
    st = context.symboltable
    varobs = String.(context.work.observed_variables)
    coeffs = zeros(context.models[1].endogenous_nbr)
    for (name, value) in field["trends"]
        name in varobs ||
            error("observation_trends: $name is not an observed variable (varobs)")
        v = String(strip(String(value)))
        c = if haskey(st, v) && is_parameter(v, st)
            context.work.params[st[v].orderintype]
        else
            x = tryparse(Float64, v)
            x === nothing && error("observation_trends: the trend of $name must be a parameter or a number (got $v)")
            x
        end
        coeffs[st[name].orderintype] = c
    end
    context.workspaces[:observation_trends] = coeffs
    return nothing
end

# the observation_trends coefficients (all endogenous variables), empty without the block
observation_trend_coeffs(context::Context) =
    haskey(context.workspaces, :observation_trends) ? context.workspaces[:observation_trends]::Vector{Float64} : Float64[]

"""
    trend_calibsmoother!(context, observations; first_obs = 1)

The smoother of `calib_smoother` (and [`calibsmoother!`](@ref)) for models with deterministic
trends or unit roots, at the current first-order solution of the model (`stoch_simul` must have
run): MATLAB's DsgeSmoother.m with `diffuse_filter` (`lik_init = 3`) for the initial variances
(`compute_Pinf_Pstar`), and KalmanFilterTools' diffuse Kalman smoother (its plain smoother when
the model has no unit root). The observed variables are detrended as MATLAB detrends
observation trends: `y_t - ys - g (first_obs + t - 1)` (compute_trend_coefficients.m), where `g`
is the `deterministic_trends` coefficient of the variable; the smoothed variables are stored as
levels, `ys` plus, for each variable with a coefficient (observed or not: the latter is a
Dynare.jl extension of `deterministic_trends`), the same trend (store_smoother_results.m).
Smoothed shocks are dated as MATLAB (the shock of period t moves the state from t - 1 to t).
Results in `context.results.model_results[1].estimation.smoother` (smoothed and updated
variables, shocks), `.estimation.calib_smoother`, `.smoother` and `.filter` (one-step-ahead
predictions, levels, nobs + 1 periods). Ported from matlab/kalman/DsgeSmoother.m,
matlab/estimation/compute_trend_coefficients.m and matlab/kalman/store_smoother_results.m
(Dynare 7.2).
"""
function trend_calibsmoother!(context::Context, observations::AbstractMatrix; first_obs::Int = 1)
    (context.work.likelihood.loglinear || context.work.likelihood.prefilter == 1) &&
        error("calib_smoother: after an estimation with loglinear or prefilter = 1 is not supported yet")
    s, predicted, trend_coeffs = diffuse_smoother_results(context, observations; first_obs = first_obs)
    results = context.results.model_results[1]
    symboltable = context.symboltable
    nobs = size(observations, 2)
    ys = Vector{Float64}(results.trends.endogenous_steady_state)
    store_smoother_results!(context, s)
    results.estimation.calib_smoother = CalibSmootherInfo("calibration", first_obs, nobs, false, Int[], 0, false,
                                                         false, false, copy(ys), trend_coeffs, copy(ys),
                                                         nothing, nothing, nothing)
    periods = row_labels(context.work.data)
    if length(periods) == nobs
        lastperiod = periods[end]
        periods1 = vcat(periods, lastperiod isa Dates.UTInstant ?
                                 typeof(lastperiod)(lastperiod.periods.value + 1) : lastperiod + 1)
        results.filter = AxisArrayTable(predicted, periods1, Symbol.(get_endogenous(symboltable)))
    end
    return nothing
end

"""
    diffuse_start_matters(T, Z, Pinf, data_pattern, qz_criterium)

Whether some result of the diffuse smoother depends on the proper variance of the unit roots of `T` in period 1:
they, or a combination of them, are never identified by the observed variables (`Z`, `data_pattern[t]` the
rows observed in period t), or are not yet where an observation informs on the stationary variables (then their updated
values depend on it, not the smoothed ones), or [`compute_Pinf_Pstar`](@ref) left one out of `Pinf`. `false` if the first period identifies them all.
"""
function diffuse_start_matters(T::AbstractMatrix{Float64}, Z::AbstractMatrix{Float64}, Pinf::AbstractMatrix{Float64},
                               data_pattern, qz_criterium::Float64)
    F = schur(Matrix(T))
    select = abs.(F.values) .> 2 - qz_criterium
    nk = count(select)
    nk == 0 && return false
    rank(Pinf; atol = 1e-8) < nk && return true
    ordschur!(F, select)
    S = F.T[1:nk, 1:nk]
    ZU = Z * F.Z[:, 1:nk]
    N = Matrix{Float64}(I, nk, nk)       # the directions not identified yet
    for pattern in data_pattern
        if !isempty(pattern)
            M = svd(ZU[pattern, :] * N; full = true)
            r = count(>(1e-8), M.S)
            r == size(N, 2) && return false
            r < length(pattern) && return true
            N = N * M.V[:, (r + 1):end]
        end
        N = S * N
    end
    return true
end

"""
    diffuse_smoother_results(context, observations; first_obs = 1) -> (s, predicted, trend_coeffs)

The smoother of [`trend_calibsmoother!`](@ref) without storing anything: the
[`SmootherResults`](@ref) `s` (smoothed and updated variables, shocks; no filtered k-step ahead
variables), the one-step-ahead predictions (levels, nobs + 1 periods × all endogenous variables)
and the trend coefficients of all endogenous variables. At the current first-order solution of
the model (the caller solves it at the parameters it wants). Usable by the smoother of
`estimation` with `lik_init = 3` (`diffuse_filter`).

With diffuse periods, period 0 is a step of MATLAB's filter: the proper variance of period 1 is
`T*Pstar*T' + R*Q*R'` (missing_DiffuseKalmanSmootherH1_Z.m and H3_Z.m). The step is made only where a result
depends on it ([`diffuse_start_matters`](@ref)). The smoothed state in period 0 (`initial_state`) as in MATLAB:
`Pstar*T'*r0 + Pinf*T'*r1`.
"""
function diffuse_smoother_results(context::Context, observations::AbstractMatrix; first_obs::Int = 1)
    symboltable = context.symboltable
    varobs = context.work.observed_variables
    model = context.models[1]
    results = context.results.model_results[1]
    lre_results = results.linearrationalexpectations
    (isempty(lre_results.g1_1) && isempty(lre_results.g1_2)) &&
        error("calib_smoother: with deterministic trends or unit roots, run stoch_simul first")
    ns = model.endogenous_nbr
    np = model.exogenous_nbr
    ys = Vector{Float64}(results.trends.endogenous_steady_state)
    # trend coefficients of all endogenous variables (deterministic_trends), declaration order
    trend_coeffs = zeros(ns)
    lt = results.trends.endogenous_linear_trend
    context.modfileinfo.has_trends && !isempty(lt) && (trend_coeffs .= lt)
    ot = observation_trend_coeffs(context)
    isempty(ot) || (trend_coeffs .+= ot)
    obs_ids = [symboltable[String(v)].orderintype for v in varobs]
    ny, nobs = size(observations)
    trend_index = first_obs:(first_obs + nobs - 1)
    # DsgeSmoother.m: data1 = Y - trend, trend = constant + trend_coeff * (first_obs:first_obs+nobs-1)
    Y = Matrix{Union{Missing, Float64}}(observations)
    detrend_data!(Y, context, varobs; dim = 1, first_period = first_obs)
    Z = zeros(ny, ns)
    for i in 1:ny
        Z[i, obs_ids[i]] = 1.0
    end
    Sm = context.work.Sigma_m
    H = size(Sm) == (ny, ny) ? Matrix{Float64}(Sm) : zeros(ny, ny)
    c = zeros(ny)
    d = zeros(ns)
    T = zeros(ns, ns)
    T[:, model.i_bkwrd_b] .= lre_results.g1_1
    R = Matrix{Float64}(lre_results.g1_2)
    Q = Matrix{Float64}(model.Sigma_e)
    a = zeros(ns, nobs + 1)
    att = zeros(ns, nobs)
    alphah = zeros(ns, nobs)
    epsilonh = zeros(ny, nobs)
    etah = zeros(np, nobs)
    Valpha = zeros(ns, ns, 0)
    Vepsilon = zeros(ny, ny, 0)
    Veta = zeros(np, np, 0)
    data_pattern = [findall(.!ismissing.(view(Y, :, t))) for t in 1:nobs]
    # options_.qz_criterium: 1 + 1e-6 by default
    Pstar0, Pinf0 = compute_Pinf_Pstar(obs_ids, T, R, Q, 1 + 1e-6)
    # heteroskedastic_filter: the covariance matrix of the shocks of each period (else Q itself)
    Q0 = Q
    Qvec = heteroskedastic_covariances(context, Q0, nobs)
    Qvec === nothing || (Q = Qvec)
    Pstar = zeros(ns, ns, nobs + 1)
    Pstartt = zeros(ns, ns, nobs + 1)
    period0_step = !iszero(Pinf0) && (Qvec !== nothing || diffuse_start_matters(T, Z, Pinf0, data_pattern, 1 + 1e-6))
    Pstar[:, :, 1] .= period0_step ? T * Pstar0 * transpose(T) .+ R * shock_covariance(Q, 1) * transpose(R) : Pstar0
    kalman_tol = context.work.likelihood.kalman_tol
    # MATLAB's options_.kalman_algo = 4 (that of an estimation command): the univariate smoother
    univariate_algo = context.work.likelihood.kalman_algo == 4
    if iszero(Pinf0)
        kws = KalmanSmootherWs{Float64, Int64}(ny, ns, np, nobs)
        run_smoother! = () -> kalman_smoother!(Y, c, Z, H, d, T, R, next_period_shocks(Q), a, att, Pstar, Pstartt, alphah, epsilonh, etah,
                                               Valpha, Vepsilon, Veta, 1, nobs, 0, kws, data_pattern;
                                               kalman_tol = kalman_tol, univariate = univariate_algo)
    else
        Pinf = zeros(ns, ns, nobs + 1)
        Pinftt = zeros(ns, ns, nobs + 1)
        Pinf[:, :, 1] .= Pinf0
        kws = DiffuseKalmanSmootherWs{Float64, Int64}(ny, ns, np, nobs)
        # options_.diffuse_kalman_tol (1e-6 by default) for the rank of Finf
        run_smoother! = () -> diffuse_kalman_smoother!(Y, c, Z, H, d, T, R, next_period_shocks(Q), a, att, Pinf, Pinftt, Pstar, Pstartt,
                                                       alphah, epsilonh, etah, Valpha, Vepsilon, Veta, 1, nobs, 0, 1e-6,
                                                       kws, data_pattern; kalman_tol = kalman_tol,
                                                       univariate = univariate_algo)
    end
    univariate = nothing
    try
        run_smoother!()
    catch e
        # as MATLAB with a forecast error variance that is not positive definite, or with correlated
        # measurement errors where the univariate smoother is needed
        univariate_smoother_needed(context, e)
        univariate = run_univariate_smoother(Y, Z, H, T, R, Q, zeros(ns), Pinf0, Pstar0, kalman_tol,
                                             context.work.likelihood.diffuse_kalman_tol; Q0 = Q0,
                                             Pinf_Pstar = (T1, R1, Q1) -> compute_Pinf_Pstar(obs_ids, T1, R1, Q1, 1 + 1e-6))
        a, att, alphah, epsilonh = univariate.a1, univariate.att, univariate.alphahat, univariate.epsilonhat
    end
    # KalmanFilterTools dates the shocks as Durbin and Koopman (eta_t = Q R' r_t moves the state
    # from t to t + 1); MATLAB by the period they hit: e_t = eta_{t-1}, e_1 = Q R' r_0, r_0 being
    # left in the workspace's r_1
    shocks = zeros(nobs, np)
    if univariate === nothing
        shocks[1, :] .= shock_covariance(Q, 1) * transpose(R) * kws.r_1
        for t in 2:nobs
            shocks[t, :] .= view(etah, :, t - 1)
        end
        missing_measurement_errors!(epsilonh, Y, H, univariate_algo)
        # the state in period 0: Pstar*T'*r0 + Pinf*T'*r1
        alphahat0 = Pstar0 * (transpose(T) * kws.r_1)
        if !iszero(Pinf0)
            r1 = if period0_step
                kws.r1_1
            else
                # MATLAB's r1 belongs to the variance T*Pstar*T' + R*Q*R' of period 1: from
                # alphahat_1 = (T*Pstar*T' + R*Q*R')*r0 + Pinf*r1
                P1r0 = T * (Pstar0 * (transpose(T) * kws.r_1)) .+ R * (Q * (transpose(R) * kws.r_1))
                pinv(Pinf0; rtol = 1e-10) * (alphah[:, 1] .- P1r0)
            end
            alphahat0 .+= Pinf0 * (transpose(T) * r1)
        end
    else
        shocks .= transpose(univariate.etahat)
        alphahat0 = univariate.alphahat0
    end
    trend = [ys[j] + trend_coeffs[j] * trend_index[t] for t in 1:nobs, j in 1:ns]
    smoothed = transpose(alphah) .+ trend
    updated = transpose(att) .+ trend
    # one-step-ahead predictions a_t (t = 1, ..., nobs + 1), levels
    trend1 = [ys[j] + trend_coeffs[j] * (first_obs + t - 1) for t in 1:(nobs + 1), j in 1:ns]
    predicted = transpose(a) .+ trend1
    s = SmootherResults(String.(get_endogenous(symboltable)), String.(get_exogenous(symboltable)),
                        String.(varobs), smoothed, updated, predicted[2:end, :], Int[], zeros(0, ns, 0),
                        shocks, Matrix(transpose(epsilonh)), nothing,
                        alphahat0 .+ ys)
    return s, predicted, trend_coeffs
end

function make_state_space!(
    A::VecOrMat{Float64},
    B::VecOrMat{Float64},
    Σy::Matrix{Float64},
    g1_1::AbstractVecOrMat{Float64},
    g1_2::AbstractVecOrMat{Float64},
    context::Context,
    ws::LinearRationalExpectationsWs,
)
    vA = view(A, :, context.models[1].i_bckwrd_b)
    vA .= g1_1
    B = g1_2
    extended_lyapd!(Σy, A, B, ws.lyapd_ws)
end
