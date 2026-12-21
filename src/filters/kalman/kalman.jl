using FastLapackInterface

"""
    trend_calibsmoother!(context, observations)

The smoother of [`calibsmoother!`](@ref) for models with deterministic trends or unit roots
(KalmanFilterTools' Kalman smoother on detrended data, its diffuse smoother with unit roots),
at the current solution of the model. Results in `context.results.model_results[1].smoother`
(smoothed variables and shocks, shocks dated as MATLAB Dynare) and `.filter`. Not compared with
MATLAB.
"""
function trend_calibsmoother!(context::Context, observations::AbstractMatrix)
    symboltable = context.symboltable
    varobs = context.work.observed_variables
    has_trends = context.modfileinfo.has_trends
    endogenous_vars = get_endogenous(symboltable)
    exogenous_vars = get_exogenous(symboltable)
    varobs_ids =
        [symboltable[v].orderintype for v in varobs if is_endogenous(v, symboltable)]
    model = context.models[1]
    results = context.results.model_results[1]
    lre_results = results.linearrationalexpectations
    Y = deepcopy(observations)
    detrend_data!(
        Y,
        context,
        context.work.observed_variables,
        dim = 1
    )

    periods = row_labels(context.work.data)
    statevar_ids = model.i_bkwrd_b
    kalman_statevar_ids = collect(1:model.endogenous_nbr)
    ns = length(kalman_statevar_ids)
    np = model.exogenous_nbr
    ny, nobs = size(Y)
    c = zeros(ny)
    k1 = findall(in(varobs_ids), kalman_statevar_ids)
    k2 = findall(in(statevar_ids), kalman_statevar_ids)
   
    Z = zeros(ny, ns)
#    Y = zeros(Union{Missing, Float64}, nobs, ny)
    endo_names = get_endogenous(context.symboltable)
    for i = 1:ny
        #        Y[:, i] .= Matrix(data[Symbol(varobs[i])])
        Z[i, varobs_ids[i]] = 1.0
    end
    H = zeros(ny, ny)
    d = zeros(ns)
    T = zeros(ns, ns)
    vg1 = view(
        lre_results.g1_1,
        kalman_statevar_ids,
        :,
    )
    T[:, k2] .= vg1
    R = zeros(ns, np)
    vg2 = view(
        lre_results.g1_2,
        kalman_statevar_ids,
        :,
    )
    R .= vg2
    Q = model.Sigma_e
    a0 = zeros(ns, nobs + 1)
    alphah = zeros(ns, nobs)
    att = zeros(ns, nobs)
    epsilonh = zeros(ny, nobs)
    etah = zeros(np, nobs)
    P = zeros(ns, ns, nobs + 1)
    Ptt = zeros(ns, ns, nobs + 1)
    vv = view(
        lre_results.endogenous_variance,
        kalman_statevar_ids,
        kalman_statevar_ids,
    )
    P[:, :, 1] .= vv
    Valpha = zeros(ns, ns, nobs)
    Vepsilon = zeros(ny, ny, nobs)
    Veta = zeros(np, np, nobs)
    start = 1
    last = nobs
    presample = 0
    data_pattern = Vector{Vector{Int64}}(undef, 0)
    for i = 1:nobs
        push!(data_pattern, findall(.!ismissing.(Y[:, i])))
    end
    diffuse = count(lre_results.stationary_variables) != model.endogenous_nbr
    tR = R
    if !diffuse
        kws = KalmanSmootherWs{Float64,Int64}(ny, ns, model.exogenous_nbr, nobs)
        kalman_smoother!(
            Y,
            c,
            Z,
            H,
            d,
            T,
            R,
            Q,
            a0,
            att,
            P,
            Ptt,
            alphah,
            epsilonh,
            etah,
            Valpha,
            Vepsilon,
            Veta,
            start,
            last,
            presample,
            kws,
            data_pattern
        )
    else
        schur_ws = SchurWs(T)
        F = Schur(
            LAPACK.gees!(
                schur_ws,
                'V',
                T,
                select = FastLapackInterface.ed,
                criterium = 1 - 1e-6,
            )...,
        )
        td = transpose(F.Z) * d
        tR = transpose(F.Z) * R
        tZ = Z * F.Z

        P = zeros(ns, ns, nobs + 1)
        k = count(abs.(F.values) .> 1 - 1e-6)
        vT = view(T, (k+1):ns, (k+1):ns)
        vP = view(P, (k+1):ns, (k+1):ns, 1)
        vtR = view(tR, (k+1):ns, :)
        k1 = ns - k
        lyapd_ws = LyapdWs(k1)
        LinearRationalExpectations.extended_lyapd_core!(
            vP,
            vT,
            vtR * Q * transpose(vtR),
            lyapd_ws,
        )
        Pinf = zeros(ns, ns, nobs + 1)
        for i = 1:k
            Pinf[i, i, 1] = 1.0
        end
        Pinftt = zeros(ns, ns, nobs + 1)
        kws = DiffuseKalmanSmootherWs{Float64,Int64}(ny, ns, model.exogenous_nbr, nobs)
        diffuse_kalman_smoother!(
            Y,
            c,
            tZ,
            H,
            td,
            T,
            tR,
            Q,
            a0,
            att,
            Pinf,
            Pinftt,
            P,
            Ptt,
            alphah,
            epsilonh,
            etah,
            Valpha,
            Vepsilon,
            Veta,
            start,
            last,
            presample,
            1e-8,
            kws,
            data_pattern
        )
        a0 = F.Z * a0
        alphah = F.Z * alphah
    end 

    endo_symb = [Symbol(v) for v in endogenous_vars]
    exo_symb = [Symbol(v) for v in exogenous_vars]
    smoother = copy(alphah)
    filter = copy(a0)
    steadystate = context.results.model_results[1].trends.endogenous_steady_state
    if has_trends
        add_linear_trend!(
            filter,
            a0,
            steadystate,
            results.trends.endogenous_linear_trend,
        )
        add_linear_trend!(
            smoother,
            alphah,
            steadystate,
            results.trends.endogenous_linear_trend,
        )
    else
        filter .+= steadystate
        smoother .+= steadystate
    end
    lastperiod = periods[end]
    T = typeof(lastperiod)
    if T <: Dates.UTInstant
        periods1 = vcat(periods, T(lastperiod.periods.value + 1))
    else
        periods1 = vcat(periods, lastperiod + 1)
    end 
    results.filter = AxisArrayTable(transpose(filter), 
                                    periods1, 
                                    endo_symb)
    # shocks dated as MATLAB Dynare (the shock of period t moves the state from t - 1 to t):
    # KalmanFilterTools dates them as Durbin and Koopman, e_t = eta_{t-1}, and e_1 = Q R' r_0,
    # r_0 being left in the workspace's r_1 (transformed by the Schur vectors in the diffuse case)
    shocks = zeros(np, nobs)
    shocks[:, 1] .= Q * transpose(diffuse ? tR : R) * kws.r_1
    for t in 2:nobs
        shocks[:, t] .= view(etah, :, t - 1)
    end
    results.smoother = AxisArrayTable(transpose(vcat(smoother, shocks)),
                                      periods,
                                      vcat(endo_symb, exo_symb))
    return nothing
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
