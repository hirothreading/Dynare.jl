# OccBin smoother: the piecewise Kalman smoother of the estimation command for models with
# occasionally binding constraints. Ported from Dynare 7.2 (Dynare Team, GPL-3+):
# matlab/+occbin/DSGE_smoother.m (the driver), the OccBin path of matlab/kalman/DsgeSmoother.m
# (without smoother_redux), the OccBin path of
# matlab/kalman/missing_DiffuseKalmanSmootherH3_Z.m (univariate filter and smoother with
# per-period regime matrices; its diffuse periods are in diffuse.jl), matlab/+occbin/kalman_update_algo_3.m with its local function
# occbin_kalman_update, the univariate path of matlab/+occbin/kalman_update_engine.m (shared with
# the PKF likelihood: occbin_kalman_update_engine_core in pkf.jl), and the default options of the
# smoother in matlab/+occbin/set_default_options.m.
#
# Supported: one constraint, lik_init 1 to 5 (3: diffuse_filter, kalman_algo = 3), measurement errors with a
# diagonal covariance, missing observations. Not supported (they raise an error): two constraints (the
# solver has no initial regime guess for them), smoother_redux, the IVF
# smoother (smoother_inversion_filter), heteroskedastic_filter, options of occbin_setup other
# than the defaults of the smoother.
#
# The state vector is all endogenous variables in declaration order (MATLAB: all endogenous
# variables in decision-rule order, as with consider_all_endogenous); results are the same up to
# rounding.

"Result of one univariate update (the outputs of kalman_update_algo_3.m that the smoother uses)."
struct OccbinUnivariateUpdate
    a::Matrix{Float64}            # mm × (nk + 1): the updated state at t, then the 1..nk step forecasts
    a1::Matrix{Float64}           # mm × 2
    P::Array{Float64, 3}          # mm × mm × (nk + 1)
    P1::Array{Float64, 3}         # mm × mm × 2
    v::Matrix{Float64}            # pp × 2
    Fi::Matrix{Float64}           # pp × 2
    Ki::Array{Float64, 3}         # mm × pp × 2
    T::Array{Float64, 3}          # the regime matrices of the simulation's shock periods
    R::Array{Float64, 3}
    C::Matrix{Float64}
    regimes::Vector{OccbinRegime}
    error_flag::Int
    lik::PKFLik
    # for smoother_redux: the smoothed states and shocks of the window (periods t - 1 and t) and
    # the first-period regime matrices of the simulation over all endogenous variables
    alphahat::Matrix{Float64}
    etahat::Matrix{Float64}
    Tfull::Matrix{Float64}
    Rfull::Matrix{Float64}
    Cfull::Vector{Float64}
end

function occbin_univariate_failed(error_flag, a, a1, P, P1, v, Fi, Ki)
    mm = size(a, 1)
    return OccbinUnivariateUpdate(a, a1, P, P1, v, Fi, Ki, fill(NaN, mm, mm, 0), fill(NaN, mm, 0, 0),
                                  fill(NaN, mm, 0), OccbinRegime[], error_flag, Inf,
                                  zeros(0, 0), zeros(0, 0), zeros(0, 0), zeros(0, 0), Float64[])
end

"Index of the state variable that observed variable `i` is (the 1 in row `i` of `Z`)."
occbin_observed_states(Z::AbstractMatrix) = [findfirst(!iszero, view(Z, i, :)) for i in axes(Z, 1)]

"""
    occbin_kalman_update_univariate!(a, a1, P, P1, data_index, obs, v, Y, H, Q, TT, RR, CC, Ki, Fi, kalman_tol)

Ported from the local function occbin_kalman_update of matlab/+occbin/kalman_update_algo_3.m
(Dynare 7.2): the univariate Kalman update of the second period of a two-period window with
the matrices `TT[:, :, 2]`, `RR[:, :, 2]`, `CC[:, 2]`, then the smoother over the window (the
first period's `Fi`, `Ki`, `v` come from the main filter). `H` is the vector of measurement
error variances, `obs[i]` the state that observed variable `i` is. Updates `a`, `a1`, `P`, `P1`,
`v`, `Fi`, `Ki` in place and returns the smoothed states, the smoothed shocks (both mm × 2 and
exo × 2) and the likelihood contribution.

A forecast error variance that is not positive definite (a negative calibrated variance, an indefinite
covariance matrix): the states and shocks are real numbers, an observation whose variance is not above
`kalman_tol` being skipped. MATLAB's likelihood contribution is complex if a variance is negative
(`sig = sqrt(diag(F))`) or `det(F)` is: it only serves to choose between regimes (`PKFLik`, pkf.jl).
"""
function occbin_kalman_update_univariate!(a, a1, P, P1, data_index, obs, v, Y, H, Q, TT, RR, CC, Ki, Fi,
                                          kalman_tol)
    mm = size(a, 1)
    t = 2
    T = TT[:, :, t]
    R = RR[:, :, t]
    C = CC[:, t]
    QQ = R * Q * transpose(R)
    a1[:, t] = T * a[:, t-1] + C
    a[:, t] = a1[:, t]
    P1[:, :, t] = T * P[:, :, t-1] * T' + QQ
    P[:, :, t] = P1[:, :, t]
    di = data_index[t]
    lik = Inf
    if isempty(di)
        Fi[:, t] .= 0
        Ki[:, :, t] .= 0
        lik = 0.0
    else
        oi = obs[di]
        vv = Y[di, t] - a[oi, t]
        F = P[oi, oi, t] + diagm(H[di])
        sig = sqrt.(abs.(diag(F)))
    end
    for i in di
        j = obs[i]
        v[i, t] = Y[i, t] - a[j, t]                  # nu_{t,i} in 6.13 in DK (2012)
        Fi[i, t] = P[j, j, t] + H[i]                 # F_{t,i}, H diagonal
        Ki[:, i, t] = P[:, j, t]                     # K_{t,i} * F_{t,i}
        if Fi[i, t] > kalman_tol
            k = Ki[:, i, t]
            a[:, t] = a[:, t] + k * v[i, t] / Fi[i, t]
            P[:, :, t] = P[:, :, t] - k * k' / Fi[i, t]
        end
    end
    if !isempty(di)
        S = sig * sig'
        dF = det(F ./ S)
        log_dF = (dF < 0 ? log(-dF) : log(dF)) + 2 * sum(log.(sig))
        # MATLAB's inv of a singular matrix returns Inf (with a warning): a NaN or infinite
        # contribution, which kalman_update_engine.m turns into error 323
        iF = try
            inv(F ./ S) ./ S
        catch e
            e isa SingularException || rethrow()
            fill(Inf, size(F))
        end
        nneg = count(<(0), diag(F))
        if nneg > 0
            # sig is imaginary for a negative variance and sig' its conjugate: det(F./(sig*sig')) is as above,
            # inv(F./(sig*sig'))./(sig*sig') has the sign of the elements that pair a negative with a positive
            # variance changed, and 2*log(sig) has the imaginary part π
            iF .*= sign.(diag(F)) * transpose(sign.(diag(F)))
        end
        lik = log_dF + transpose(vv) * iF * vv + length(di) * log(2π)
        npi = nneg + (dF < 0)
        npi > 0 && (lik = complex(lik, npi * π))
    end
    alphahat = zeros(mm, 2)
    etahat = zeros(size(Q, 1), 2)
    ri = zeros(mm)
    for t in (2, 1)
        for i in reverse(data_index[t])
            if Fi[i, t] > kalman_tol
                j = obs[i]
                # Li = I - Ki Z_i / Fi; ri = Z_i' v / Fi + Li' ri  (DK (2012), 6.15)
                kr = dot(view(Ki, :, i, t), ri)
                ri[j] += v[i, t] / Fi[i, t]
                ri[j] -= kr / Fi[i, t]
            end
        end
        alphahat[:, t] = a1[:, t] + P1[:, :, t] * ri
        etahat[:, t] = Q * transpose(RR[:, :, t]) * ri
        ri = transpose(TT[:, :, t]) * ri
    end
    return alphahat, etahat, lik
end

"""
    occbin_kalman_update_algo_3(m, a0, a1, P0, P1, data_index, v, Fi1, Ki1, Y, TT, RR, CC, regimes0, nk, kalman_tol; guess_regime = false, t = 1)

Ported from matlab/+occbin/kalman_update_algo_3.m (Dynare 7.2): the univariate counterpart of
[`occbin_kalman_update_algo_1`](@ref), used by the OccBin smoother. Differences with algo_1, as
in MATLAB: the update is univariate (`Fi`, `Ki`, `kalman_tol`), there is no check of the
forecast-error variance (errors 325, 326), the guess-and-verify loop does not retry the solver
without the regime guess, and the simulation has `max(3, 1 + nk)` shock periods so that the
returned `a` and `P` hold the 1 to `nk` step ahead forecasts. `t`: the period updated, for the covariance matrices of
its shocks and of the next period's with `heteroskedastic_filter`.
"""
function occbin_kalman_update_algo_3(m::OccbinPKFModel, a0, a1in, P0, P1in, data_index, vin, Fi1, Ki1, Y,
                                     TTin, RRin, CCin, regimes0::Union{Nothing, Vector{OccbinRegime}},
                                     nk::Int, kalman_tol::Float64; guess_regime::Bool = false, t::Int = 1)
    mm = length(m.rv)
    pp = size(m.Z, 1)
    nexo = size(m.R0, 2)
    rv = m.rv
    obs = occbin_observed_states(m.Z)
    H = diag(m.H)
    nk = max(nk, 1)
    base = occbin_base_regime(1)
    regimes_ = [base, base, base]
    a = zeros(mm, 2)
    a[:, 1] = a0
    a1 = copy(a1in)
    P = zeros(mm, mm, 2)
    P[:, :, 1] = P0
    P1 = copy(P1in)
    v = copy(vin)
    Fi = zeros(pp, 2)
    Fi[:, 1] = Fi1
    Ki = zeros(mm, pp, 2)
    Ki[:, :, 1] = Ki1
    TT = copy(TTin)
    RR = copy(RRin)
    CC = copy(CCin)
    Q = occbin_shock_covariance(m, t)
    if regimes0 === nothing
        # base regime for the second period (occbin.dynare_resolve with the base regime)
        TT[:, :, 2] = m.T0
        RR[:, :, 2] = m.R0
        CC[:, 2] .= 0
        regimes0 = copy(regimes_)
    elseif guess_regime
        # matrices of the guessed regime, and the regimes it implies for the next two periods
        T2, R2, C2 = occbin_regime_matrices(m, regimes0[1])
        TT[:, :, 2] = T2
        RR[:, :, 2] = R2
        CC[:, 2] = C2
        regimes0 = copy(regimes0)
        bindx = occbin_backward_map_regime(regimes0[1].regime[1], regimes0[1].regimestart[1])
        bindx = bindx[2:end]
        r, rs, _ = occbin_map_regime(bindx)
        length(regimes0) < 2 && push!(regimes0, base)
        regimes0[2] = OccbinRegime([r], [rs])
        bindx = bindx[2:end]
        r, rs, _ = occbin_map_regime(bindx)
        length(regimes0) < 3 && push!(regimes0, base)
        regimes0[3] = OccbinRegime([r], [rs])
    end
    alphahat, etahat, lik =
        occbin_kalman_update_univariate!(a, a1, P, P1, data_index, obs, v, Y, H, Q, TT, RR, CC, Ki, Fi, kalman_tol)
    opts = deepcopy(m.simul)
    opts.SHOCKS = zeros(max(3, 1 + nk), nexo)
    opts.SHOCKS[1, :] = etahat[:, 2]
    opts.exo_pos = collect(1:nexo)
    endo_init = zeros(length(m.ys))
    endo_init[rv] = alphahat[:, 1]
    opts.endo_init = endo_init
    opts.init_regime = OccbinRegime[]
    if guess_regime
        opts_guess = deepcopy(opts)
        opts_guess.init_regime = regimes0
        out = occbin_pkf_solve(m, opts_guess)
        out.error_flag != 0 && (out = occbin_pkf_solve(m, opts))
    else
        out = occbin_pkf_solve(m, opts)
        if out.error_flag != 0
            opts_retry = deepcopy(opts)
            opts_retry.init_regime = regimes0
            out = occbin_pkf_solve(m, opts_retry)
        end
    end
    out.error_flag != 0 && return occbin_univariate_failed(out.error_flag, a, a1, P, P1, v, Fi, Ki)
    regimes_ = out.regime_history
    myregime = any(any(r) for reg in regimes_ for r in reg.regime)
    regime_hist = [regimes0[1]]
    lik_hist = PKFLik[lik]
    niter = 1
    is_periodic = false
    if myregime || regimes_[1] != regimes0[1]
        while regimes_[1] != regimes0[1] && !is_periodic && out.error_flag == 0 &&
              niter <= m.options.max_number_of_iterations
            niter += 1
            TT[:, :, 2] = out.T[rv, rv, 1]
            RR[:, :, 2] = out.R[rv, :, 1]
            CC[:, 2] = out.C[rv, 1]
            push!(regime_hist, regimes_[1])
            alphahat, etahat, lik = occbin_kalman_update_univariate!(a, a1, P, P1, data_index, obs, v, Y, H, Q,
                                                                     TT, RR, CC, Ki, Fi, kalman_tol)
            push!(lik_hist, lik)
            opts.SHOCKS[1, :] = etahat[:, 2]
            endo_init = zeros(length(m.ys))
            endo_init[rv] = alphahat[:, 1]
            opts.endo_init = endo_init
            opts.init_regime = [regimes_[1]]
            opts.periods = max(opts.periods, maximum(maximum(s) for reg in regimes_ for s in reg.regimestart))
            out = occbin_pkf_solve(m, opts)
            # unlike kalman_update_algo_1.m, no second try without the regime guess
            out.error_flag != 0 && return occbin_univariate_failed(out.error_flag, a, a1, P, P1, v, Fi, Ki)
            regimes0 = regimes_
            regimes_ = out.regime_history
            k0 = findfirst(k -> regime_hist[k] == regimes_[1], 1:niter-1)
            is_periodic = k0 !== nothing
            if is_periodic
                # options_.occbin.filter.periodic_solution (true by default): project
                # conditional on the regime of the cycle with the smallest lik (the most likely)
                _, im = occbin_matlab_min(lik_hist[k0:end])
                opts.init_regime = [regime_hist[k0+im-1]]
                opts.periods = max(opts.periods, maximum(maximum(s) for reg in regimes0 for s in reg.regimestart))
                opts.maxit = 1
                out = occbin_pkf_solve(m, opts)
                out.error_flag != 0 && return occbin_univariate_failed(out.error_flag, a, a1, P, P1, v, Fi, Ki)
                regimes_ = out.regime_history
                TT[:, :, 2] = out.T[rv, rv, 1]
                RR[:, :, 2] = out.R[rv, :, 1]
                CC[:, 2] = out.C[rv, 1]
                alphahat, etahat, lik = occbin_kalman_update_univariate!(a, a1, P, P1, data_index, obs, v, Y, H,
                                                                         Q, TT, RR, CC, Ki, Fi, kalman_tol)
            end
        end
    end
    error_flag = out.error_flag
    # options_.occbin.likelihood.max_number_of_iterations, as in MATLAB (not the smoother's)
    if error_flag == 0 && niter > m.options.max_number_of_iterations && regimes_[1] != regimes0[1]
        error_flag = 331
    end
    if error_flag == 0
        ysr = transpose(m.ys[rv])
        a = Matrix(transpose((out.piecewise[1:nk+1, rv] .+ ysr) .- ysr))
        regimes_ = regimes_[1:3]
    else
        lik = Inf
    end
    T = out.T[rv, rv, :]
    R = out.R[rv, :, :]
    C = out.C[rv, :]
    # the same QQ for every forecast step (R of the second period), as MATLAB
    QQ = R[:, :, 2] * occbin_shock_covariance(m, t + 1) * transpose(R[:, :, 2])
    Pk = zeros(mm, mm, nk + 1)
    Pk[:, :, 1] = P[:, :, 2]
    for j in 1:nk
        Pk[:, :, j+1] = T[:, :, j+1] * Pk[:, :, j] * transpose(T[:, :, j+1]) + QQ
    end
    return OccbinUnivariateUpdate(a, a1, Pk, P1, v, Fi, Ki, T, R, C, regimes_, error_flag, lik,
                                  alphahat, etahat, out.T[:, :, 1], out.R[:, :, 1], out.C[:, 1])
end

"""
Output of one call of the univariate smoother (MATLAB: what DsgeSmoother.m returns through
missing_DiffuseKalmanSmootherH3_Z.m, without smoother_redux), in deviations from the steady
state. `error_flag` is 0, or the code of the OccBin update that failed (MATLAB then returns an
empty `alphahat0`); the arrays then hold what MATLAB's early return leaves in them.
"""
struct OccbinSmootherPass
    alphahat::Matrix{Float64}           # mm × T: E(y_t | all data)
    etahat::Matrix{Float64}             # exo × T: shocks, dated as Dynare (e_t moves y_{t-1} to y_t)
    epsilonhat::Matrix{Float64}         # pp × T: Y - Z alphahat (measurement errors)
    ahat::Matrix{Float64}               # mm × T: E(y_t | data up to t)
    aK::Array{Float64, 3}               # nk × mm × (T + nk): entry (k, :, t + k) = E(y_{t+k} | data up to t)
    P::Array{Float64, 3}                # mm × mm × (T + 1): Var(y_t | data up to t - 1)
    V::Array{Float64, 3}                # mm × mm × T: Var(y_t | all data), or empty
    alphahat0::Vector{Float64}          # E(y_0 | all data)
    V0::Matrix{Float64}
    regimes::Vector{OccbinRegime}       # T + 1 regimes found by the OccBin update (empty without update)
    error_flag::Int
    # smoother_redux (empty otherwise): E(y_{t-1} | data up to t), E(e_t | data up to t), and the
    # regime matrices of each period, restricted (TT) and over all endogenous variables (TTfull)
    aalphahat::Matrix{Float64}
    eetahat::Matrix{Float64}
    TT::Array{Float64, 3}
    RR::Array{Float64, 3}
    CC::Matrix{Float64}
    TTfull::Array{Float64, 3}
    RRfull::Array{Float64, 3}
    CCfull::Matrix{Float64}
    d::Int                              # number of diffuse periods (lik_init = 3 with unit roots)
end

"""
    occbin_univariate_smoother(m, Y, data_index, nk, a_initial, Pstar; update, regime_guess,
                               TT, RR, CC, state_uncertainty, kalman_tol)

Ported from the non-diffuse OccBin path of matlab/kalman/missing_DiffuseKalmanSmootherH3_Z.m
(Dynare 7.2): the univariate Kalman filter and smoother with time-varying matrices. With
`update = true` (MATLAB: `first_period_occbin_update = 1`), each period's regime comes from the
OccBin Kalman update (occbin.kalman_update_engine with kalman_update_algo_3.m), starting from the
regime guesses `regime_guess` (or the reference regime); otherwise (`first_period_occbin_update
= Inf`) the regime matrices `TT`, `RR`, `CC` (mm × mm × (T+1), ...) are given. `Y` holds the
observations in deviations from the steady state (NaN where missing), `a_initial` and `Pstar`
the mean and variance of y_0. With `Pinf` (`lik_init = 3`: the diffuse part of that variance), the
first periods are diffuse ([`occbin_diffuse_forward!`](@ref)) and, with `d > 0` of them, the OccBin update starts
in period `d + 2`, as in MATLAB.
"""
function occbin_univariate_smoother(m::OccbinPKFModel, Y::AbstractMatrix, data_index, nk::Int,
                                    a_initial::AbstractVector, Pstar::AbstractMatrix; update::Bool,
                                    regime_guess::Union{Nothing, Vector{OccbinRegime}} = nothing,
                                    TT = nothing, RR = nothing, CC = nothing,
                                    TTfull = nothing, RRfull = nothing, CCfull = nothing, redux::Bool = false,
                                    state_uncertainty::Bool = false, kalman_tol::Float64 = 1e-10,
                                    Pinf::Union{Nothing, AbstractMatrix} = nothing, diffuse_kalman_tol::Float64 = 1e-6)
    pp, smpl = size(Y)
    mm = length(m.rv)
    Z = m.Z
    obs = occbin_observed_states(Z)
    H = diag(m.H)
    Q(t) = occbin_shock_covariance(m, t)
    rr = size(m.Q, 1)
    nk = max(nk, 1)
    base = occbin_base_regime(1)
    a = zeros(mm, smpl)
    a1 = zeros(mm, smpl + 1)
    a[:, 1] = a_initial
    a1[:, 1] = a_initial
    ainit = copy(a1[:, 1])
    aK = zeros(nk, mm, smpl + nk)
    v = zeros(pp, smpl)
    Fi = zeros(pp, smpl)
    Ki = zeros(mm, pp, smpl)
    P = zeros(mm, mm, smpl + 1)
    P1 = zeros(mm, mm, smpl + 1)
    P[:, :, 1] = Pstar
    Pinit = copy(P[:, :, 1])
    alphahat = zeros(mm, smpl)
    etahat = zeros(rr, smpl)
    epsilonhat = zeros(rr, smpl)
    V = state_uncertainty ? zeros(mm, mm, smpl) : zeros(mm, mm, 0)
    T = m.T0
    R = m.R0
    C = zeros(mm)
    n = length(m.ys)
    aalphahat = zeros(mm, redux ? smpl : 0)
    eetahat = zeros(rr, redux ? smpl : 0)
    if update && redux
        # MATLAB's TTT (missing_DiffuseKalmanSmootherH3_Z.m): the base regime, then the
        # first-period matrices of each period's update
        TTfull = repeat(m.DM.decrulea, 1, 1, smpl + 1)
        RRfull = repeat(m.DM.decruleb, 1, 1, smpl + 1)
        CCfull = zeros(n, smpl + 1)
    elseif !redux || TTfull === nothing
        TTfull, RRfull, CCfull = zeros(0, 0, 0), zeros(0, 0, 0), zeros(0, 0)
    end
    if update
        TT = repeat(m.T0, 1, 1, smpl + 1)
        RR = repeat(m.R0, 1, 1, smpl + 1)
        CC = zeros(mm, smpl + 1)
        # MATLAB: check_regimes with binding_indicator = zeros(smpl + 2, 1) (no guess) or
        # [regime_history(1) regime_history] (a guess); unchanged in both cases
        regimes_ = (regime_guess === nothing || isempty(regime_guess)) ? fill(base, smpl + 1) :
                   vcat(regime_guess[1:1], regime_guess)
        length(regimes_) < smpl + 2 && append!(regimes_, fill(base, smpl + 2 - length(regimes_)))
    else
        if size(TT, 3) < smpl + 1
            TT = repeat(m.T0, 1, 1, smpl + 1)
            RR = repeat(m.R0, 1, 1, smpl + 1)
            CC = zeros(mm, smpl + 1)
        end
        regimes_ = OccbinRegime[]
    end
    # the diffuse periods 1 to d, filtered with the matrices given (the reference regime with `update`)
    diffuse = (Pinf === nothing || iszero(Pinf)) ? nothing :
              occbin_diffuse_forward!(m, Pstar, Pinf, Y, data_index, TT, RR, CC, a, a1, v, aK, P, nk, kalman_tol,
                                      diffuse_kalman_tol)
    d = diffuse === nothing ? 0 : diffuse.d
    failed(error_flag) = OccbinSmootherPass(alphahat, etahat, epsilonhat, a, aK, P1, V, Float64[], zeros(0, 0),
                                            OccbinRegime[], error_flag, aalphahat, eetahat, TT, RR, CC,
                                            TTfull, RRfull, CCfull, d)
    first_update = d > 0 ? d + 2 : 1
    for t in d+1:smpl
        a[:, t] = a1[:, t]
        P1[:, :, t] = P[:, :, t]
        di = data_index[t]
        if update && t >= first_update
            if t == 1
                update_t = (regimes0, guess) ->
                    occbin_kalman_update_algo_3(m, a[:, 1], hcat(a[:, 1], a[:, 1]), P[:, :, 1],
                                                cat(P1[:, :, 1], P1[:, :, 1], dims = 3), [Int[], di], obs_window(v, pp, 1),
                                                Fi[:, 1], Ki[:, :, 1], hcat(fill(NaN, pp), Y[:, 1]),
                                                cat(T, TT[:, :, 1], dims = 3), cat(R, RR[:, :, 1], dims = 3),
                                                hcat(zeros(mm), CC[:, 1]), regimes0, nk, kalman_tol;
                                                guess_regime = guess, t = 1)
            else
                update_t = (regimes0, guess) ->
                    occbin_kalman_update_algo_3(m, a[:, t-1], a1[:, t-1:t], P[:, :, t-1], P1[:, :, t-1:t],
                                                data_index[t-1:t], v[:, t-1:t], Fi[:, t-1], Ki[:, :, t-1],
                                                Y[:, t-1:t], TT[:, :, t-1:t], RR[:, :, t-1:t], CC[:, t-1:t],
                                                regimes0, nk, kalman_tol; guess_regime = guess, t = t)
            end
            res, error_flag, _ = occbin_kalman_update_engine_core(update_t, regimes_[t:t+1])
            error_flag != 0 && return failed(error_flag)
            length(regimes_) < t + 2 && push!(regimes_, base)
            regimes_[t:t+2] = res.regimes
            a[:, t] = res.a[:, 1]
            a1[:, t] = res.a1[:, 2]
            a1[:, t+1] = res.a[:, 2]
            v[di, t] = res.v[di, 2]
            Fi[di, t] = res.Fi[di, 2]
            Ki[:, di, t] = res.Ki[:, di, 2]
            TT[:, :, t:t+1] = res.T[:, :, 1:2]
            RR[:, :, t:t+1] = res.R[:, :, 1:2]
            CC[:, t:t+1] = res.C[:, 1:2]
            P[:, :, t] = res.P[:, :, 1]
            P1[:, :, t] = res.P1[:, :, 2]
            P[:, :, t+1] = res.P[:, :, 2]
            aK[1, :, t+1] = a1[:, t+1]
            for jnk in 1:nk
                aK[jnk, :, t+jnk] = res.a[:, 1+jnk]
            end
            if redux
                t > 1 && (aalphahat[:, t-1] = res.alphahat[:, 1])
                eetahat[:, t] = res.etahat[:, 2]
                TTfull[:, :, t] = res.Tfull
                RRfull[:, :, t] = res.Rfull
                CCfull[:, t] = res.Cfull
            end
        else
            if t == 1
                QQ = RR[:, :, t] * Q(t) * transpose(RR[:, :, t])
                T = TT[:, :, t]
                C = CC[:, t]
                a1[:, t] = T * a[:, t] + C                   # (6.14) in DK (2012)
                a[:, t] = a1[:, t]
                P[:, :, t] = T * P[:, :, t] * T' + QQ
                P1[:, :, t] = P[:, :, t]
            end
            for i in di
                j = obs[i]
                v[i, t] = Y[i, t] - a[j, t]
                Fi[i, t] = P[j, j, t] + H[i]
                Ki[:, i, t] = P[:, j, t]
                if Fi[i, t] > kalman_tol
                    k = Ki[:, i, t]
                    a[:, t] = a[:, t] + k * v[i, t] / Fi[i, t]
                    P[:, :, t] = P[:, :, t] - k * k' / Fi[i, t]
                    P[:, :, t] = (P[:, :, t] + P[:, :, t]') / 2
                end
            end
            if redux
                # the smoother recursions from t back to t - 1 (H3_Z, smoother_redux)
                rj = zeros(mm)
                for st in t:-1:max(d + 1, t - 1)
                    for i in reverse(data_index[st])
                        if Fi[i, st] > kalman_tol
                            Zi = Z[i, :]
                            Li = I - Ki[:, i, st] * transpose(Zi) / Fi[i, st]
                            rj = Zi / Fi[i, st] * v[i, st] + transpose(Li) * rj
                        end
                    end
                    if st == t - 1
                        aalphahat[:, st] = a1[:, st] + P1[:, :, st] * rj
                    else
                        T = TT[:, :, st]
                        eetahat[:, st] = Q(st) * transpose(RR[:, :, st]) * rj
                    end
                    rj = transpose(T) * rj
                end
            end
            QQ = RR[:, :, t+1] * Q(t + 1) * transpose(RR[:, :, t+1])
            T = TT[:, :, t+1]
            C = CC[:, t+1]
            a1[:, t+1] = T * a[:, t] + C
            P[:, :, t+1] = T * P[:, :, t] * T' + QQ
            P[:, :, t+1] = (P[:, :, t+1] + P[:, :, t+1]') / 2
            aK[1, :, t+1] = a1[:, t+1]
            # MATLAB computes the 2..nk step forecasts here with OccBin simulations
            # (first_period_occbin_update = Inf), but DSGE_smoother.m discards them: the k-step
            # ahead filtered variables come from the realtime pass. Linear forecasts are kept
            # instead; they are not part of any result.
            for jnk in 2:nk
                aK[jnk, :, t+jnk] = T * aK[jnk-1, :, t+jnk-1]
            end
        end
    end
    P1[:, :, smpl+1] = P[:, :, smpl+1]
    regimes = update ? regimes_[1:smpl+1] : OccbinRegime[]
    # backward pass
    ri = zeros(mm)
    Ni = zeros(mm, mm)
    for t in smpl:-1:d+1
        for i in reverse(data_index[t])
            if Fi[i, t] > kalman_tol
                Zi = Z[i, :]
                Li = I - Ki[:, i, t] * transpose(Zi) / Fi[i, t]
                ri = Zi / Fi[i, t] * v[i, t] + transpose(Li) * ri          # DK (2012), 6.15
                if state_uncertainty
                    Ni = Zi / Fi[i, t] * transpose(Zi) + transpose(Li) * Ni * Li   # KD (2000), eq. (23)
                end
            end
        end
        alphahat[:, t] = a1[:, t] + P1[:, :, t] * ri
        T = TT[:, :, t]
        etahat[:, t] = Q(t) * transpose(RR[:, :, t]) * ri
        ri = transpose(T) * ri
        if state_uncertainty
            V[:, :, t] = P1[:, :, t] - P1[:, :, t] * Ni * P1[:, :, t]       # KD (2000), eq. (7)
            Ni = transpose(T) * Ni * T
        end
    end
    if d == 0
        # smoothed state in period 0
        alphahat0 = ainit + Pinit * ri
        V0 = state_uncertainty ? Pinit - Pinit * Ni * Pinit : zeros(0, 0)
    else
        alphahat0, V0 = occbin_diffuse_backward!(m, diffuse, ri, Ni, ainit, data_index, TT, RR, a1, v, alphahat, etahat, V,
                                                 state_uncertainty, kalman_tol, diffuse_kalman_tol)
    end
    epsilonhat = Y - Z * alphahat
    return OccbinSmootherPass(alphahat, etahat, epsilonhat, a, aK, P1, V, alphahat0, V0, regimes, 0,
                              aalphahat, eetahat, TT, RR, CC, TTfull, RRfull, CCfull, d)
end

# the window (0, 1) of v at t = 1: MATLAB's v0, with v0(:, 2) = v(:, 1)
obs_window(v, pp, t) = hcat(zeros(pp), v[:, t])

# occbin.check_regimes as DSGE_smoother.m calls it (an empty binding_indicator and 3-D matrices):
# it changes nothing, except that an empty regime history becomes the reference regime alone
occbin_smoother_check_regimes(history::Vector{OccbinRegime}) =
    isempty(history) ? [occbin_base_regime(1)] : history

# a row of MATLAB's regime_history0 (regime_history0(iter, :) = regime_history): a single regime
# is repeated over the row (MATLAB's scalar expansion)
occbin_history_row(history::Vector{OccbinRegime}, width::Int) =
    length(history) == 1 && width > 1 ? fill(history[1], width) : copy(history)

"""
    occbin_smoother_simulate(m, sim, etahat, alphahat0)

The OccBin simulation of DSGE_smoother.m given the smoothed shocks `etahat` (exo × T) and the
smoothed initial state `alphahat0`: T + 1 shock periods (the last one without shocks), with the
options `sim` (the regime guess included). Returns the solver output.
"""
function occbin_smoother_simulate(m::OccbinPKFModel, sim::OccbinSimulOptions, etahat::AbstractMatrix,
                                  alphahat0::AbstractVector)
    opts = deepcopy(sim)
    opts.SHOCKS = vcat(Matrix(transpose(etahat)), zeros(1, size(etahat, 1)))
    if length(alphahat0) == length(m.ys)
        endo_init = collect(alphahat0)
    else
        endo_init = zeros(length(m.ys))
        endo_init[m.rv] = alphahat0
    end
    opts.endo_init = endo_init
    return occbin_pkf_solve(m, opts)
end

# the regime matrices of a simulation, restricted to the state vector (MATLAB: ss.T(order_var,
# order_var, :), ...); empty after a failed simulation
occbin_simulation_matrices(m::OccbinPKFModel, out) =
    isempty(out.T) ? (zeros(length(m.rv), length(m.rv), 0), zeros(length(m.rv), size(m.R0, 2), 0), zeros(length(m.rv), 0)) :
    (out.T[m.rv, m.rv, :], out.R[m.rv, :, :], out.C[m.rv, :])

"""
    occbin_smoother_setup(context, observations; options = OccbinSmootherOptions())

The state space of the OccBin smoother at the current parameters of `context` (all endogenous
variables in declaration order; the model is solved), the observations in deviations from the
steady state (NaN where missing), the observed variables of each period and the initial
variance of the state, `P0` and, with `lik_init = 3`, its diffuse part `Pinf` (otherwise `nothing`), for the `lik_init`
of `context.work.likelihood` (DsgeSmoother.m, section 3). Raises an `OccbinUnsupportedError` for what the smoother
doesn't support.
"""
function occbin_smoother_setup(context::Context, observations::AbstractMatrix;
                               options::OccbinSmootherOptions = OccbinSmootherOptions(), redux::Bool = false)
    setup = context.work.occbin
    length(setup.constraints) == 1 ||
        throw(OccbinUnsupportedError("OccBin smoother: only one constraint is supported yet"))
    context.modfileinfo.has_trends &&
        throw(OccbinUnsupportedError("OccBin smoother: models with trends are not supported yet"))
    options.first_period_occbin_update == 1 ||
        throw(OccbinUnsupportedError("OccBin smoother: first_period_occbin_update other than 1 is not supported yet"))
    results = context.results.model_results[1]
    # exogenous steady state as set by initval/endval (MATLAB's +occbin/DSGE_smoother.m passes oo_.exo_steady_state)
    # smoother_redux: the restricted state vector of the likelihood (observed and lagged variables)
    m = OccbinPKFModel(context; all_endogenous = !redux, nobs = size(observations, 2))
    lik_init = context.work.likelihood.lik_init
    lik_init in 1:5 || throw(OccbinUnsupportedError("OccBin smoother: lik_init = $lik_init is not supported yet"))
    lik_init != 1 || count(results.linearrationalexpectations.stationary_variables) == context.models[1].endogenous_nbr ||
        throw(OccbinUnsupportedError("OccBin smoother: a model with unit roots needs the diffuse filter (estimation with diffuse_filter)"))
    isdiag(m.H) ||
        throw(OccbinUnsupportedError("OccBin smoother: correlated measurement errors are not supported yet"))
    # the solver options of the smoother (DSGE_smoother.m, opts_simul); the OccBin Kalman update
    # uses them too (occbin_options.opts_simul)
    m.simul.curb_retrench = options.curb_retrench
    m.simul.maxit = options.maxit
    m.simul.periods = options.periods
    m.simul.check_ahead_periods = options.check_ahead_periods
    m.simul.max_check_ahead_periods = options.max_check_ahead_periods
    m.simul.periodic_solution = options.periodic_solution
    m.simul.piecewise_only = true
    m.simul.init_regime = OccbinRegime[]
    mm = length(m.rv)
    nexo = size(m.R0, 2)
    ys = m.ys
    obs_ids = m.rv[occbin_observed_states(m.Z)]
    Y = Float64.(coalesce.(observations, NaN)) .- ys[obs_ids]
    gend = size(Y, 2)
    data_index = [findall(!ismissing, view(observations, :, t)) for t in 1:gend]
    Pinf = nothing
    if lik_init == 1
        P0 = Matrix(results.linearrationalexpectations.endogenous_variance[m.rv, m.rv])
        P0 = tril(P0) + transpose(tril(P0, -1))
    elseif lik_init == 2
        P0 = Matrix{Float64}(context.work.likelihood.harvey_scale_factor * I, mm, mm)
    elseif lik_init in (4, 5)
        P0 = smoother_initial_variance(context, m.T0, m.R0, m.Q, m.Z, m.H)
    else
        P0, Pinf = occbin_diffuse_variances(context, m; restricted = redux)
    end
    return (m = m, Y = Y, data_index = data_index, P0 = P0, Pinf = Pinf)
end

"""
    occbin_dsge_smoother(context, observations, varobs; filter_step_ahead = Int[],
                         state_uncertainty = false, options = OccbinSmootherOptions())

The OccBin smoother (piecewise Kalman smoother) at the current parameters of `context`.
Ported from matlab/+occbin/DSGE_smoother.m (Dynare 7.2):

1. the linear smoother (`oo_.occbin.linear_smoother`);
2. the realtime pass: the univariate smoother whose regimes come, period by period, from the
   OccBin Kalman update (as the PKF likelihood);
3. an OccBin simulation from the smoothed initial state with the smoothed shocks, which gives
   a regime history (the realtime one is the guess);
4. if that history differs from the realtime one, the conditional smoother (the initial state
   set to the smoothed one, no initial variance), then iterations: smoother with the simulated
   regimes, new simulation, until the regimes no longer change, cycle, or
   `max_number_of_iterations` is reached; the realtime results are the fallback.

The updated variables and the k-step ahead forecasts always come from the realtime pass, as in
MATLAB. With a dictionary `trace`, the passes of the smoother (`OccbinSmootherPass`) are stored
in it, under MATLAB's stage names: "realtime", "conditional", "iter2", "iter3", ... Returns
`(smoother, occbin)`: a `SmootherResults` (`nothing` when `error_flag != 0`,
MATLAB then stores no results) and an `OccbinSmootherResults`.
"""
function occbin_dsge_smoother(context::Context, observations::AbstractMatrix, varobs;
                              filter_step_ahead = Int[], state_uncertainty::Bool = false,
                              options::OccbinSmootherOptions = OccbinSmootherOptions(),
                              trace::Union{Nothing, AbstractDict} = nothing, redux::Bool = false,
                              initial_levels::Union{Nothing, AbstractVector} = nothing,
                              kalman_algo::Int = context.work.likelihood.kalman_algo)
    (; m, Y, data_index, P0, Pinf) = occbin_smoother_setup(context, observations; options = options, redux = redux)
    mm = length(m.rv)
    nexo = size(m.R0, 2)
    ys = m.ys
    gend = size(Y, 2)
    steps = collect(Int, filter_step_ahead)
    nk = isempty(steps) ? 1 : maximum(steps)
    results = context.results.model_results[1]
    base = occbin_base_regime(1)
    n = length(ys)
    # initial_levels (prior_posterior_statistics_core.m with smoothed_state_uncertainty: MATLAB's
    # M_.endo_initial_state with lik_init = 2 and Harvey_scale_factor = 0): the state starts at
    # these levels (state variables only; set_Kalman_starting_values.m) with zero variance, and
    # there is no conditional smoother
    a_init = zeros(mm)
    if initial_levels !== nothing
        for i in context.models[1].i_bkwrd_b
            a_init[findfirst(==(i), m.rv)] = initial_levels[i] - ys[i]
        end
        P0 = zeros(mm, mm)
        Pinf = nothing
    end
    smooth(; kwargs...) = occbin_univariate_smoother(m, Y, data_index, nk, a_init, P0;
                                                     state_uncertainty = state_uncertainty, redux = redux,
                                                     kalman_tol = options.kalman_tol, Pinf = Pinf,
                                                     diffuse_kalman_tol = context.work.likelihood.diffuse_kalman_tol, kwargs...)
    # a pass's results over all endogenous variables (declaration order): with smoother_redux, the
    # reconstruction of DsgeSmoother.m (the k-step forecasts only for the realtime pass, the only
    # ones DSGE_smoother.m keeps); a failed pass is left as MATLAB's early return leaves it
    function full(p; TTf = p.TTfull, RRf = p.RRfull, CCf = p.CCfull, aK_regimes = nothing)
        if !redux
            return (alphahat = p.alphahat, alphahat0 = p.alphahat0, ahat = p.ahat, aK = p.aK, V = p.V, V0 = p.V0,
                    etahat = p.etahat, epsilonhat = p.epsilonhat)
        elseif p.error_flag != 0
            W = zeros(n, size(p.alphahat, 2))
            U = zeros(n, size(p.ahat, 2))
            U[m.rv, :] = p.ahat
            K = zeros(size(p.aK, 1), n, size(p.aK, 3))
            K[:, m.rv, :] = p.aK
            return (alphahat = W, alphahat0 = Float64[], ahat = U, aK = K, V = zeros(n, n, size(p.V, 3)),
                    V0 = zeros(0, 0), etahat = p.etahat, epsilonhat = p.epsilonhat)
        end
        return occbin_redux_reconstruct(m, p, TTf, RRf, CCf; aK_regimes = aK_regimes, nk = nk, options = options)
    end
    simulation_full(out) = isempty(out.T) ? (zeros(n, n, 0), zeros(n, nexo, 0), zeros(n, 0)) : (out.T, out.R, out.C)

    # 1. linear smoother (lines 67-95; with smoother_redux, DsgeSmoother.m's redux branch)
    linear_smoother() = context.work.likelihood.lik_init == 3 ? occbin_linear_smoother_diffuse() : linear_smoother_1()
    linear_smoother_1(algo = kalman_algo) = redux ?
        dsge_smoother_redux(context, observations, varobs; filter_step_ahead = steps, state_uncertainty = state_uncertainty,
                            kalman_algo = algo) :
        dsge_smoother(context, observations, varobs; filter_step_ahead = steps, state_uncertainty = state_uncertainty,
                      kalman_algo = algo)
    function occbin_linear_smoother_diffuse()
        # lik_init = 3: the diffuse smoother; for a stationary model Pinf = 0 and the rest of the variance is the
        # unconditional variance, so it is the smoother of lik_init = 1 (up to rounding)
        # (without the state uncertainty and, with smoother_redux, of the full state vector: the same values)
        iszero(Pinf) || return diffuse_estimation_smoother(context, observations; filter_step_ahead = steps)[1]
        return with_stationary_initial_variance(context) do
            smoother_solve!(context)
            linear_smoother_1(kalman_algo == 4 ? 2 : 0)
        end
    end
    initial_levels === nothing || !options.linear_smoother ||
        throw(OccbinUnsupportedError("OccBin smoother: the linear smoother from a given initial state (lik_init = 2) is not supported yet"))
    linear = options.linear_smoother ? linear_smoother() : nothing

    # 2. realtime pass (lines 133-169)
    rt = smooth(update = true)
    trace === nothing || (trace["realtime"] = rt)
    realtime_ok = rt.error_flag == 0
    rtf = full(rt; aK_regimes = realtime_ok ? rt.regimes : nothing)
    alphahat, etahat, epsilonhat, V, V0 = rtf.alphahat, rtf.etahat, rtf.epsilonhat, rtf.V, rtf.V0
    alphahat0 = rtf.alphahat0
    if realtime_ok
        regime_history = rt.regimes
    else
        # the linear smoother's shocks and initial state
        initial_levels === nothing ||
            throw(OccbinUnsupportedError("OccBin smoother: the realtime pass failed from a given initial state, and the linear smoother that MATLAB then uses (lik_init = 2) is not supported yet"))
        linear === nothing && (linear = linear_smoother())
        any(isnan, linear.initial_state) &&
            throw(OccbinUnsupportedError("OccBin smoother: the realtime pass failed, and the linear smoother has no state in period 0"))
        etahat = Matrix(transpose(linear.smoothed_shocks))
        alphahat0 = linear.initial_state .- ys
        V0 = zeros(0, 0)    # MATLAB: oo_.occbin.linear_smoother.state_uncertainty0 (not kept)
        regime_history = fill(base, size(alphahat, 2) + 1)
    end
    realtime_regime_history = copy(regime_history)
    # the updated variables and k-step ahead forecasts are the realtime pass's (ahat0, aKK)
    ahat0 = rtf.ahat
    aKK = rtf.aK
    regime_history0 = [copy(regime_history)]

    # 3. first simulation (lines 183-219)
    sim = deepcopy(m.simul)
    sim.exo_pos = collect(1:nexo)
    sim.init_regime = copy(regime_history)   # the realtime regimes as guess, in every simulation
    sim.periods = gend + 1
    out = occbin_smoother_simulate(m, sim, etahat, alphahat0)
    error_flag = 0
    last_simulation_converged = true
    if out.error_flag != 0
        last_simulation_converged = false
        error_flag = 321
        simulated = regime_history
    else
        # error 322 (first_period_binding_regime_allowed) can't happen: that option is 1
        simulated = out.regime_history
    end
    TT, RR, CC = occbin_simulation_matrices(m, out)
    TTf, RRf, CCf = simulation_full(out)
    regime_history = occbin_smoother_check_regimes(simulated)
    width = length(regime_history0[1])
    is_changed = regime_history0[1] != regime_history
    iter = 1
    is_periodic = false
    is_changed_start = false
    sto_TT, sto_RR, sto_CC = TT, RR, CC
    conditional_converged = false
    realtime_converged = !(is_changed || error_flag != 0)
    sto_realtime = realtime_ok ?
        (alphahat = alphahat, etahat = etahat, epsilonhat = epsilonhat, V = V, alphahat0 = alphahat0, V0 = V0,
         regime_history = copy(regime_history)) : nothing

    # 4. conditional smoother (lines 266-339): lik_init = 2, Harvey_scale_factor = 0, the initial
    # state set to the smoothed one (states only)
    # (not with lik_init = 2 and Harvey_scale_factor = 0, i.e. a given initial state)
    if !realtime_converged && initial_levels === nothing
        options.debug && println("OccBin: try conditional smoother iteration.")
        states = context.models[1].i_bkwrd_b
        a_initial = zeros(mm)
        level = alphahat0 .+ ys
        for i in states
            k = findfirst(==(i), m.rv)
            a_initial[k] = level[i] - ys[i]
        end
        c = occbin_univariate_smoother(m, Y, data_index, nk, a_initial, zeros(mm, mm); update = true,
                                       regime_guess = regime_history, state_uncertainty = state_uncertainty,
                                       redux = redux, kalman_tol = options.kalman_tol)
        cf = full(c)
        trace === nothing || (trace["conditional"] = c)
        # MATLAB tests DsgeSmoother's info (always 0 here), not a failed OccBin update: then it
        # goes on with the arrays of the early return and an empty regime history
        regime_history = c.regimes
        out0 = out
        out = occbin_smoother_simulate(m, sim, c.etahat, alphahat0)   # MATLAB: the realtime alphahat0
        error_flag = 0
        if out.error_flag != 0
            error_flag = 321
            out = out0
            simulated = regime_history
        elseif isempty(regime_history)
            # a failed OccBin update leaves MATLAB's regime_history = [], and its test of
            # first_period_binding_regime_allowed, isequal(out.regime_history(1:0), regime_history(1:0)), then compares an
            # empty structure with an empty matrix: error 322, and the regimes of the simulation are dropped
            error_flag = 322
            simulated = regime_history
        else
            simulated = out.regime_history
        end
        cTT, cRR, cCC = occbin_simulation_matrices(m, out)
        cTTf, cRRf, cCCf = simulation_full(out)
        # after a failed simulation, the regimes of the conditional smoother: empty when its
        # OccBin update failed, which check_regimes turns into the reference regime alone
        regime_history = occbin_smoother_check_regimes(simulated)
        is_changed = c.regimes != regime_history
        if !(is_changed || error_flag != 0)
            conditional_converged = true
            TT, RR, CC = cTT, cRR, cCC
            TTf, RRf, CCf = cTTf, cRRf, cCCf
            # state uncertainty consistent with the regimes of the conditional smoother
            p = smooth(update = false, TT = TT, RR = RR, CC = CC)
            pf = full(p; TTf = TTf, RRf = RRf, CCf = CCf)
            V, V0 = pf.V, pf.V0
            alphahat, etahat, epsilonhat, alphahat0 = cf.alphahat, cf.etahat, cf.epsilonhat, cf.alphahat0
        else
            options.debug && println("OccBin: conditional smoother did not converge.")
        end
    end

    # 5. iterations (lines 342-509)
    while is_changed && options.max_number_of_iterations > iter && !is_periodic && last_simulation_converged
        if iter == 1
            realtime_ok && (regime_history = copy(sto_realtime.regime_history))
            error_flag = 0
        end
        iter += 1
        options.debug && println("OccBin smoother iteration $iter.")
        p = smooth(update = false, TT = TT, RR = RR, CC = CC)
        trace === nothing || (trace["iter$iter"] = p)
        pf = full(p; TTf = TTf, RRf = RRf, CCf = CCf)
        alphahat, etahat, epsilonhat, V, alphahat0, V0 = pf.alphahat, pf.etahat, pf.epsilonhat, pf.V, pf.alphahat0, pf.V0
        push!(regime_history0, occbin_history_row(regime_history, width))
        sto_TT, sto_RR, sto_CC = TT, RR, CC
        out = occbin_smoother_simulate(m, sim, etahat, alphahat0)
        if out.error_flag != 0
            options.debug && println("OccBin smoother: simulation within smoother did not converge.")
            error_flag = 321
            break
        end
        regime_history = occbin_smoother_check_regimes(out.regime_history)
        TT, RR, CC = occbin_simulation_matrices(m, out)
        TTf, RRf, CCf = simulation_full(out)
        is_changed = regime_history0[iter] != regime_history
        last_row = regime_history0[end]
        is_changed_regime = any(last_row[k].regime != regime_history[k].regime for k in eachindex(last_row))
        is_changed_start = any(last_row[k].regimestart != regime_history[k].regimestart for k in eachindex(last_row))
        options.fast && (is_changed = is_changed_regime)
        # a regime history already seen in an earlier iteration: the iterations cycle
        is_periodic = is_changed && any(regime_history0[k] == regime_history for k in 1:iter-1)
    end
    push!(regime_history0, occbin_history_row(regime_history, width))
    final_regime_history = regime_history0[end]

    # 6. flags and fallback (lines 517-574)
    smoother_converged = false
    warning_flag = 0
    if ((options.max_number_of_iterations == iter || !last_simulation_converged) && is_changed) || is_periodic ||
       error_flag != 0
        options.debug && println("occbin.DSGE_smoother: smoother did not converge.")
        if is_periodic
            smoother_converged = true
            error_flag = 0
            warning_flag = 321
        elseif !realtime_ok
            error_flag = 322
        end
    else
        smoother_converged = true
        error_flag = 0
        if !conditional_converged && !realtime_converged
            warning_flag = 320
        elseif options.fast && is_changed_start
            warning_flag = 323
        end
    end
    if realtime_ok && !conditional_converged && !realtime_converged && !smoother_converged
        # results consistent with the realtime regimes (MATLAB also reruns the simulation with
        # maxit = 1 for oo_.occbin.smoother.simul, which Dynare.jl doesn't store)
        warning_flag = 322
        error_flag = 0
        final_regime_history = realtime_regime_history
        is_changed = false
        alphahat, etahat, epsilonhat = sto_realtime.alphahat, sto_realtime.etahat, sto_realtime.epsilonhat
        V, alphahat0, V0 = sto_realtime.V, sto_realtime.alphahat0, sto_realtime.V0
    end
    if (!is_changed || is_periodic || (options.debug && iter > 1)) && error_flag == 0 && is_changed
        # regimes consistent with the last smoother run (lines 578-585)
        final_regime_history = regime_history0[end-1]
    end

    # DSGE_smoother.m line 577: when MATLAB stores oo_.occbin.smoother.etahat, ... and draws the plots
    stored = (!is_changed || is_periodic || (options.debug && iter > 1)) && error_flag == 0
    occbin = OccbinSmootherResults(final_regime_history, realtime_regime_history, regime_history0, error_flag,
                                   warning_flag, linear,
                                   state_uncertainty && !isempty(V0) ? Matrix(V0) : nothing, stored)
    error_flag != 0 && return nothing, occbin
    # store_smoother_results.m: levels, declaration order (every array is over all endogenous
    # variables here: the state of the full smoother, or reconstructed with smoother_redux)
    yst = transpose(ys)
    kstep = isempty(steps) ? zeros(0, n, 0) : aKK[steps, :, :] .+ reshape(ys, 1, n, 1)
    smoother = SmootherResults(
        String.(get_endogenous(context.symboltable)),
        String.(get_exogenous(context.symboltable)),
        String.(varobs),
        transpose(alphahat) .+ yst,
        transpose(ahat0) .+ yst,
        transpose(aKK[1, :, 2:(gend + 1)]) .+ yst,
        steps,
        kstep,
        Matrix(transpose(etahat)),
        Matrix(transpose(epsilonhat)),
        state_uncertainty ? Array(V) : nothing,
        alphahat0 .+ ys,
    )
    return smoother, occbin
end

function occbin_to_declaration(m::OccbinPKFModel, V::AbstractArray)
    n = length(m.ys)
    if ndims(V) == 2
        W = zeros(n, n)
        W[m.rv, m.rv] = V
    else
        W = zeros(n, n, size(V, 3))
        W[m.rv, m.rv, :] = V
    end
    return W
end

"""
    occbin_ivf_smoother(θ, context, observations, varobs)

The OccBin smoother by the inversion filter (`occbin_setup(smoother_inversion_filter)`) at the
estimated parameters `θ`. Ported from the `options_.occbin.smoother.inversion_filter`
branch of matlab/estimation/dynare_estimation_1.m and
matlab/kalman/save_display_classical_smoother_results.m, with matlab/+occbin/IVF_posterior.m and
IVF_core.m (Dynare 7.2): the smoothed variables are the states of the inversion filter and the
smoothed shocks its filtered shocks (zero for the shocks with no variance).

MATLAB stores only what the filter gives (store_smoother_results.m with `options_.nk` unset):
- `updated_variables` is all NaN (MATLAB: `atT*nan` plus the steady state);
- no filtered or k-step ahead variables (`filtered_variables` is 0 × n, `filter_step_ahead` empty,
  `filtered_variables_k_step_ahead` 0 × n × 0), no state uncertainty (`nothing`), no smoothed
  measurement errors (T × 0) and no initial state (empty `initial_state`).

When the filter fails with MATLAB's codes 303, 304 or 306 (and the other codes of Dynare.jl's
IVF, 310 to 313, which MATLAB reports as 303 there), no results: `nothing`. Returns
`(smoother, occbin)`, `occbin` holding the regime history of each period
(`oo_.occbin.smoother.regime_history`) and, in `error_flag`, the filter's error code.
"""
function occbin_ivf_smoother(θ, context::Context, observations::AbstractMatrix, varobs)
    _, t = occbin_ivf_loglikelihood(θ, context, observations; trace = true)
    occbin = OccbinSmootherResults(t.regimes, OccbinRegime[], Vector{OccbinRegime}[], t.error_code, 0, nothing, nothing)
    # MATLAB (dynare_estimation_1.m): no results for 303, 304 and 306; with 301 or 302 (infinite
    # or NaN likelihood), and with 300 (a complex one, an indefinite Sigma_e), IVF_posterior has the states
    # and shocks, which are stored
    t.error_code in (0, 301, 302) || (t.error_code == 300 && !isempty(t.shocks)) || return nothing, occbin
    model = context.models[1]
    ys = context.results.model_results[1].trends.endogenous_steady_state
    n = model.endogenous_nbr
    gend = size(observations, 2)
    innov = zeros(model.exogenous_nbr, gend)
    innov[findall(!iszero, diag(model.Sigma_e)), :] = t.shocks
    atT = t.states
    smoother = SmootherResults(
        String.(get_endogenous(context.symboltable)),
        String.(get_exogenous(context.symboltable)),
        String.(varobs),
        transpose(atT) .+ transpose(ys),
        fill(NaN, gend, n),
        zeros(0, n),
        Int[],
        zeros(0, n, 0),
        Matrix(transpose(innov)),
        zeros(gend, 0),
        nothing,
        Float64[],
    )
    return smoother, occbin
end

"""
    occbin_redux_reconstruct(m, p, TTfull, RRfull, CCfull; aK_regimes = nothing, nk = 1, options)

The results of a pass of the OccBin smoother with `smoother_redux` over all endogenous variables.
Ported from the `options_.occbin.smoother.status` branch of matlab/kalman/DsgeSmoother.m
(Dynare 7.2, lines ~442 to 685): the smoother ran on the restricted state vector `m.rv`; in each
period k, with the regime's full matrices `A = TTfull[:, :, k]`, `B`, `C`, the other variables are
`AS α_k + BS e_k + CS` (`AS = A[o, rv] pinv(A[rv, rv])`, `BS = B[o, :] - AS B[rv, :]`,
`CS = C[o] - AS C[rv]`), or `A[o, rv] α_{k-1} + B[o, :] e_k + C[o]` for those that `AS` doesn't
reproduce (`|AS A[rv, rv] - A[o, rv]| > 1e-12`); updated variables likewise (from period 2 for the
latter, as MATLAB). The k-step forecasts (`aK_regimes` given: the realtime pass) come from one
solver call per period from the updated state with the period's regime moved one period ahead
(`maxit = 1`). As in MATLAB, the state uncertainty is only that of the restricted block (zero
elsewhere), and the initial state of the other variables is their steady state.
"""
function occbin_redux_reconstruct(m::OccbinPKFModel, p::OccbinSmootherPass, TTfull, RRfull, CCfull;
                                  aK_regimes = nothing, nk::Int = 1, options::OccbinSmootherOptions = OccbinSmootherOptions())
    n = length(m.ys)
    rv = m.rv
    mm = length(rv)
    o = setdiff(1:n, rv)
    gend = size(p.alphahat, 2)
    alpha = zeros(n, gend + 1)
    alpha[rv, 1] = p.alphahat0
    alpha[rv, 2:end] = p.alphahat
    upd = zeros(n, gend)
    upd[rv, :] = p.ahat
    for k in 1:gend
        A = TTfull[:, :, k]
        B = RRfull[:, :, k]
        C = CCfull[:, k]
        Tstar = A[o, rv]
        Rstar = B[o, :]
        Cstar = C[o]
        Tk = A[rv, rv]
        AS = Tstar * pinv(Tk)
        BS = Rstar - AS * B[rv, :]
        CS = Cstar - AS * C[rv]
        ilagged = [any(abs.(AS[i, :]' * Tk .- Tstar[i, :]') .> 1e-12) for i in eachindex(o)]
        nl = .!ilagged
        alpha[o[nl], k+1] = AS[nl, :] * p.alphahat[:, k] + BS[nl, :] * p.etahat[:, k] + CS[nl]
        if any(ilagged)
            prev = k > 1 ? p.alphahat[:, k-1] : p.alphahat0
            alpha[o[ilagged], k+1] = Tstar[ilagged, :] * prev + Rstar[ilagged, :] * p.etahat[:, k] + Cstar[ilagged]
        end
        upd[o[nl], k] = AS[nl, :] * p.ahat[:, k] + BS[nl, :] * p.eetahat[:, k] + CS[nl]
        if any(ilagged) && k > p.d + 1
            upd[o[ilagged], k] = Tstar[ilagged, :] * p.aalphahat[:, k-1] + Rstar[ilagged, :] * p.eetahat[:, k] + Cstar[ilagged]
        end
    end
    V = zeros(n, n, size(p.V, 3))
    V[rv, rv, :] = p.V
    V0 = isempty(p.V0) ? zeros(0, 0) : (W = zeros(n, n); W[rv, rv] = p.V0; W)
    aK = zeros(nk, n, gend + nk)
    if aK_regimes !== nothing
        sim = deepcopy(m.simul)
        sim.SHOCKS = zeros(nk, size(m.R0, 2))
        sim.exo_pos = collect(1:size(m.R0, 2))
        sim.maxit = 1
        for k in 2:gend+1
            endo_init = zeros(n)
            endo_init[rv] = p.ahat[:, k-1]
            sim.endo_init = endo_init
            this = aK_regimes[k-1]
            b = occbin_backward_map_regime(this.regime[1], this.regimestart[1])
            r, rs, _ = occbin_map_regime(b[2:end])
            sim.init_regime = [OccbinRegime([r], [rs])]
            out = occbin_pkf_solve(m, sim)
            # MATLAB retries with the same regime and then stops with error 327
            out.error_flag == 0 ||
                throw(OccbinUnsupportedError("OccBin smoother (smoother_redux): the k-step ahead simulation failed in period $(k - 1) (MATLAB's error 327)"))
            for j in 1:nk
                aK[j, :, k+j-1] = (out.piecewise[j, :] .+ m.ys) .- m.ys
            end
        end
    end
    return (alphahat = alpha[:, 2:end], alphahat0 = alpha[:, 1], ahat = upd, aK = aK, V = V, V0 = V0,
            etahat = p.etahat, epsilonhat = p.epsilonhat)
end
