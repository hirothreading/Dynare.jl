# OccBin piecewise Kalman filter (PKF) likelihood. Ported from Dynare 7.2 (Dynare Team, GPL-3+):
# estimation/dsge_likelihood.m (its OccBin set-up; lik_init 2 and 3: diffuse.jl), the OccBin branch of
# kalman/likelihood/missing_observations_kalman_filter.m, +occbin/kalman_update_engine.m
# (multivariate), +occbin/kalman_update_algo_1.m with its local function occbin_kalman_update0,
# and the regime-only and base-regime paths of +occbin/check_regimes.m and +occbin/dynare_resolve.m.
#
# Ported for one constraint: the brute-force regime guesses of kalman_update_engine.m (run when
# an update attempt fails) with the guess_regime path of kalman_update_algo_1.m and the
# matrix path of check_regimes.m; the periodic-solution fix of kalman_update_algo_1.m
# (filter.periodic_solution, MATLAB's default; test/parity/occbin_pkf_me reaches it); measurement
# errors (test/parity/occbin_pkf_me); missing observations (test/parity/occbin_pkf_missing). Not
# ported (they raise an error): relaxation (filter_use_relaxation), the loss-function regime guess,
# particles. Not supported either: two constraints, lik_init 4 and 5, heteroskedastic shocks. See
# test/parity/occbin_nkm/README.md for which branches MATLAB reaches on the parity model.

"""
Raised by the OccBin filter for a case it doesn't handle: an unported branch, or one where MATLAB
Dynare stops with an error too. Unlike other errors in the likelihood, the posterior density
doesn't turn it into a log density of -Inf, so that estimation stops instead of silently
rejecting the draw.
"""
struct OccbinUnsupportedError <: Exception
    msg::String
end
Base.showerror(io::IO, e::OccbinUnsupportedError) = print(io, e.msg)

"Options of the OccBin likelihood (`options_.occbin.likelihood`, matlab/+occbin/set_default_options.m)."
Base.@kwdef struct OccbinLikelihoodOptions
    periods::Int = 3
    check_ahead_periods::Int = 200
    maxit::Int = 30
    max_number_of_iterations::Int = 10
end

"The linear state space and OccBin regime matrices of one parameter vector."
struct OccbinPKFModel
    DM::OccbinDM
    difference::Any
    params::Vector{Float64}
    ys::Vector{Float64}
    rv::Vector{Int}          # restricted state vector: declaration indices (observed, then states)
    T0::Matrix{Float64}      # reference-regime transition and shock matrices, restricted
    R0::Matrix{Float64}
    Q::Matrix{Float64}
    H::Matrix{Float64}
    Z::Matrix{Float64}
    simul::OccbinSimulOptions
    options::OccbinLikelihoodOptions
end

# minus twice the log density of a period, less a constant: complex where det(F) < 0 (an indefinite
# forecast error variance), as MATLAB's log(det(F)) (kalman_update_algo_1.m); the likelihood is then
# complex (dsge_likelihood.m, info 46) unless the filter fails later
const PKFLik = Union{Float64, ComplexF64}

# MATLAB's min of a vector (value and position): by absolute value if an element is complex
occbin_matlab_min(x::AbstractVector) = any(e -> e isa Complex, x) ? ((i = argmin(abs.(x))); (x[i], i)) : findmin(x)

"""
    occbin_kalman_update0!(a, a1, P, P1, data_index, Z, v, Y, H, Q, TT, RR, CC, iF, L)

Ported from the local function occbin_kalman_update0 of matlab/+occbin/kalman_update_algo_1.m:
the Kalman update of the second period of a two-period window with the matrices `TT[:, :, 2]`,
`RR[:, :, 2]`, `CC[:, 2]`, then the smoother over the window. Updates `a`, `a1`, `P`, `P1`, `v`
in place and returns the smoothed states, smoothed shocks, likelihood contribution and an error
code.
"""
function occbin_kalman_update0!(a, a1, P, P1, data_index, Z, v, Y, H, Q, TT, RR, CC, iF, L)
    mm = size(a, 1)
    alphahat = fill(NaN, mm, 2)
    etahat = fill(NaN, size(Q, 1), 2)
    lik = Inf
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
    if isempty(di)
        L[t] = Matrix{Float64}(I, mm, mm)
        lik = 0.0
    else
        ZZ = Z[di, :]
        v[di, t] = Y[di, t] - ZZ * a[:, t]
        F = ZZ * P[:, :, t] * ZZ' + H[di, di]
        any(isnan, F) && return alphahat, etahat, lik, 325
        rank(F) < size(F, 1) && return alphahat, etahat, lik, 326
        dF = det(F)
        log_dF = dF < 0 ? log(complex(dF)) : log(dF)
        iF[t] = inv(F)
        lik = log_dF + transpose(v[di, t]) * iF[t] * v[di, t] + length(di) * log(2π)
        PZI = P[:, :, t] * ZZ' * iF[t]
        a[:, t] = a[:, t] + PZI * v[di, t]
        K = PZI * ZZ
        L[t] = I - K
        P[:, :, t] = P[:, :, t] - K * P[:, :, t]
    end
    r = zeros(mm, 3)
    for t in (2, 1)
        di = data_index[t]
        if isempty(di)
            r[:, t] = L[t]' * r[:, t+1]
        else
            ZZ = Z[di, :]
            r[:, t] = ZZ' * iF[t] * v[di, t] + L[t]' * r[:, t+1]
        end
        QRt = Q * transpose(RR[:, :, t])
        alphahat[:, t] = a1[:, t] + P1[:, :, t] * r[:, t]
        etahat[:, t] = QRt * r[:, t]
        r[:, t] = TT[:, :, t]' * r[:, t]
    end
    return alphahat, etahat, lik, 0
end

"Result of one PKF update (the outputs of kalman_update_algo_1.m that the filter uses)."
struct OccbinPKFUpdate
    a::Matrix{Float64}            # mm × 2: the updated state at t and the prediction for t+1
    a1::Matrix{Float64}
    P::Array{Float64, 3}
    P1::Array{Float64, 3}
    v::Matrix{Float64}
    T::Array{Float64, 3}
    R::Array{Float64, 3}
    C::Matrix{Float64}
    regimes::Vector{OccbinRegime}
    error_flag::Int
    lik::PKFLik
end

function occbin_pkf_failed(m::OccbinPKFModel, error_flag, a, a1, P, P1, v)
    mm = length(m.rv)
    nexo = size(m.R0, 2)
    return OccbinPKFUpdate(a, a1, P, P1, v, fill(NaN, mm, mm, 2), fill(NaN, mm, nexo, 2), fill(NaN, mm, 2),
                           OccbinRegime[], error_flag, Inf)
end

function occbin_pkf_solve(m::OccbinPKFModel, opts::OccbinSimulOptions)
    return occbin_solve_one_constraint(m.DM, m.difference, m.params, m.ys, opts)
end

"""
    occbin_backward_map_regime(regime, regimestart)

Ported from matlab/+occbin/backward_map_regime.m (Dynare 7.2): the binding indicator of a regime
sequence, for periods 1 to `regimestart[end]` (the last regime itself is not spelled out: its
first period is left false).
"""
function occbin_backward_map_regime(regime::AbstractVector{Bool}, regimestart::AbstractVector{Int})
    binding_indicator = falses(regimestart[end])
    for ir in 1:length(regime)-1
        binding_indicator[regimestart[ir]:regimestart[ir+1]-1] .= regime[ir]
    end
    return Vector{Bool}(binding_indicator)
end

"""
    occbin_regime_matrices(m, regime)

The first-period transition matrix, shock impact and constant (restricted) of the piecewise
solution under the guessed `regime`: the matrix path of matlab/+occbin/check_regimes.m, as
`occbin.dynare_resolve` calls it with one regime (Dynare 7.2). The solver runs with the guess,
no shocks and `maxit = 1`.
"""
function occbin_regime_matrices(m::OccbinPKFModel, regime::OccbinRegime)
    rv = m.rv
    if regime == occbin_base_regime(1)
        return m.T0, m.R0, zeros(length(rv))
    end
    opts = deepcopy(m.simul)
    opts.piecewise_only = true
    opts.init_binding_indicator = Matrix{Bool}(undef, 0, 0)
    opts.init_regime = [regime]
    opts.SHOCKS = zeros(1, size(m.R0, 2))
    opts.maxit = 1
    opts.periods = maximum(regime.regimestart[1])
    out = occbin_pkf_solve(m, opts)
    out.error_flag == 0 ||
        throw(OccbinUnsupportedError("OccBin piecewise Kalman filter: the solver failed (error $(out.error_flag)) for a guessed regime " *
              "(MATLAB's check_regimes.m has no fallback there either)"))
    return out.T[rv, rv, 1], out.R[rv, :, 1], out.C[rv, 1]
end

"""
    occbin_kalman_update_algo_1(m, a0, a1, P0, P1, data_index, v, Y, TT, RR, CC, regimes0)

Ported from matlab/+occbin/kalman_update_algo_1.m (Dynare 7.2): the PKF update of one period,
on the window (t-1, t). With `regimes0 === nothing` the first pass uses the reference regime;
otherwise it uses the matrices in `TT`, `RR`, `CC` (the regimes guessed from the previous
period). The regime is then found by guess and verify: smoothed shocks and state feed the OccBin
solver, whose regime gives new matrices, until the regime no longer changes.
"""
function occbin_kalman_update_algo_1(m::OccbinPKFModel, a0, a1in, P0, P1in, data_index, vin, Y,
                                     TTin, RRin, CCin, regimes0::Union{Nothing, Vector{OccbinRegime}};
                                     guess_regime::Bool = false)
    mm = length(m.rv)
    nexo = size(m.R0, 2)
    nc = 1
    rv = m.rv
    base = occbin_base_regime(nc)
    regimes_ = [base, base, base]
    a = zeros(mm, 2)
    a[:, 1] = a0
    a1 = copy(a1in)
    P = zeros(mm, mm, 2)
    P[:, :, 1] = P0
    P1 = copy(P1in)
    v = copy(vin)
    TT = copy(TTin)
    RR = copy(RRin)
    CC = copy(CCin)
    Q = m.Q
    # first period of the window
    iF = Vector{Matrix{Float64}}(undef, 2)
    L = Vector{Matrix{Float64}}(undef, 2)
    di = data_index[1]
    if isempty(di)
        iF[1] = zeros(0, 0)
        L[1] = Matrix{Float64}(I, mm, mm)
    else
        ZZ = m.Z[di, :]
        F = ZZ * P1[:, :, 1] * ZZ' + m.H[di, di]
        any(isnan, F) && return occbin_pkf_failed(m, 325, a, a1, P, P1, v)
        rank(F) < size(F, 1) && return occbin_pkf_failed(m, 326, a, a1, P, P1, v)
        sig = sqrt.(abs.(diag(F)))
        iF[1] = inv(F ./ (sig * sig')) ./ (sig * sig')
        if any(<(0), diag(F))
            # MATLAB's sig = sqrt(diag(F)) is imaginary for a negative variance and sig' its conjugate:
            # inv(F./(sig*sig'))./(sig*sig') then has the sign of the elements that pair a negative
            # with a positive variance changed
            iF[1] .*= sign.(diag(F)) * transpose(sign.(diag(F)))
        end
        PZI = P1[:, :, 1] * ZZ' * iF[1]
        L[1] = I - PZI * ZZ
    end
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
    alphahat, etahat, lik, error_flag =
        occbin_kalman_update0!(a, a1, P, P1, data_index, m.Z, v, Y, m.H, Q, TT, RR, CC, iF, L)
    error_flag != 0 && return occbin_pkf_failed(m, error_flag, a, a1, P, P1, v)
    opts = deepcopy(m.simul)
    opts.SHOCKS = zeros(3, nexo)
    opts.exo_pos = collect(1:nexo)
    opts.SHOCKS[1, :] = etahat[:, 2]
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
    out.error_flag != 0 && return occbin_pkf_failed(m, out.error_flag, a, a1, P, P1, v)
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
            alphahat, etahat, lik, error_flag =
                occbin_kalman_update0!(a, a1, P, P1, data_index, m.Z, v, Y, m.H, Q, TT, RR, CC, iF, L)
            error_flag != 0 && return occbin_pkf_failed(m, error_flag, a, a1, P, P1, v)
            push!(lik_hist, lik)
            opts.SHOCKS[1, :] = etahat[:, 2]
            endo_init = zeros(length(m.ys))
            endo_init[rv] = alphahat[:, 1]
            opts.endo_init = endo_init
            opts.init_regime = [regimes_[1]]
            opts.periods = max(opts.periods, maximum(maximum(s) for reg in regimes_ for s in reg.regimestart))
            out = occbin_pkf_solve(m, opts)
            if out.error_flag != 0
                opts_retry = deepcopy(opts)
                opts_retry.init_regime = OccbinRegime[]
                out = occbin_pkf_solve(m, opts_retry)
            end
            out.error_flag != 0 && return occbin_pkf_failed(m, out.error_flag, a, a1, P, P1, v)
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
                out.error_flag != 0 && return occbin_pkf_failed(m, out.error_flag, a, a1, P, P1, v)
                regimes_ = out.regime_history
                TT[:, :, 2] = out.T[rv, rv, 1]
                RR[:, :, 2] = out.R[rv, :, 1]
                CC[:, 2] = out.C[rv, 1]
                alphahat, etahat, lik, error_flag =
                    occbin_kalman_update0!(a, a1, P, P1, data_index, m.Z, v, Y, m.H, Q, TT, RR, CC, iF, L)
                error_flag != 0 && return occbin_pkf_failed(m, error_flag, a, a1, P, P1, v)
            end
        end
    end
    error_flag = out.error_flag
    if error_flag == 0 && niter > m.options.max_number_of_iterations && regimes_[1] != regimes0[1]
        error_flag = 331
    end
    if error_flag == 0
        ysr = transpose(m.ys[rv])
        a = transpose((out.piecewise[1:2, rv] .+ ysr) .- ysr)
        regimes_ = regimes_[1:3]
    else
        lik = Inf
    end
    T = out.T[rv, rv, 1:2]
    R = out.R[rv, :, 1:2]
    C = out.C[rv, 1:2]
    QQ = R[:, :, 2] * Q * transpose(R[:, :, 2])
    P[:, :, 1] = P[:, :, 2]
    P[:, :, 2] = T[:, :, 2] * P[:, :, 1] * transpose(T[:, :, 2]) + QQ
    return OccbinPKFUpdate(a, a1, P, P1, v, T, R, C, regimes_, error_flag, lik)
end

"""
    occbin_kalman_update_engine_core(update, regimes_)

The control flow of matlab/+occbin/kalman_update_engine.m (Dynare 7.2), shared by the
multivariate update (kalman_update_algo_1.m, the PKF likelihood) and the univariate one
(kalman_update_algo_3.m, the OccBin smoother): a first update from the reference regime, a
second one from the regimes guessed in the previous period, and the better of the two; when
they find different regimes, the likelihood is their mixture. `update(regimes0, guess_regime)`
runs one update (`regimes0 === nothing`: from the reference regime) and returns a result with
fields `a`, `regimes`, `error_flag` and `lik`. Returns the chosen result, the error code and the
likelihood.
"""
function occbin_kalman_update_engine_core(update, regimes_::Vector{OccbinRegime})
    base = occbin_base_regime(1)
    res = update(nothing, false)
    likvec = PKFLik[]
    regvec = OccbinRegime[]
    if res.error_flag == 0
        push!(likvec, res.lik)
        push!(regvec, res.regimes[1])
    end
    info0 = res.error_flag
    info1 = 0
    previous_is_base = regimes_[1] == base && regimes_[2] == base
    if info0 != 0
        if !previous_is_base
            res = update(regimes_[1:2], false)
        end
        if res.error_flag == 0
            likvec = PKFLik[res.lik]
            regvec = [res.regimes[1]]
        end
        info1 = res.error_flag
    elseif !previous_is_base
        res1 = update(regimes_[1:2], false)
        info1 = res1.error_flag
        if info1 == 0 && res1.regimes != res.regimes
            push!(likvec, res1.lik)
            push!(regvec, res1.regimes[1])
        end
        if info1 == 0 && real(res1.lik) < real(res.lik)
            res = res1
        end
    end
    lik = res.error_flag == 0 ? res.lik : Inf
    # brute-force regime guesses: with the default options (brute_force_regime_guess,
    # brute_force_extra_regime_guess) MATLAB tries them whenever an update attempt failed. For
    # one constraint, k = 1:5: first a regime binding in periods 5 to 4+4k, then one binding in
    # periods 1 to 4k; the first guess that works (and, for the first kind, differs from a
    # solution already found) is kept.
    if info0 != 0 || info1 != 0
        use = nothing
        info2 = -1
        for k in 1:5
            guess = [OccbinRegime([[false, true, false]], [[1, 5, 5 + 4k]]), base]
            res2 = update(guess, true)
            info2 = res2.error_flag
            if info2 == 0
                use = res2
                (res.error_flag == 0 && res2.regimes == res.regimes) || break
            end
            guess = [OccbinRegime([[true, false]], [[1, 1 + 4k]]), base]
            res2 = update(guess, true)
            info2 = res2.error_flag
            info2 == 0 && (use = res2)
            if use !== nothing
                info2 = 0
                break
            end
        end
        if info2 == 0
            info0 = 0
            info1 = 0
            if !any(use.regimes[1] == r for r in regvec)
                push!(regvec, use.regimes[1])
                push!(likvec, use.lik)
            end
        end
        if info2 == 0 && real(use.lik) < real(lik)
            res = use
            lik = use.lik
        end
    end
    if length(likvec) > 1
        lmin, _ = occbin_matlab_min(likvec)
        lik = -2 * log(sum(exp.(-(likvec .- lmin) ./ 2))) + lmin
    end
    error_flag = res.error_flag
    if error_flag == 0
        if isnan(lik)
            error_flag = 323
        elseif any(isnan, res.a)
            error_flag = 324
        end
    end
    return res, error_flag, lik
end

"""
    occbin_kalman_update_engine(m, t, a0, a1, P0, P1, data_index, v, Y, TT, RR, CC, regimes_)

Ported from matlab/+occbin/kalman_update_engine.m (Dynare 7.2, multivariate filter): see
[`occbin_kalman_update_engine_core`](@ref), with the updates of kalman_update_algo_1.m.
"""
function occbin_kalman_update_engine(m::OccbinPKFModel, t, a0, a1, P0, P1, data_index, v, Y, TT, RR, CC,
                                     regimes_::Vector{OccbinRegime})
    update = (regimes0, guess) -> occbin_kalman_update_algo_1(m, a0, a1, P0, P1, data_index, v, Y, TT, RR, CC,
                                                               regimes0; guess_regime = guess)
    res, error_flag, lik = occbin_kalman_update_engine_core(update, regimes_)
    return OccbinPKFUpdate(res.a, res.a1, res.P, res.P1, res.v, res.T, res.R, res.C, res.regimes, error_flag, lik)
end

"""
    OccbinPKFModel(context; all_endogenous = false)

The state space of the PKF at the current parameters: steady state, first-order solution and
its variance (reference regime), OccBin regime matrices, and the restricted state vector
(MATLAB's `dr.restrict_var_list` order: the observed variables, then the other state variables).
With `all_endogenous = true` (the OccBin smoother), the state vector is all endogenous variables
in declaration order.
"""
function OccbinPKFModel(context::Context; all_endogenous::Bool = false)
    setup = context.work.occbin
    model = context.models[1]
    results = context.results.model_results[1]
    length(setup.constraints) == 1 ||
        throw(OccbinUnsupportedError("OccBin piecewise Kalman filter: only one constraint is supported yet"))
    ws = DynamicWs(context, order = 1)
    compute_stoch_simul!(context, ws, ComputeStochSimulWs(context), context.work.params,
                         StochSimulOptions(Dict{String, Any}()); variance_decomposition = false)
    LRE_results = results.linearrationalexpectations
    occbin_check_unit_roots(context)
    # the unconditional variance is the initial variance only with lik_init = 1
    context.work.likelihood.lik_init == 1 &&
        compute_variance!(LRE_results, model.Sigma_e, workspace(LinearRationalExpectations.VarianceWs, context))
    DM = OccbinDM(context, setup.constraints)
    ys = copy(results.trends.endogenous_steady_state)
    symboltable = context.symboltable
    obs_ids = [symboltable[name].orderintype for name in context.work.observed_variables]
    rv = all_endogenous ? collect(1:model.endogenous_nbr) :
         vcat(obs_ids, [i for i in model.i_bkwrd_b if !(i in obs_ids)])
    pp = length(obs_ids)
    mm = length(rv)
    Z = zeros(pp, mm)
    for i in 1:pp
        Z[i, findfirst(==(obs_ids[i]), rv)] = 1.0
    end
    # measurement errors (MATLAB's M_.H), in the order of the observed variables
    H = size(context.work.Sigma_m) == (pp, pp) ? Matrix{Float64}(context.work.Sigma_m) :
        all(iszero, context.work.Sigma_m) ? zeros(pp, pp) :
        throw(OccbinUnsupportedError("OccBin piecewise Kalman filter: unexpected size of the measurement error covariance"))
    options = OccbinLikelihoodOptions()
    simul = deepcopy(setup.simul)
    simul.curb_retrench = false
    simul.maxit = options.maxit
    simul.periods = options.periods
    simul.check_ahead_periods = options.check_ahead_periods
    simul.max_check_ahead_periods = Inf
    simul.periodic_solution = false
    simul.piecewise_only = true
    simul.init_binding_indicator = Matrix{Bool}(undef, 0, 0)
    return OccbinPKFModel(DM, setup.difference, copy(context.work.params), ys, rv,
                          DM.decrulea[rv, rv], DM.decruleb[rv, :], copy(model.Sigma_e), H, Z,
                          simul, options)
end

"""
    OCCBIN_LIKELIHOOD_TRAP_THRESHOLD

The bound of the local patch of matlab/estimation/dsge_likelihood.m in the Dynare 7.2 installs
(PORTING_STATUS.md, "Local patches in the Dynare 7.2 installs"): with the OccBin likelihood, a
value with `abs(likelihood) > 1e7` is rejected (`fval = Inf`, `info(1) = 50`, `info(4) = 0.1`).
"""
const OCCBIN_LIKELIHOOD_TRAP_THRESHOLD = 1e7

"""
    occbin_likelihood_trapped(context, loglik) -> Bool

Whether the PKF log likelihood `loglik` is rejected by the fix of the local patch of
matlab/estimation/dsge_likelihood.m (Dynare 7.2 with the user's patch; not in stock 7.2): true
when the fix is on (`context.work.occbin.likelihood_trap`, the default; see
[`set_occbin_likelihood_trap!`](@ref)) and `abs(loglik) > 1e7`. Under the piecewise Kalman filter,
failed regime searches can give finite but astronomically large values (up to 1e24 in size) that
stock Dynare 7.2 returns as valid likelihoods (`info = 0`). The inversion filter is not concerned:
MATLAB's objective is then occbin.IVF_posterior, not dsge_likelihood.
"""
occbin_likelihood_trapped(context::Context, loglik::Real) =
    context.work.occbin.likelihood_trap && abs(loglik) > OCCBIN_LIKELIHOOD_TRAP_THRESHOLD

"""
    set_occbin_likelihood_trap!(context, value::Bool)
    set_occbin_likelihood_trap!(context, statement::AbstractString)

Switches the rejection of implausible OccBin PKF likelihoods (`abs(log likelihood) > 1e7`,
[`occbin_likelihood_trapped`](@ref)) on (`true`, the default: the fix of the local patch of
matlab/estimation/dsge_likelihood.m in the Dynare 7.2 installs) or off (`false`: stock Dynare 7.2,
which returns such values with `info = 0`). A Dynare.jl setting, not a MATLAB option; it is kept
in `context.work.occbin.likelihood_trap` and persists through `occbin_setup` and `estimation`. The
second form is the line `options_.occbin.likelihood.trap = <value>;` of a `.mod` file (`true`,
`false`, `1` or `0`; the preprocessor passes it as a native statement; MATLAB Dynare stores the
field and ignores it).
"""
function set_occbin_likelihood_trap!(context::Context, value::Bool)
    context.work.occbin.likelihood_trap = value
    return context
end

function set_occbin_likelihood_trap!(context::Context, statement::AbstractString)
    m = match(r"^\s*options_\.occbin\.likelihood\.trap\s*=\s*(.+?)\s*;?\s*$"s, statement)
    m === nothing &&
        error("options_.occbin.likelihood.trap: expected `options_.occbin.likelihood.trap = <true|false|1|0>;`, got `$(strip(statement))`")
    v = strip(m.captures[1])
    value = v in ("true", "1") ? true : v in ("false", "0") ? false :
            error("options_.occbin.likelihood.trap: the value must be true, false, 1 or 0, got `$v`")
    return set_occbin_likelihood_trap!(context, value)
end

"""
    occbin_pkf_loglikelihood(θ, context, observations; trace = false,
                             likelihood_trap = context.work.occbin.likelihood_trap)

Log likelihood of the OccBin model with the piecewise Kalman filter at the estimated parameters
`θ`, for `observations` (observed variables × periods, in levels). Returns `-Inf` where MATLAB
Dynare's `dsge_likelihood` returns an infinite objective (error 320; a complex likelihood, error 46, is
thrown as a [`ComplexLikelihoodError`](@ref)), and, with
`likelihood_trap` (by default the setting of [`set_occbin_likelihood_trap!`](@ref), on), where
the local patch of dsge_likelihood.m rejects the value (`abs` above 1e7, error 50,
[`occbin_likelihood_trapped`](@ref)); with `likelihood_trap = false`, stock Dynare 7.2's value.
With `trace = true`, returns also the per-period quantities (as
`test/parity/occbin_nkm/make_pkf_trace.m` records them in MATLAB; `nothing` for a rejected
point).

The options of the filter are those of `context.work.likelihood` ([`LikelihoodOptions`](@ref)), as MATLAB's
`options_`: `presample` (every period is filtered, the first ones are left out of the sum and of
`lik` in the trace), `lik_init` 1 to 3 ([`occbin_pkf_initial_state`](@ref)) and `kalman_algo` 0, 1 and 3 (the
multivariate filter whatever its value; 3 implies `lik_init = 3`). `NaN` for a diffuse filter
that fails (info 45).
"""
function occbin_pkf_loglikelihood(θ, context::Context, observations::AbstractMatrix; trace = false,
                                  likelihood_trap::Bool = context.work.occbin.likelihood_trap)
    set_estimated_parameters!(context, collect(θ))
    # MATLAB's check_bounds_and_definiteness_estimation.m (dsge_likelihood.m): Sigma_e and H
    check_definiteness_estimation!(context)
    # exogenous steady state as set by initval/endval (MATLAB: oo_.exo_steady_state, dynare_resolve.m)
    m = OccbinPKFModel(context)
    obs_ids = m.rv[1:size(m.Z, 1)]
    # missing observations: NaN in Y, and the observed variables of each period in data_index
    # (MATLAB: missing_observations_kalman_filter.m)
    Y = Float64.(coalesce.(observations, NaN)) .- m.ys[obs_ids]
    pp, last = size(Y)
    mm = length(m.rv)
    nc = 1
    base = occbin_base_regime(nc)
    data_index = [findall(!ismissing, view(observations, :, t)) for t in 1:last]
    filter_options = context.work.likelihood
    presample = filter_options.presample
    # the diffuse periods (lik_init = 3 with unit roots), their log likelihood and its terms
    d = 0
    dloglik = 0.0
    dlik = Float64[]
    if filter_options.lik_init == 1
        # initial state (lik_init = 1): zero mean, unconditional variance of the reference regime
        LRE_results = context.results.model_results[1].linearrationalexpectations
        P = Matrix(LRE_results.endogenous_variance[m.rv, m.rv])
        P = tril(P) + transpose(tril(P, -1))
        a = m.T0 * zeros(mm)
    else
        a, P, d, dloglik, dlik = occbin_pkf_initial_state(context, m, Y, observations, data_index)
        # a diffuse filter that fails: info 45
        isnan(dloglik) && return trace ? (NaN, (lik = Float64[],)) : NaN
    end
    TT = repeat(m.T0, 1, 1, last + 1)
    RR = repeat(m.R0, 1, 1, last + 1)
    CC = zeros(mm, last + 1)
    regimes_ = fill(base, last + 2)
    a0 = zeros(mm, last)
    a1 = zeros(mm, last)
    P0 = zeros(mm, mm, last)
    P1 = zeros(mm, mm, last)
    vv = zeros(pp, last)
    lik = zeros(last)
    lik_imag = zeros(last)
    first_period = 1
    if d > 0
        # after diffuse periods, one more period with the reference regime (missing_observations_kalman_filter.m:
        # first_period_occbin_update = max(t+1, 1))
        ok, a, P, l = occbin_pkf_linear_period!(m, d + 1, a, P, Y, data_index, a0, a1, P0, P1, vv, filter_options.kalman_tol)
        ok || return trace ? (-Inf, nothing) : -Inf
        lik[d+1] = real(l)
        lik_imag[d+1] = imag(l)
        first_period = d + 2
    end
    for t in first_period:last
        a1[:, t] = a
        P1[:, :, t] = P
        if t == 1
            T = TT[:, :, t+1]
            R = RR[:, :, t+1]
            res = occbin_kalman_update_engine(m, t, a1[:, 1], hcat(a1[:, 1], a), P1[:, :, 1],
                                              cat(P1[:, :, 1], P1[:, :, 1], dims = 3), [Int[], data_index[1]],
                                              hcat(zeros(pp), vv[:, 1]), hcat(fill(NaN, pp), Y[:, 1]),
                                              cat(T, TT[:, :, 1], dims = 3), cat(R, RR[:, :, 1], dims = 3),
                                              hcat(zeros(mm), CC[:, 1]), regimes_[t:t+1])
        else
            res = occbin_kalman_update_engine(m, t, a0[:, t-1], a1[:, t-1:t], P0[:, :, t-1], P1[:, :, t-1:t],
                                              data_index[t-1:t], vv[:, t-1:t], Y[:, t-1:t], TT[:, :, t-1:t],
                                              RR[:, :, t-1:t], CC[:, t-1:t], regimes_[t:t+1])
        end
        (res.error_flag != 0 || isinf(res.lik)) && return trace ? (-Inf, nothing) : -Inf
        lik[t] = real(res.lik)
        lik_imag[t] = imag(res.lik)
        regimes_[t:t+2] = res.regimes
        a0[:, t] = res.a[:, 1]
        a1[:, t] = res.a1[:, 2]
        a = res.a[:, 2]
        vv[data_index[t], t] = res.v[data_index[t], 2]
        TT[:, :, t:t+1] = res.T
        RR[:, :, t:t+1] = res.R
        CC[:, t:t+1] = res.C
        P0[:, :, t] = res.P[:, :, 1]
        P1[:, :, t] = res.P1[:, :, 2]
        P = res.P[:, :, 2]
    end
    lik .= 0.5 .* lik
    if presample == 0 && d == 0
        loglik = -sum(lik)
    else
        # the periods after the presample; the diffuse periods are in dloglik
        loglik = dloglik - sum(view(lik, (max(presample, d) + 1):last))
        lik[1:d] = dlik
        lik = lik[(presample + 1):last]           # dsge_likelihood.m: DLIK
        lik_imag = lik_imag[(presample + 1):last]
    end
    # dsge_likelihood.m: a complex likelihood (info 46), tested after NaN (45)
    sum(lik_imag) != 0 && !isnan(loglik) && throw(ComplexLikelihoodError())
    # the local patch of dsge_likelihood.m (see occbin_likelihood_trapped)
    likelihood_trap && abs(loglik) > OCCBIN_LIKELIHOOD_TRAP_THRESHOLD && return trace ? (-Inf, nothing) : -Inf
    if trace
        return loglik, (lik = lik, regimes = regimes_, a0 = a0, a1 = a1, P1 = P1, rv = m.rv)
    end
    return loglik
end
