# The filter options of the OccBin likelihood and smoother that change the initial state of the piecewise
# Kalman filter: lik_init = 2, lik_init = 3 (diffuse_filter, kalman_algo = 3) with its diffuse periods, and
# lik_init 4 and 5 (the variances of estimation/initial_variance.jl).
# Ported from Dynare 7.2 (Dynare Team, GPL-3+): estimation/dsge_likelihood.m (section 3, "Initial condition of the
# Kalman filter"), the periods before `first_period_occbin_update` of the OccBin branch of
# kalman/likelihood/missing_observations_kalman_filter.m, and the diffuse periods of
# kalman/missing_DiffuseKalmanSmootherH3_Z.m. Called by pkf.jl and smoother.jl, not with the default options.
# Parity test: test/parity/occbin_filter_options.

"""
    occbin_check_unit_roots(context)

The Blanchard-Kahn test of MATLAB's estimation with `lik_init = 1` (`qz_criterium = 1 - 1e-6`,
matlab/stochastic_solver/select_qz_criterium_value.m, Dynare 7.2) for the eigenvalues of modulus 1 that Dynare.jl's
solver accepts as stable (its criterion is `1 + 1e-6`): throws an `UnstableSystemException` (MATLAB's error 3) if the
first-order solution in `context` has one.
"""
function occbin_check_unit_roots(context::Context)
    context.work.likelihood.lik_init == 1 || return nothing
    eigenvalues = context.results.model_results[1].linearrationalexpectations.eigenvalues
    any(e -> 1 - 1e-6 <= abs(e) < 1 + 1e-6, eigenvalues) && throw(UnstableSystemException())
    return nothing
end

# The kalman_algo of an OccBin estimation. kalman_algo 1 and 2 with the diffuse filter are an error of
# dsge_likelihood.m, which the inversion filter doesn't call: MATLAB runs, and its smoother (DsgeSmoother.m,
# lik_init = 3) takes every kalman_algo but 4 as 3. With the piecewise Kalman filter, MATLAB's first error for 2 is that of
# initial_estimation_checks.m.
function occbin_kalman_algo(context::Context, options)
    diffuse = options.lik_init == 3 || (options.diffuse_filter && options.lik_init != 2)
    (!isempty(context.work.occbin.constraints) && diffuse && options.kalman_algo in (1, 2)) || return options.kalman_algo
    context.work.occbin.inversion_filter && return 0
    options.kalman_algo == 2 &&
        error("initial_estimation_checks:: OccBin is incompatible with the selected univariate Kalman filter.")
    return options.kalman_algo
end

# the positions of the state variables in the state vector m.rv (MATLAB's dr.restrict_columns)
occbin_lagged_positions(context::Context, m) = findall(in(context.models[1].i_bkwrd_b), m.rv)

"""
    occbin_diffuse_variances(context, m; restricted) -> (Pstar, Pinf)

The initial variances of the diffuse filter (`compute_Pinf_Pstar`, `qz_criterium = 1 + 1e-6`) for the state
vector of `m`, whose first variables are the observed ones when `restricted` (the likelihood and
`smoother_redux`).
"""
function occbin_diffuse_variances(context::Context, m; restricted::Bool)
    obs = occbin_observed_states(m.Z)
    return compute_Pinf_Pstar(obs, m.T0, m.R0, m.Q, 1 + 1e-6;
                              restrict_columns = restricted ? occbin_lagged_positions(context, m) : nothing)
end

"""
    occbin_pkf_initial_state(context, m, Y, observations, data_index)

The start of the piecewise Kalman filter with `lik_init` 2 to 5 (matlab/estimation/dsge_likelihood.m, section 3,
Dynare 7.2). Returns `(a, P, d, dloglik, dlik)`:

- `lik_init = 2`: `P = Harvey_scale_factor * I`. As with `lik_init = 1`, `P` is the variance of the state in period 0
  (`options_.occbin.likelihood.first_period_occbin_update` is 1: no transition before the filter, which makes it);
- `lik_init` 4 and 5: the variances of the linear filter ([`likelihood_initial_variance`](@ref)), taken as `P` above;
- `lik_init = 3`: `d` diffuse periods filtered with the matrices of the reference regime (multivariate diffuse filter,
  the univariate one when `Finf` is singular), their log likelihood after the presample, `dloglik` (`NaN`:
  MATLAB's info 45), minus the log density of each of them, `dlik`, and the mean and variance of the state in
  period `d + 1`; `d = 0` for a stationary model, `P` being then the variance of the state in period 0.
"""
function occbin_pkf_initial_state(context::Context, m, Y::Matrix{Float64}, observations, data_index)
    o = context.work.likelihood
    mm = length(m.rv)
    if o.lik_init == 2
        return zeros(mm), Matrix{Float64}(o.harvey_scale_factor * I, mm, mm), 0, 0.0, Float64[]
    end
    if o.lik_init in (4, 5)
        P = likelihood_initial_variance(context, m.T0, m.R0, m.Q, m.Z, m.H, m.rv)
        return zeros(mm), occbin_symmetric(P), 0, 0.0, Float64[]
    end
    (o.lik_init == 3 && o.kalman_algo in (0, 3)) ||
        throw(OccbinUnsupportedError("OccBin piecewise Kalman filter: lik_init = $(o.lik_init) with kalman_algo = $(o.kalman_algo) is not supported"))
    Pstar, Pinf = occbin_diffuse_variances(context, m; restricted = true)
    iszero(Pinf) && return zeros(mm), occbin_symmetric(Pstar), 0, 0.0, Float64[]
    last = size(Y, 2)
    Ym = Matrix{Union{Missing, Float64}}(Y)
    Ym[ismissing.(observations)] .= missing
    complex_dlik = Ref(false)
    Q = m.Qvec === nothing ? m.Q : m.Qvec
    dloglik, dlik, a, P, d =
        filter_d_likelihood(Ym, m.Z, m.H, m.T0, m.R0, Q, zeros(mm), Pinf, Pstar, 1, last, o.presample,
                            o.kalman_tol, o.diffuse_kalman_tol, data_index;
                            missing_observations = any(ismissing, observations), complex_likelihood = complex_dlik)
    if dloglik == -Inf
        # MATLAB augments the state vector for correlated measurement errors, not the matrices of the regimes: it stops there
        isdiag(m.H) ||
            throw(OccbinUnsupportedError("OccBin piecewise Kalman filter: the univariate diffuse filter with correlated measurement errors is not supported"))
        dloglik, dmat, a, P, d =
            univariate_filter_d_likelihood(Ym, m.Z, diag(m.H), m.T0, m.R0, Q, zeros(mm), Pinf, Pstar, 1, last,
                                           o.presample, o.kalman_tol, o.diffuse_kalman_tol, data_index)
        dlik = vec(sum(dmat; dims = 2))
        complex_dlik[] = false
    end
    complex_dlik[] && !isnan(dloglik) && throw(ComplexLikelihoodError())
    return Vector{Float64}(a), occbin_symmetric(P), Int(d), Float64(dloglik), Vector{Float64}(dlik)
end

# tril(P) + tril(P, -1)' (missing_observations_kalman_filter.m)
occbin_symmetric(P::AbstractMatrix) = tril(P) + transpose(tril(P, -1))

"""
    occbin_pkf_linear_period!(m, t, a, P, Y, data_index, a0, a1, P0, P1, vv, kalman_tol) -> (ok, a, P, lik)

The first period `t` after the diffuse periods, which MATLAB filters with the reference regime
(matlab/kalman/likelihood/missing_observations_kalman_filter.m, Dynare 7.2: the piecewise update starts at
`first_period_occbin_update = max(t + 1, 1)` when the filter starts at `t > 1`). Fills the period's `a0`, `a1`, `P0`,
`P1` and `vv`, and returns the mean and variance of the state in `t + 1` and twice minus the log density.
`ok = false` where MATLAB stops: a badly conditioned forecast error variance (dsge_likelihood.m's info 320).
Without observations in `t`, `a0` and `P0` stay at zero, as MATLAB's code leaves them: the piecewise update of
`t + 1` then starts from the steady state, known exactly (a bug of Dynare, reproduced).
"""
function occbin_pkf_linear_period!(m, t, a, P, Y, data_index, a0, a1, P0, P1, vv, kalman_tol)
    T = m.T0
    QQ = m.R0 * occbin_shock_covariance(m, t + 1) * transpose(m.R0)
    a1[:, t] = a
    P1[:, :, t] = P
    di = data_index[t]
    isempty(di) && return true, T * a, T * P * transpose(T) + QQ, 0.0
    z = m.Z[di, :]
    v = Y[di, t] - z * a
    F = z * P * z' + m.H[di, di]
    rescale = false
    if occbin_rcond(F) < kalman_tol
        any(<(kalman_tol), diag(F)) && return false, a, P, Inf
        sig = sqrt.(diag(F))
        occbin_rcond(F ./ (sig * sig')) < kalman_tol && return false, a, P, Inf
        rescale = true
    end
    if rescale
        S = sig * sig'
        dF = det(F ./ S)
        log_dF = log(dF < 0 ? complex(dF) : dF) + 2 * sum(log.(sig))
        iF = inv(F ./ S) ./ S
    else
        dF = det(F)
        log_dF = log(dF < 0 ? complex(dF) : dF)
        iF = inv(F)
    end
    lik = log_dF + transpose(v) * iF * v + length(di) * log(2π)
    K = P * z' * iF
    a0[:, t] = a + K * v
    P0[:, :, t] = P - K * z * P
    vv[di, t] = v
    return true, T * a0[:, t], T * P0[:, :, t] * transpose(T) + QQ, lik
end

"""
What the diffuse periods 1 to `d` of the univariate smoother leave to the backward pass (the arrays of
matlab/kalman/missing_DiffuseKalmanSmootherH3_Z.m, Dynare 7.2, with the same names).
"""
struct OccbinDiffusePeriods
    d::Int
    Fstar::Matrix{Float64}
    Finf::Matrix{Float64}
    Kstar::Array{Float64, 3}
    Kinf::Array{Float64, 3}
    Pstar1::Array{Float64, 3}
    Pinf1::Array{Float64, 3}
    Pstar_init::Matrix{Float64}
    Pinf_init::Matrix{Float64}
end

occbin_rank(M::AbstractMatrix, tol) = count(>(tol), svdvals(M))

"""
    occbin_diffuse_forward!(m, Pstar0, Pinf0, Y, data_index, TT, RR, CC, a, a1, v, aK, P, nk, kalman_tol, diffuse_kalman_tol)

The diffuse periods of the forward pass of matlab/kalman/missing_DiffuseKalmanSmootherH3_Z.m (Dynare 7.2) with the
matrices of each period, `TT`, `RR`, `CC` (the reference regime in the realtime pass). Fills these periods of `a`, `a1`,
`v`, `aK` (and the predictions for `d + 1`), and `P[:, :, d + 1]`; returns an [`OccbinDiffusePeriods`](@ref).
"""
function occbin_diffuse_forward!(m, Pstar0, Pinf0, Y, data_index, TT, RR, CC, a, a1, v, aK, P, nk, kalman_tol, diffuse_kalman_tol)
    pp, smpl = size(Y)
    mm = length(m.rv)
    Z = m.Z
    obs = occbin_observed_states(Z)
    H = diag(m.H)
    Fstar = zeros(pp, smpl)
    Finf = zeros(pp, smpl)
    Kstar = zeros(mm, pp, smpl)
    Kinf = zeros(mm, pp, smpl)
    Pstar1 = Array{Float64, 3}[]
    Pinf1 = Array{Float64, 3}[]
    observed_rank(Pinf) = occbin_rank(Z * Pinf * Z', diffuse_kalman_tol)
    Pinf = copy(Pinf0)
    newrank = observed_rank(Pinf)
    if newrank == 0
        return OccbinDiffusePeriods(0, Fstar[:, 1:0], Finf[:, 1:0], Kstar[:, :, 1:0], Kinf[:, :, 1:0], zeros(mm, mm, 0),
                                    zeros(mm, mm, 0), copy(Pstar0), copy(Pinf0))
    end
    # the transition from period 0 (6.14 in DK (2012)); Pinf doesn't make it, as in MATLAB
    a1[:, 1] = TT[:, :, 1] * a[:, 1] + CC[:, 1]
    Pstar = TT[:, :, 1] * Pstar0 * TT[:, :, 1]' + RR[:, :, 1] * occbin_shock_covariance(m, 1) * transpose(RR[:, :, 1])
    t = 0
    while newrank > 0 && t < smpl
        t += 1
        a[:, t] = a1[:, t]
        push!(Pstar1, reshape(copy(Pstar), mm, mm, 1))
        push!(Pinf1, reshape(copy(Pinf), mm, mm, 1))
        for i in data_index[t]
            j = obs[i]
            v[i, t] = Y[i, t] - a[j, t]
            Fstar[i, t] = Pstar[j, j] + H[i]
            Finf[i, t] = Pinf[j, j]
            ks = Pstar[:, j]
            Kstar[:, i, t] = ks
            if Finf[i, t] > diffuse_kalman_tol
                ki = Pinf[:, j]
                Kinf[:, i, t] = ki
                kf = ki / Finf[i, t]
                a[:, t] = a[:, t] + kf * v[i, t]                                                # KD (2000), eq. (16)
                Pstar = Pstar + ki * kf' * (Fstar[i, t] / Finf[i, t]) - ks * kf' - kf * ks'
                Pinf = Pinf - ki * ki' / Finf[i, t]
            elseif Fstar[i, t] > kalman_tol
                a[:, t] = a[:, t] + ks * v[i, t] / Fstar[i, t]                                  # KD (2000), eq. (17)
                Pstar = Pstar - ks * ks' / Fstar[i, t]
            end
        end
        T = TT[:, :, t+1]
        a1[:, t+1] = T * a[:, t] + CC[:, t+1]
        aK[1, :, t+1] = a1[:, t+1]
        for jnk in 2:nk
            aK[jnk, :, t+jnk] = T * aK[jnk-1, :, t+jnk-1]
        end
        Pstar = T * Pstar * T' + RR[:, :, t+1] * occbin_shock_covariance(m, t + 1) * transpose(RR[:, :, t+1])
        Pinf = T * Pinf * T'
        newrank = observed_rank(Pinf)
    end
    P[:, :, t+1] = Pstar
    return OccbinDiffusePeriods(t, Fstar[:, 1:t], Finf[:, 1:t], Kstar[:, :, 1:t], Kinf[:, :, 1:t], cat(Pstar1...; dims = 3),
                                cat(Pinf1...; dims = 3), copy(Pstar0), copy(Pinf0))
end

"""
    occbin_diffuse_backward!(m, D, ri, Ni, ainit, data_index, TT, RR, a1, v, alphahat, etahat, V, state_uncertainty, kalman_tol, diffuse_kalman_tol)

The diffuse periods of the backward pass of matlab/kalman/missing_DiffuseKalmanSmootherH3_Z.m (Dynare 7.2):
fills periods `D.d` to 1 of `alphahat`, `etahat` and `V`, and returns the smoothed state in period 0 and its
variance (empty without `state_uncertainty`).
Unlike MATLAB, `N1` is updated at an observation with `Finf = 0` too: the variances of the diffuse periods and of period 0
are those of Dynare 7.2 with that line corrected (test/parity/occbin_filter_options/test_occbin_fixed_n1.jl).
"""
function occbin_diffuse_backward!(m, D::OccbinDiffusePeriods, ri, Ni, ainit, data_index, TT, RR, a1, v, alphahat, etahat, V,
                                  state_uncertainty::Bool, kalman_tol, diffuse_kalman_tol)
    mm = length(m.rv)
    Z = m.Z
    r0 = copy(ri)
    r1 = zeros(mm)
    N0 = copy(Ni)
    N1 = zeros(mm, mm)
    N2 = zeros(mm, mm)
    # DK (2012), eq. 5.30
    variance(Ps, Pi) = Ps - Ps * N0 * Ps - (Pi * N1 * Ps)' - Pi * N1 * Ps - Pi * N2 * Pi
    for t in D.d:-1:1
        for i in reverse(data_index[t])
            Zi = Z[i, :]
            Finf, Fstar = D.Finf[i, t], D.Fstar[i, t]
            if Finf > diffuse_kalman_tol
                Kinf, Kstar = D.Kinf[:, i, t], D.Kstar[:, i, t]
                Linf = I - Kinf * Zi' / Finf
                L0 = (Kinf * (Fstar / Finf) - Kstar) * Zi' / Finf
                r1 = Zi * v[i, t] / Finf + L0' * r0 + Linf' * r1                                # KD (2000), eq. (25)
                r0 = Linf' * r0
                if state_uncertainty
                    N2 = -Zi / Finf^2 * Zi' * Fstar + Linf' * N2 * Linf + Linf' * N1 * L0 + L0' * N1' * Linf + L0' * N0 * L0
                    N1 = Zi / Finf * Zi' + Linf' * N1 * Linf + L0' * N0 * Linf                  # DK (2012), eq. 5.29
                    N0 = Linf' * N0 * Linf
                end
            elseif Fstar > kalman_tol
                Li = I - D.Kstar[:, i, t] * Zi' / Fstar
                r0 = Zi / Fstar * v[i, t] + Li' * r0
                if state_uncertainty
                    N0 = Zi / Fstar * Zi' + Li' * N0 * Li
                    # not in missing_DiffuseKalmanSmootherH3_Z.m, which leaves N_1 unchanged (a bug: its variances are wrong
                    # here). N1 is the covariance of r1 and r0, and r0 has changed: the univariate form of
                    # N1_{t-1} = T'*N1_t*L_t for Finf = 0, DK (2012), section 5.3. N2, the variance of r1, stays
                    N1 = N1 * Li
                end
            end
        end
        Pstar, Pinf = D.Pstar1[:, :, t], D.Pinf1[:, :, t]
        alphahat[:, t] = a1[:, t] + Pstar * r0 + Pinf * r1                                      # KD (2000), eq. (26)
        etahat[:, t] = occbin_shock_covariance(m, t) * transpose(RR[:, :, t]) * r0              # KD (2000), eq. (27)
        state_uncertainty && (V[:, :, t] = variance(Pstar, Pinf))
        T = TT[:, :, t]
        r0 = T' * r0
        r1 = T' * r1
        if state_uncertainty
            N0 = T' * N0 * T
            N1 = T' * N1 * T
            N2 = T' * N2 * T
        end
    end
    alphahat0 = ainit + D.Pstar_init * r0 + D.Pinf_init * r1
    V0 = state_uncertainty ? variance(D.Pstar_init, D.Pinf_init) : zeros(0, 0)
    return alphahat0, V0
end
