# The derivatives of the likelihood of the Kalman filter with respect to parameters, given the derivatives of the matrices of the
# state space: the score, the asymptotic Hessian and the full Hessian; and the discrete Lyapunov equations of the derivatives of
# the initial variance. A numerical kernel: it knows nothing of Dynare's structures and belongs in KalmanFilterTools (the Lyapunov
# solver in LinearRationalExpectations).
#
# Ported from MATLAB Dynare 7.2 (Dynare Team, GPL-3): matlab/kalman/likelihood/kalman_filter.m, kalman_filter_ss.m, computeDLIK.m,
# univariate_kalman_filter.m, univariate_kalman_filter_ss.m, univariate_computeDLIK.m and univariate_computeDstate.m, their
# `analytic_derivation` parts.

#############################################################################################
# Lyapunov equations with one transition matrix and many right-hand sides
#############################################################################################

"""
    LyapunovSolver(T)

Solves `X = T X T' + D` for symmetric `D` ([`solve_lyapunov!`](@ref)) with one complex Schur decomposition of `T` for all the
right-hand sides. The eigenvalues of `T` must be inside the unit circle.
"""
struct LyapunovSolver
    U::Matrix{ComplexF64}
    S::Matrix{ComplexF64}
    Y::Matrix{ComplexF64}
    E::Matrix{ComplexF64}
    W::Matrix{ComplexF64}
    r::Vector{ComplexF64}
end
function LyapunovSolver(T::AbstractMatrix{Float64})
    n = size(T, 1)
    F = schur(Matrix{ComplexF64}(T))
    return LyapunovSolver(F.Z, F.T, zeros(ComplexF64, n, n), zeros(ComplexF64, n, n), zeros(ComplexF64, n, n), zeros(ComplexF64, n))
end

"""
    solve_lyapunov!(X, solver, D) -> X

The symmetric solution of `X = T X T' + D`.
"""
function solve_lyapunov!(X::AbstractMatrix{Float64}, L::LyapunovSolver, D::AbstractMatrix{Float64})
    U, S, Y, E, W, r = L.U, L.S, L.Y, L.E, L.W, L.r
    n = size(S, 1)
    # Y = S Y S^H + U^H D U, from the last column to the first
    W .= D
    mul!(Y, W, U)
    mul!(E, U', Y)
    @inbounds for j in n:-1:1
        fill!(r, 0)
        for k in j+1:n
            c = conj(S[j, k])
            c == 0 && continue
            for i in 1:n
                r[i] += Y[i, k]*c
            end
        end
        # (I - conj(S[j,j]) S) y = e_j + S r
        s = conj(S[j, j])
        for i in 1:n
            t = E[i, j]
            for k in i:n
                t += S[i, k]*r[k]
            end
            Y[i, j] = t
        end
        for i in n:-1:1
            t = Y[i, j]
            for k in i+1:n
                t += s*S[i, k]*Y[k, j]
            end
            Y[i, j] = t/(1 - s*S[i, i])
        end
    end
    mul!(W, Y, U')
    mul!(E, U, W)
    @inbounds for j in 1:n, i in 1:n
        X[i, j] = (real(E[i, j]) + real(E[j, i]))/2
    end
    return X
end

#############################################################################################
# The derivatives of the state space
#############################################################################################

"""
    StateSpaceDerivatives(DT, DOm, DH, DP, Dys; second...)

The derivatives with respect to `np` parameters of the matrices of the state space `y = ys + Z a + e`, `a' = T a + R u`:

- `DT`, `DOm`, `DP` (`ns x ns x np`): the transition matrix, `Om = R Q R'` and the initial variance;
- `DH` (`ny x ny x np`): the variance of the measurement errors;
- `Dys` (`ny x np`): the constant of the observed variables.

For the full Hessian also the second derivatives `D2T`, `D2Om`, `D2P`, `D2H` (last dimension: the pairs `i >= j` of parameters in the
order (1,1), (2,1), (2,2), (3,1), ..., [`pair_index`](@ref)) and `D2ys`.
"""
Base.@kwdef struct StateSpaceDerivatives
    DT::Array{Float64, 3}
    DOm::Array{Float64, 3}
    DH::Array{Float64, 3}
    DP::Array{Float64, 3}
    Dys::Matrix{Float64}
    D2T::Array{Float64, 3} = zeros(0, 0, 0)
    D2Om::Array{Float64, 3} = zeros(0, 0, 0)
    D2H::Array{Float64, 3} = zeros(0, 0, 0)
    D2P::Array{Float64, 3} = zeros(0, 0, 0)
    D2ys::Matrix{Float64} = zeros(0, 0)
end

pair_index(i, j) = i >= j ? (i*(i - 1)) ÷ 2 + j : (j*(j - 1)) ÷ 2 + i
npairs(k) = (k*(k + 1)) ÷ 2

"""
The derivatives of minus the log likelihood: `loglik`, the log likelihood of the filter that carried the derivatives; `gradient`;
`scores`, the gradient of each period (periods from the first one of the filter x parameters); `hessian`, by the request, the sum over the
periods of the expectation of the second derivatives (`:asymptotic`), or the second derivatives (`:full`).
"""
struct LikelihoodDerivatives
    loglik::Float64
    gradient::Vector{Float64}
    scores::Matrix{Float64}
    hessian::Matrix{Float64}
end

slice(A::Array{Float64, 3}, k) = view(A, :, :, k)
nonzero_slices(A::Array{Float64, 3}) = [any(!iszero, slice(A, k)) for k in axes(A, 3)]

# X += c*(A + A')
function add_symmetrized!(X, A, c = 1.0)
    @inbounds for j in axes(X, 2), i in axes(X, 1)
        X[i, j] += c*(A[i, j] + A[j, i])
    end
    return X
end

#############################################################################################
# The multivariate filter
#############################################################################################

"""
    multivariate_likelihood_derivatives(Y, mf, H, T, Om, a, P, D; presample = 0, kalman_tol = 1e-10, riccati_tol = 1e-6,
                                        hessian = :none) -> LikelihoodDerivatives or nothing

The derivatives of minus the log likelihood of the observations `Y` (`ny x nobs`, without missing values, the constant removed) with the
multivariate Kalman filter; `mf`: the positions of the observed variables in the state vector, `a`, `P` the prediction for the first period,
`D` the [`StateSpaceDerivatives`](@ref). The first `presample` periods are filtered but not counted. `hessian`: `:none`, `:asymptotic` or `:full`.
`nothing` where the variance of the forecast error is badly conditioned (`kalman_tol`), where the filter must be the univariate one.

Ported from matlab/kalman/likelihood/kalman_filter.m, kalman_filter_ss.m and computeDLIK.m (Dynare 7.2): the switch to the steady state of
the filter (`riccati_tol`) is MATLAB's. Difference: where the filter reaches its steady state during the presample, MATLAB adds the
remaining presample periods to the gradient and the Hessian, although not to the likelihood; here they are left out.
"""
function multivariate_likelihood_derivatives(Y::AbstractMatrix, mf::Vector{Int}, H::AbstractMatrix, T::AbstractMatrix, Om::AbstractMatrix,
                                             a::AbstractVector, P::AbstractMatrix, D::StateSpaceDerivatives; presample::Int = 0,
                                             kalman_tol::Float64 = 1e-10, riccati_tol::Float64 = 1e-6, hessian::Symbol = :none)
    ny, nobs = size(Y)
    ns = size(T, 1)
    np = size(D.DT, 3)
    full = hessian == :full
    second = hessian != :none
    dT, dOm = nonzero_slices(D.DT), nonzero_slices(D.DOm)
    T = Matrix{Float64}(T)
    # the columns of the transition matrix (and of its derivatives) that aren't zero: only the lagged variables enter its products
    lags = nonzero_columns(T, D.DT)
    nl = length(lags)
    TL, DTL = T[:, lags], D.DT[:, lags, :]
    a, P = Vector{Float64}(a), Matrix{Float64}(P)
    DP = copy(D.DP)
    Da = zeros(ns, np)
    DK, DF = zeros(ns, ny, np), zeros(ny, ny, np)
    WF = zeros(ny, ny, np)                       # F^-1 DF
    Dv, dtmp = zeros(ny, np), zeros(ns, np)
    # the updated variance M of the lagged variables, T M, and the derivatives of M
    M, TM, DM = zeros(nl, nl), zeros(ns, nl), zeros(nl, nl, np)
    Pz, dPz, Kl, dKl = zeros(ny, nl), zeros(ny, nl), zeros(nl, ny), zeros(nl, ny)
    B1, A1, A2 = zeros(ns, ny), zeros(ns, nl), zeros(ns, ns)
    gradient = zeros(np)
    scores = zeros(nobs, np)
    Hess = second ? zeros(np, np) : zeros(0, 0)
    pairs = full ? npairs(np) : 0
    D2P = full ? copy(D.D2P) : zeros(0, 0, 0)
    D2TL = full ? D.D2T[:, lags, :] : zeros(0, 0, 0)
    D2a = zeros(full ? ns : 0, pairs)
    D2K, D2F, D2iF = zeros(ns, ny, pairs), zeros(ny, ny, pairs), zeros(ny, ny, pairs)
    dT2 = full ? nonzero_slices(D.D2T) : Bool[]
    dOm2 = full ? nonzero_slices(D.D2Om) : Bool[]
    v, iFv, u, w = zeros(ny), zeros(ny), zeros(ns), zeros(ns)
    F, iF, K, oldK = zeros(ny, ny), zeros(ny, ny), zeros(ns, ny), fill(Inf, ns, ny)
    logdetF = 0.0
    loglik = 0.0
    steady = false
    for t in 1:nobs
        for i in 1:ny
            v[i] = Y[i, t] - a[mf[i]]
        end
        if !steady
            F .= view(P, mf, mf) .+ H
            f = invert_forecast_variance(F, kalman_tol)
            f === nothing && return nothing
            iF .= f[1]
            logdetF = f[2]
            gather!(B1, P, 1:ns, mf)
            mul!(K, B1, iF)
            gather!(Kl, K, lags, 1:ny)
            gather!(Pz, P, mf, lags)
            gather!(M, P, lags, lags)
            mul!(M, Kl, Pz, -1.0, 1.0)
            mul!(TM, TL, M)
            for i in 1:np
                dF, dP, dK, dM = slice(DF, i), slice(DP, i), slice(DK, i), slice(DM, i)
                for k in 1:ny, l in 1:ny
                    dF[l, k] = dP[mf[l], mf[k]] + D.DH[l, k, i]
                end
                mul!(slice(WF, i), iF, dF)
                gather!(B1, dP, 1:ns, mf)
                mul!(B1, K, dF, -1.0, 1.0)
                mul!(dK, B1, iF)
                gather!(dM, dP, lags, lags)
                gather!(dKl, dK, lags, 1:ny)
                gather!(dPz, dP, mf, lags)
                mul!(dM, dKl, Pz, -1.0, 1.0)
                mul!(dM, Kl, dPz, -1.0, 1.0)
            end
            if full
                second_derivatives_of_gain!(D2K, D2F, D2iF, D2P, D, D2TL, DTL, dT, dT2, dOm2, DP, DK, WF, DM, P, M, TM, TL, K, iF, mf, lags)
            end
            for i in 1:np
                dP = slice(DP, i)
                mul!(A1, TL, slice(DM, i))
                mul!(dP, A1, TL')
                if dT[i]
                    mul!(A2, TM, slice(DTL, i)')       # T M DT'
                    add_symmetrized!(dP, A2)
                end
                dOm[i] && (dP .+= slice(D.DOm, i))
            end
            mul!(P, TM, TL')
            P .+= Om
        end
        # the state and the likelihood
        mul!(iFv, iF, v)
        copyto!(u, a)
        mul!(u, K, v, 1.0, 1.0)
        counted = t > presample
        for i in 1:np
            dv = view(Dv, :, i)
            for k in 1:ny
                dv[k] = -Da[mf[k], i] - D.Dys[k, i]
            end
            d = view(dtmp, :, i)
            copyto!(d, view(Da, :, i))
            mul!(d, slice(DK, i), v, 1.0, 1.0)
            mul!(d, K, dv, 1.0, 1.0)
            W = slice(WF, i)
            s = 0.0
            for k in 1:ny
                s += W[k, k] + 2*dv[k]*iFv[k]
                # v' F^-1 DF F^-1 v
                q = 0.0
                for l in 1:ny
                    q += W[k, l]*iFv[l]
                end
                s -= v[k]*q
            end
            scores[t, i] = s/2
            counted && (gradient[i] += s/2)
        end
        if full
            second_derivatives_of_state!(Hess, D2a, D, dT, dT2, D2K, D2F, D2iF, DF, DK, WF, Dv, dtmp, v, iFv, u, w, iF, T, K, mf, counted)
        elseif second && counted
            G = iF*Dv
            for j in 1:np, i in j:np
                s = 2*dot(view(Dv, :, i), view(G, :, j))
                for l in 1:ny, k in 1:ny
                    s += WF[k, l, i]*WF[l, k, j]
                end
                Hess[i, j] += s/2
            end
        end
        for i in 1:np
            da = view(Da, :, i)
            mul!(da, T, view(dtmp, :, i))
            dT[i] && mul!(da, slice(D.DT, i), u, 1.0, 1.0)
        end
        counted && (loglik -= (logdetF + dot(v, iFv) + ny*log(2π))/2)
        mul!(a, T, u)
        if !steady
            steady = !(maximum(k -> abs(K[k] - oldK[k]), eachindex(K)) > riccati_tol)
            copyto!(oldK, K)
        end
    end
    return LikelihoodDerivatives(loglik, gradient, scores, second ? Matrix(Symmetric(Hess, :L)) : Hess)
end

nonzero_columns(T, DT) = [j for j in axes(T, 2) if any(!iszero, view(T, :, j)) || any(!iszero, view(DT, :, j, :))]

function symmetrize!(A)
    @inbounds for j in axes(A, 2), i in 1:j-1
        A[i, j] = A[j, i] = (A[i, j] + A[j, i])/2
    end
    return A
end

# B = A[rows, columns]
function gather!(B, A, rows, columns)
    @inbounds for (j, c) in enumerate(columns), (i, r) in enumerate(rows)
        B[i, j] = A[r, c]
    end
    return B
end

# the inverse and the log determinant of the variance of the forecast error as kalman_filter.m computes them, nothing if it is badly conditioned
function invert_forecast_variance(F::Matrix{Float64}, kalman_tol::Float64)
    if !(matlab_rcond(F) < kalman_tol)
        return inv(F), log(det(F))
    end
    any(i -> F[i, i] < kalman_tol, axes(F, 1)) && return nothing
    s = sqrt.(diag(F))
    G = F ./ (s*s')
    matlab_rcond(G) < kalman_tol && return nothing
    return inv(G) ./ (s*s'), log(det(G)) + 2*sum(log, s)
end

# computeD2Kalman of computeDLIK.m: the second derivatives of F, of its inverse, of the gain and of the variance of the next prediction
function second_derivatives_of_gain!(D2K, D2F, D2iF, D2P, D, D2TL, DTL, dT, dT2, dOm2, DP, DK, WF, DM, P, M, TM, TL, K, iF, mf, lags)
    np = length(dT)
    ns, nl = size(TL)
    Pzt = P[:, mf]
    PzL = P[mf, lags]
    KL = K[lags, :]
    DPzt = [DP[:, mf, i] for i in 1:np]
    DPzL = [DP[mf, lags, i] for i in 1:np]
    DKL = [DK[lags, :, i] for i in 1:np]
    # T times the derivatives of the updated variance
    TD = zeros(ns, nl, np)
    for i in 1:np
        mul!(slice(TD, i), TL, slice(DM, i))
    end
    DTM = [dT[i] ? DTL[:, :, i]*M : zeros(0, 0) for i in 1:np]
    diF = [-(slice(WF, i)*iF) for i in 1:np]
    ny = length(mf)
    B1, A1, A2, A3, d2KL, d2Pz = zeros(ns, ny), zeros(nl, nl), zeros(ns, nl), zeros(ns, ns), zeros(nl, ny), zeros(ny, nl)
    p = 0
    for i in 1:np, j in 1:i
        p += 1
        d2P = slice(D2P, p)
        d2F = slice(D2F, p)
        d2F .= view(d2P, mf, mf) .+ slice(D.D2H, p)
        B = slice(WF, i)*slice(WF, j)*iF            # F^-1 DF_i F^-1 DF_j F^-1
        d2iF = slice(D2iF, p)
        d2iF .= B .+ B' .- iF*d2F*iF
        d2K = slice(D2K, p)
        gather!(B1, d2P, 1:ns, mf)
        mul!(d2K, B1, iF)
        mul!(d2K, Pzt, d2iF, 1.0, 1.0)
        mul!(d2K, DPzt[j], diF[i], 1.0, 1.0)
        mul!(d2K, DPzt[i], diF[j], 1.0, 1.0)
        # the second derivative of the updated variance of the lagged variables
        gather!(A1, d2P, lags, lags)
        gather!(d2KL, d2K, lags, 1:ny)
        gather!(d2Pz, d2P, mf, lags)
        mul!(A1, d2KL, PzL, -1.0, 1.0)
        mul!(A1, KL, d2Pz, -1.0, 1.0)
        mul!(A1, DKL[i], DPzL[j], -1.0, 1.0)
        mul!(A1, DKL[j], DPzL[i], -1.0, 1.0)
        mul!(A2, TL, A1)
        mul!(d2P, A2, TL')
        dOm2[p] && (d2P .+= slice(D.D2Om, p))
        dT2[p] || dT[i] || dT[j] || continue
        fill!(A3, 0.0)
        dT2[p] && mul!(A3, TM, slice(D2TL, p)', 1.0, 1.0)
        dT[i] && mul!(A3, slice(TD, j), slice(DTL, i)', 1.0, 1.0)
        dT[j] && mul!(A3, slice(TD, i), slice(DTL, j)', 1.0, 1.0)
        dT[i] && dT[j] && mul!(A3, DTM[i], slice(DTL, j)', 1.0, 1.0)
        add_symmetrized!(d2P, A3)
    end
    return nothing
end

# the terms of the full Hessian in computeDLIK.m for one period, and the second derivatives of the next prediction of the state
function second_derivatives_of_state!(Hess, D2a, D, dT, dT2, D2K, D2F, D2iF, DF, DK, WF, Dv, dtmp, v, iFv, u, w, iF, T, K, mf, counted)
    np = length(dT)
    ny = length(v)
    # F^-1 DF_i F^-1 v
    WFv = zeros(ny, np)
    for i in 1:np
        mul!(view(WFv, :, i), slice(WF, i), iFv)
    end
    iFDv = iF*Dv
    d2v = zeros(ny)
    p = 0
    for i in 1:np, j in 1:i
        p += 1
        d2a = view(D2a, :, p)
        for k in 1:ny
            d2v[k] = -d2a[mf[k]] - D.D2ys[k, p]
        end
        if counted
            s = 0.0
            for l in 1:ny, k in 1:ny
                s += iF[k, l]*D2F[l, k, p] - WF[k, l, i]*WF[l, k, j] + v[k]*D2iF[k, l, p]*v[l]
            end
            for k in 1:ny
                s += 2*(Dv[k, i]*(iFDv[k, j] - WFv[k, j]) - WFv[k, i]*Dv[k, j] + iFv[k]*d2v[k])
            end
            Hess[i, j] += s/2
        end
        copyto!(w, d2a)
        mul!(w, slice(D2K, p), v, 1.0, 1.0)
        mul!(w, slice(DK, j), view(Dv, :, i), 1.0, 1.0)
        mul!(w, slice(DK, i), view(Dv, :, j), 1.0, 1.0)
        mul!(w, K, d2v, 1.0, 1.0)
        mul!(d2a, T, w)
        dT2[p] && mul!(d2a, slice(D.D2T, p), u, 1.0, 1.0)
        dT[j] && mul!(d2a, slice(D.DT, j), view(dtmp, :, i), 1.0, 1.0)
        dT[i] && mul!(d2a, slice(D.DT, i), view(dtmp, :, j), 1.0, 1.0)
    end
    return nothing
end

#############################################################################################
# The gradient alone: the multivariate filter backwards
#############################################################################################

"""
The derivatives of minus a log likelihood with respect to the elements of the matrices of the state space ([`multivariate_likelihood_adjoint`](@ref)):
`T`, `Om = R Q R'`, `H`, the constant `ys` of the observed variables and the initial variance `P` (`Om`, `H` and `P`: symmetric matrices, whose
elements count as independent). The derivative with respect to a parameter is the sum of the products with the derivatives of the matrices.
"""
struct StateSpaceAdjoint
    loglik::Float64
    T::Matrix{Float64}
    Om::Matrix{Float64}
    H::Matrix{Float64}
    ys::Vector{Float64}
    P::Matrix{Float64}
end

"""
    multivariate_likelihood_adjoint(Y, mf, H, T, Om, a, P, lags = axes(T, 2); presample = 0, kalman_tol = 1e-10, riccati_tol = 1e-6)
        -> StateSpaceAdjoint or nothing

The derivatives of the likelihood of [`multivariate_likelihood_derivatives`](@ref) with respect to the matrices of the state space, by one pass of the filter
and one pass back through its operations (reverse differentiation). The gradient with respect to any number of parameters costs a few
evaluations of the likelihood, where the recursions of MATLAB's computeDLIK.m carry the derivatives of every parameter forward. The two give the same
numbers up to rounding. `lags`: the columns of the transition matrix that can be different from zero, the only ones differentiated.
The two agree also after the switch to the steady state of the filter, whose gain is that of the last period before it. Dynare has no such routine.
`nothing` where the forecast error variance is badly conditioned.
"""
function multivariate_likelihood_adjoint(Y::AbstractMatrix, mf::Vector{Int}, H::AbstractMatrix, T::AbstractMatrix, Om::AbstractMatrix,
                                         a::AbstractVector, P::AbstractMatrix, lags::AbstractVector{Int} = axes(T, 2);
                                         presample::Int = 0, kalman_tol::Float64 = 1e-10,
                                         riccati_tol::Float64 = 1e-6)
    ny, nobs = size(Y)
    ns = size(T, 1)
    T = Matrix{Float64}(T)
    nl = length(lags)
    TL = T[:, lags]
    a, P = Vector{Float64}(a), Matrix{Float64}(P)
    # what the pass back needs: the forecast errors, the updated states, and for each period before the steady state F^-1, the gain and T M
    V, U = zeros(ny, nobs), zeros(ns, nobs)
    IF, KS, TMS = Matrix{Float64}[], Matrix{Float64}[], Matrix{Float64}[]
    F, B1, Kl, Pz, M = zeros(ny, ny), zeros(ns, ny), zeros(nl, ny), zeros(ny, nl), zeros(nl, nl)
    logdetF = 0.0
    loglik = 0.0
    last_period = nobs            # the last one before the steady state of the filter
    for t in 1:nobs
        v, u = view(V, :, t), view(U, :, t)
        for i in 1:ny
            v[i] = Y[i, t] - a[mf[i]]
        end
        if t <= last_period
            F .= view(P, mf, mf) .+ H
            f = invert_forecast_variance(F, kalman_tol)
            f === nothing && return nothing
            logdetF = f[2]
            gather!(B1, P, 1:ns, mf)
            K = B1*f[1]
            gather!(Kl, K, lags, 1:ny)
            gather!(Pz, P, mf, lags)
            gather!(M, P, lags, lags)
            mul!(M, Kl, Pz, -1.0, 1.0)
            TM = TL*M
            mul!(P, TM, TL')
            P .+= Om
            if t > 1 && !(maximum(k -> abs(K[k] - KS[end][k]), eachindex(K)) > riccati_tol)
                last_period = t
            end
            push!(IF, f[1])
            push!(KS, K)
            push!(TMS, TM)
        end
        copyto!(u, a)
        mul!(u, KS[end], v, 1.0, 1.0)
        t > presample && (loglik -= (logdetF + dot(v, IF[end], v) + ny*log(2π))/2)
        mul!(a, T, u)
    end
    # the pass back: xb is the derivative with respect to x
    Tb, Omb, Hb, ysb = zeros(ns, nl), zeros(ns, ns), zeros(ny, ny), zeros(ny)
    ab, ub, vb, w, q = zeros(ns), zeros(ns), zeros(ny), zeros(ny), zeros(ny)
    Pb, Kb, Fb = zeros(ns, ns), zeros(ns, ny), zeros(ny, ny)
    Mb, MbK, A1 = zeros(nl, nl), zeros(nl, ny), zeros(ns, nl)
    for t in nobs:-1:1
        steady = t > last_period
        k = min(t, last_period)
        iF, K = IF[k], KS[k]
        v, u = view(V, :, t), view(U, :, t)
        counted = t > presample
        mul!(w, iF, v)
        mul!(ub, T', ab)
        mul!(q, K', ub)
        for (j, l) in enumerate(lags), i in 1:ns
            Tb[i, j] += ab[i]*u[l]
        end
        for i in 1:ny
            vb[i] = q[i] + (counted ? w[i] : 0.0)
            ysb[i] -= vb[i]
        end
        if steady
            # the gain and F are those of the last period before
            for j in 1:ny, i in 1:ns
                Kb[i, j] += ub[i]*v[j]
            end
            counted && (Fb .+= (iF .- w .* w') ./ 2)
        else
            if t < last_period
                fill!(Fb, 0.0)
            elseif last_period < nobs
                # K = P Z' F^-1, for the periods in the steady state
                KbF = Kb*iF
                G = K'*KbF
                Fb .-= (G .+ G') ./ 2
            end
            counted && (Fb .+= (iF .- w .* w') ./ 2)
            Fb .-= (q .* w' .+ w .* q') ./ 2
            # P+ = T M T' + Om
            Omb .+= Pb
            mul!(Tb, Pb, TMS[k], 2.0, 1.0)
            mul!(A1, Pb, TL)
            mul!(Mb, TL', A1)
            # the pass back is stable on symmetric matrices only: rounding errors that aren't symmetric would grow from period to period
            symmetrize!(Mb)
            gather!(Kl, K, lags, 1:ny)
            mul!(MbK, Mb, Kl)
            mul!(Fb, Kl', MbK, 1.0, 1.0)
            symmetrize!(Fb)
            Hb .+= Fb
            fill!(Pb, 0.0)
            for (j, c) in enumerate(lags), (i, r) in enumerate(lags)
                Pb[r, c] += Mb[i, j]
            end
            for (j, c) in enumerate(mf)
                for (i, r) in enumerate(lags)
                    Pb[r, c] -= MbK[i, j]
                    Pb[c, r] -= MbK[i, j]
                end
                for i in 1:ns
                    Pb[i, c] += ub[i]*w[j]/2
                    Pb[c, i] += ub[i]*w[j]/2
                end
                for (i, r) in enumerate(mf)
                    Pb[r, c] += Fb[i, j]
                end
                if t == last_period && last_period < nobs
                    for i in 1:ns
                        Pb[i, c] += KbF[i, j]/2
                        Pb[c, i] += KbF[i, j]/2
                    end
                end
            end
        end
        copyto!(ab, ub)
        for i in 1:ny
            ab[mf[i]] -= vb[i]
        end
    end
    Tbar = zeros(ns, ns)
    Tbar[:, lags] = Tb
    return StateSpaceAdjoint(loglik, Tbar, Omb, Hb, ysb, Pb)
end

#############################################################################################
# The univariate filter
#############################################################################################

"""
    univariate_likelihood_derivatives(Y, mf, H, T, Om, a, P, D; presample = 0, kalman_tol = 1e-10, riccati_tol = 1e-6,
                                      hessian = :none) -> LikelihoodDerivatives

The same derivatives as [`multivariate_likelihood_derivatives`](@ref) with the univariate Kalman filter (Durbin and Koopman, 2012, section 6.4),
which accepts missing observations and leaves out the observations whose forecast error has a variance below `kalman_tol`. With correlated measurement
errors these go into the state vector, as in matlab/estimation/dsge_likelihood.m. A negative variance: `NaN` in every result.

Ported from matlab/kalman/likelihood/univariate_kalman_filter.m, univariate_kalman_filter_ss.m, univariate_computeDLIK.m and
univariate_computeDstate.m (Dynare 7.2). The difference on the presample is the same as in the multivariate filter.
"""
function univariate_likelihood_derivatives(Y::AbstractMatrix, mf::Vector{Int}, H::AbstractMatrix, T::AbstractMatrix, Om::AbstractMatrix,
                                           a::AbstractVector, P::AbstractMatrix, D::StateSpaceDerivatives; presample::Int = 0,
                                           kalman_tol::Float64 = 1e-10, riccati_tol::Float64 = 1e-6, hessian::Symbol = :none)
    ny = size(Y, 1)
    np = size(D.DT, 3)
    pairs = hessian == :full ? npairs(np) : 0
    options = (presample, kalman_tol, riccati_tol, hessian)
    if all(abs(H[i, j]) < 1e-14 for i in 1:ny, j in 1:ny if i != j)
        return univariate_derivatives(Y, [(m, 0) for m in mf], Vector{Float64}(diag(H)), [D.DH[i, i, k] for i in 1:ny, k in 1:np],
                                      [D.D2H[i, i, p] for i in 1:ny, p in 1:pairs], Matrix{Float64}(T), Matrix{Float64}(Om),
                                      Vector{Float64}(a), Matrix{Float64}(P), D, options...)
    end
    # the measurement errors at the end of the state vector
    append_block(A, B) = cat(A, B; dims = (1, 2))
    zero_block = zeros(ny, ny)
    blocks(A) = isempty(A) ? A : cat((append_block(slice(A, k), zero_block) for k in axes(A, 3))...; dims = 3)
    blocks(A, B) = isempty(A) ? A : cat((append_block(slice(A, k), slice(B, k)) for k in axes(A, 3))...; dims = 3)
    D1 = StateSpaceDerivatives(DT = blocks(D.DT), DOm = blocks(D.DOm, D.DH), DH = D.DH, DP = blocks(D.DP, D.DH), Dys = D.Dys,
                               D2T = blocks(D.D2T), D2Om = blocks(D.D2Om, D.D2H), D2H = D.D2H, D2P = blocks(D.D2P, D.D2H), D2ys = D.D2ys)
    n0 = size(T, 1)
    return univariate_derivatives(Y, [(m, n0 + i) for (i, m) in enumerate(mf)], zeros(ny), zeros(ny, np), zeros(ny, pairs),
                                  append_block(T, zero_block), append_block(Om, H), [a; zeros(ny)], append_block(P, H), D1, options...)
end

# the recursions; `z`: the positions of the one or two states whose sum is each observed variable; `h`, `Dh`, `D2h`: the variances of the
# uncorrelated measurement errors and their derivatives. `a` and `P` are changed
function univariate_derivatives(Y::AbstractMatrix, z::Vector{Tuple{Int, Int}}, h::Vector{Float64}, Dh::Matrix{Float64}, D2h::Matrix{Float64},
                                T::Matrix{Float64}, Om::Matrix{Float64}, a::Vector{Float64}, P::Matrix{Float64}, D::StateSpaceDerivatives,
                                presample::Int, kalman_tol::Float64, riccati_tol::Float64, hessian::Symbol)
    ny, nobs = size(Y)
    ns = size(T, 1)
    np = size(D.DT, 3)
    full = hessian == :full
    second = hessian != :none
    pairs = full ? npairs(np) : 0
    dT, dOm = nonzero_slices(D.DT), nonzero_slices(D.DOm)
    dT2 = full ? nonzero_slices(D.D2T) : Bool[]
    dOm2 = full ? nonzero_slices(D.D2Om) : Bool[]
    DP = copy(D.DP)
    Da = zeros(ns, np)
    D2P = full ? copy(D.D2P) : zeros(0, 0, 0)
    D2a = zeros(full ? ns : 0, pairs)
    # the derivatives of the gain and of the variance for each observed variable, kept for the steady state of the filter
    DDK, DDF = zeros(ns, ny, np), zeros(ny, np)
    DD2K, DD2F = zeros(ns, full ? ny : 1, pairs), zeros(full ? ny : 1, pairs)
    DPZ, Dv, D2v = zeros(ns, np), zeros(np), zeros(pairs)
    PZ, K = zeros(ns), zeros(ns)
    gains, oldgains = fill(NaN, ns, ny), fill(Inf, ns, ny)
    PP = zeros(ns, ns)
    A1, A2 = zeros(ns, ns), zeros(ns, ns)
    a1, da1 = zeros(ns), zeros(ns, np)
    d2a1 = zeros(ns)
    gradient = zeros(np)
    scores = zeros(nobs, np)
    Hess = second ? zeros(np, np) : zeros(0, 0)
    failure() = LikelihoodDerivatives(NaN, fill(NaN, np), fill(NaN, nobs, np), fill(NaN, size(Hess)))
    pick(x, (i, j)) = j == 0 ? x[i] : x[i] + x[j]
    last_incomplete = something(findlast(t -> any(ismissing, view(Y, :, t)), 1:nobs), 0)
    loglik = 0.0
    steady = false
    for t in 1:nobs
        counted = t > presample
        PP .= (P .+ P') ./ 2
        position = 0
        for i in 1:ny
            ismissing(Y[i, t]) && continue
            position += 1
            zi = z[i]
            v = Float64(Y[i, t]) - pick(a, zi)
            for k in 1:ns
                PZ[k] = pick(view(PP, k, :), zi)
            end
            F = pick(PZ, zi) + h[i]
            if !(F > kalman_tol)
                F < 0 && return failure()
                continue
            end
            K .= PZ ./ F
            t > last_incomplete && (gains[:, position] .= K)
            for k in 1:np
                Dv[k] = -pick(view(Da, :, k), zi) - D.Dys[i, k]
            end
            if full
                for p in 1:pairs
                    D2v[p] = -pick(view(D2a, :, p), zi) - D.D2ys[i, p]
                end
            end
            DK, DF = view(DDK, :, position, :), view(DDF, position, :)
            q = full ? position : 1
            D2K, D2F = view(DD2K, :, q, :), view(DD2F, q, :)
            if !steady
                for k in 1:np
                    dP = slice(DP, k)
                    dpz = view(DPZ, :, k)
                    for l in 1:ns
                        dpz[l] = pick(view(dP, l, :), zi)
                    end
                    DF[k] = pick(dpz, zi) + Dh[i, k]
                    for l in 1:ns
                        DK[l, k] = dpz[l]/F - PZ[l]*DF[k]/F^2
                    end
                end
                if full
                    p = 0
                    for k in 1:np, j in 1:k
                        p += 1
                        d2P = slice(D2P, p)
                        for l in 1:ns
                            d2a1[l] = pick(view(d2P, l, :), zi)
                        end
                        D2F[p] = pick(d2a1, zi) + D2h[i, p]
                        for l in 1:ns
                            D2K[l, p] = d2a1[l]/F - (DPZ[l, k]*DF[j] + DPZ[l, j]*DF[k] + PZ[l]*D2F[p])/F^2 + 2*PZ[l]*DF[k]*DF[j]/F^3
                        end
                        # the variance after this observation
                        for m in 1:ns, l in 1:ns
                            d2P[l, m] -= d2a1[l]*K[m] + DPZ[l, k]*DK[m, j] + DPZ[l, j]*DK[m, k] + PZ[l]*D2K[m, p]
                        end
                    end
                end
                for k in 1:np
                    dP = slice(DP, k)
                    for m in 1:ns, l in 1:ns
                        dP[l, m] -= DPZ[l, k]*K[m] + PZ[l]*DK[m, k]
                    end
                end
            end
            for k in 1:np
                s = DF[k]/F + 2*Dv[k]*v/F - v^2*DF[k]/F^2
                scores[t, k] += s/2
                counted && (gradient[k] += s/2)
            end
            if full
                p = 0
                for k in 1:np, j in 1:k
                    p += 1
                    if counted
                        Hess[k, j] += (D2F[p]/F - DF[k]*DF[j]/F^2 + 2*D2v[p]*v/F + 2*Dv[k]*Dv[j]/F -
                                       2*v*(DF[k]*Dv[j] + Dv[k]*DF[j])/F^2 - v^2*D2F[p]/F^2 + 2*v^2*DF[k]*DF[j]/F^3)/2
                    end
                    for l in 1:ns
                        D2a[l, p] += D2K[l, p]*v + DK[l, j]*Dv[k] + DK[l, k]*Dv[j] + K[l]*D2v[p]
                    end
                end
            elseif second && counted
                for k in 1:np, j in 1:k
                    Hess[k, j] += (DF[k]*DF[j]/F^2 + 2*Dv[k]*Dv[j]/F)/2
                end
            end
            for k in 1:np, l in 1:ns
                Da[l, k] += DK[l, k]*v + K[l]*Dv[k]
            end
            counted && (loglik -= (log(F) + v^2/F + log(2π))/2)
            a .+= K .* v
            for m in 1:ns, l in 1:ns
                PP[l, m] -= PZ[l]*K[m]
            end
            for m in 1:ns, l in 1:m-1
                PP[l, m] = PP[m, l] = (PP[l, m] + PP[m, l])/2
            end
        end
        # the prediction for the next period (univariate_computeDstate.m)
        if full
            p = 0
            for k in 1:np, j in 1:k
                p += 1
                d2a = view(D2a, :, p)
                mul!(d2a1, T, d2a)
                dT[j] && mul!(d2a1, slice(D.DT, j), view(Da, :, k), 1.0, 1.0)
                dT[k] && mul!(d2a1, slice(D.DT, k), view(Da, :, j), 1.0, 1.0)
                dT2[p] && mul!(d2a1, slice(D.D2T, p), a, 1.0, 1.0)
                copyto!(d2a, d2a1)
                steady && continue
                d2P = slice(D2P, p)
                mul!(A1, T, d2P)
                mul!(d2P, A1, T')
                fill!(A2, 0.0)
                dT2[p] && mul!(A2, slice(D.D2T, p), PP, 1.0, 1.0)
                dT[j] && mul!(A2, slice(D.DT, j), slice(DP, k), 1.0, 1.0)
                dT[k] && mul!(A2, slice(D.DT, k), slice(DP, j), 1.0, 1.0)
                mul!(A1, A2, T')
                if dT[j] && dT[k]
                    mul!(A2, slice(D.DT, j), PP)
                    mul!(A1, A2, slice(D.DT, k)', 1.0, 1.0)
                end
                add_symmetrized!(d2P, A1)
                dOm2[p] && (d2P .+= slice(D.D2Om, p))
            end
        end
        mul!(da1, T, Da)
        for k in 1:np
            dT[k] && mul!(view(da1, :, k), slice(D.DT, k), a, 1.0, 1.0)
        end
        copyto!(Da, da1)
        mul!(a1, T, a)
        copyto!(a, a1)
        steady && continue
        mul!(A2, T, PP)                              # T P
        for k in 1:np
            dP = slice(DP, k)
            mul!(A1, T, dP)
            mul!(dP, A1, T')
            if dT[k]
                mul!(A1, A2, slice(D.DT, k)')
                add_symmetrized!(dP, A1)
            end
            dOm[k] && (dP .+= slice(D.DOm, k))
        end
        mul!(P, A2, T')
        P .+= Om
        if t > last_incomplete
            # as MATLAB's max, which ignores the NaN of an observation left out
            change = maximum(x -> isnan(x) ? -Inf : x, (abs(gains[k] - oldgains[k]) for k in eachindex(gains)))
            steady = !(change > riccati_tol)
            copyto!(oldgains, gains)
        end
    end
    return LikelihoodDerivatives(loglik, gradient, scores, second ? Matrix(Symmetric(Hess, :L)) : Hess)
end
