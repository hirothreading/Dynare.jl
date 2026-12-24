# The initial variances of the state with lik_init = 4 (the solution of the Riccati equation of the Kalman filter) and
# lik_init = 5 (Harvey_scale_factor on the unit roots, the unconditional variance of the stationary variables), for the
# likelihood, the smoothers and the OccBin piecewise Kalman filter.
# Ported from Dynare 7.2 (Dynare Team, GPL-3+): estimation/dsge_likelihood.m (section 3, cases 4 and 5; its stock text) and
# kalman/DsgeSmoother.m (section 3). The Riccati solver replaces the mex file kalman_steady_state (no source in the
# install). Parity test: test/parity/lik_init45.

"""
Why [`kalman_steady_state`](@ref) found no solution (`msg`).
"""
struct RiccatiError <: Exception
    msg::String
end
Base.showerror(io::IO, e::RiccatiError) = print(io, e.msg)

# An eigenvalue of the Riccati pencil this close to the unit circle counts as on it. Eigenvalues on the circle are double,
# and rounding moves them by about sqrt(eps()) (2e-8 on Smets and Wouters (2007)), at random inside or outside: without the
# tolerance the solver would succeed or fail from one parameter vector to the next.
const RICCATI_UNIT_CIRCLE = 1e-6

"""
    kalman_steady_state(T, QQ, Z, H) -> P

The stabilizing solution of the discrete algebraic Riccati equation of the Kalman filter,

    P = T P T' - T P Z' (Z P Z' + H)^-1 Z P T' + QQ,

the variance of the one-step ahead prediction of the state in the steady state of the filter (`y = Z a + eps`,
`a' = T a + eta`, `Var(eps) = H`, `Var(eta) = QQ`). Generalized Schur method on the extended pencil: no inverse of `H`
(zero without measurement errors) nor of `T` is needed. With `A = T'`, `B = Z'`, the pencil

    [A 0 B; QQ -I 0; 0 0 H] - s [I 0 0; 0 -A' 0; 0 -B' 0]

is compressed to size `2n` (orthogonal transformation that annihilates the last block of columns), its `n` eigenvalues
inside the unit circle are put first, and `P = U21 U11^-1` from the first `n` columns `[U11; U21]` of the right Schur
vectors. References: P. Van Dooren, "A generalized eigenvalue approach for solving Riccati equations", SIAM J. Sci.
Stat. Comput. 2 (1981); W. F. Arnold and A. J. Laub, "Generalized eigenproblem algorithms and software for algebraic
Riccati equations", Proc. IEEE 72 (1984).

Throws a [`RiccatiError`](@ref) where the equation has no stabilizing solution that can be computed: a singular pencil,
eigenvalues on the unit circle (a unit root that is not observed; an observed growth rate, whose level is not), a
singular `U11`. Takes the place of Dynare 7.2's mex file of the same name, called by estimation/dsge_likelihood.m and
kalman/DsgeSmoother.m.
"""
function kalman_steady_state(T::AbstractMatrix, QQ::AbstractMatrix, Z::AbstractMatrix, H::AbstractMatrix)
    n = size(T, 1)
    m = size(Z, 1)
    all(isfinite, T) && all(isfinite, QQ) && all(isfinite, H) ||
        throw(RiccatiError("the matrices of the state space are not finite"))
    M = zeros(2n + m, 2n + m)
    L = zeros(2n + m, 2n)
    M[1:n, 1:n] .= transpose(T)
    M[1:n, (2n + 1):end] .= transpose(Z)
    M[(n + 1):2n, 1:n] .= QQ
    M[(2n + 1):end, (2n + 1):end] .= H
    for i in 1:n
        M[n + i, n + i] = -1.0
        L[i, i] = 1.0
    end
    L[(n + 1):2n, (n + 1):2n] .= .-T
    L[(2n + 1):end, (n + 1):2n] .= .-Z
    F = qr!(M[:, (2n + 1):end])
    s = svdvals(F.R)
    s[end] > eps() * (2n + m) * s[1] || throw(RiccatiError("the extended matrix pencil is singular"))
    compress(X) = lmul!(F.Q', X)[(m + 1):end, :]
    S = try
        schur!(compress(M[:, 1:2n]), compress(L))
    catch e
        e isa LinearAlgebra.LAPACKException || rethrow()
        throw(RiccatiError("the QZ algorithm failed"))
    end
    any(i -> abs(abs(S.α[i]) - abs(S.β[i])) < RICCATI_UNIT_CIRCLE * abs(S.β[i]), eachindex(S.α)) &&
        throw(RiccatiError("the pencil has eigenvalues on the unit circle: no stabilizing solution"))
    stable = abs.(S.α) .< abs.(S.β)
    count(stable) == n ||
        throw(RiccatiError("the pencil has $(count(stable)) eigenvalues inside the unit circle, not $n (the size of the state vector)"))
    try
        ordschur!(S, stable)
    catch e
        e isa LinearAlgebra.LAPACKException || rethrow()
        throw(RiccatiError("the eigenvalues could not be reordered"))
    end
    all(i -> abs(S.α[i]) < abs(S.β[i]), 1:n) ||
        throw(RiccatiError("the reordered eigenvalues are no longer inside the unit circle"))
    U11 = S.Z[1:n, 1:n]
    lu11 = lu!(copy(U11); check = false)
    issuccess(lu11) && LinearAlgebra.LAPACK.gecon!('1', lu11.factors, opnorm(U11, 1)) > eps() ||
        throw(RiccatiError("a singular matrix was met in the computation of the solution"))
    P = S.Z[(n + 1):2n, 1:n] / lu11
    return (P + transpose(P)) / 2
end

"""
    set_riccati_solver!(context, value::Bool)

Whether `lik_init = 4` solves the Riccati equation of the Kalman filter ([`kalman_steady_state`](@ref); `true`, the
default). `false` behaves as a MATLAB Dynare 7.2 whose mex file `kalman_steady_state` can't be loaded, the case of the
macOS arm64 package (its mex file needs the symbol `sb02od_` of SLICOT, which no file of the package provides): the
likelihood then switches to `lik_init = 1` in every evaluation, and the smoother stops with an error. A Dynare.jl setting
for the comparison with that MATLAB (test/parity/lik_init45), not a MATLAB option.
"""
function set_riccati_solver!(context::Context, value::Bool)
    context.workspaces[:riccati_solver] = value
    return context
end

# kalman_steady_state with the setting of set_riccati_solver!
function riccati_variance(context::Context, T, R, Q, Z, H)
    get(context.workspaces, :riccati_solver, true) ||
        throw(RiccatiError("the solver of the Riccati equation is switched off (set_riccati_solver!)"))
    return kalman_steady_state(T, R * Q * transpose(R), Z, H)
end

"""
    matlab_state_order(context, state_ids) -> p

The permutation that puts the state vector `state_ids` (declaration indices) in MATLAB's order, that of the decision
rules (`dr.restrict_var_list`, matlab/estimation/dynare_estimation_init.m): `state_ids[p]`.
"""
matlab_state_order(context::Context, state_ids) =
    sortperm(invperm(first(dr_ordering(context.models[1])))[state_ids])

"""
    stationary_states(T) -> (stationary, nunit)

The positions of the state variables that don't load on the unit roots of the transition matrix `T`, and the number of
unit roots, with the tests of `lik_init = 5` in matlab/estimation/dsge_likelihood.m and matlab/kalman/DsgeSmoother.m:
eigenvalues with a modulus within 1e-7 of 1, sum of the moduli of the elements of their eigenvectors below 1e-5.
"""
function stationary_states(T::AbstractMatrix)
    e = eigen(Matrix(T))
    unit = findall(x -> abs(abs(x) - 1) < 1e-7, e.values)
    stationary = findall(i -> sum(abs, view(e.vectors, i, unit); init = 0.0) < 1e-5, axes(T, 1))
    return stationary, length(unit)
end

# the unconditional variance of the block `k` of the state vector (lyapunov_solver.m with qz_criterium = 1 + 1e-6)
unconditional_block(T, R, Q, k) = lyapunov_symmetric(T[k, k], R[k, :] * Q * transpose(R[k, :]))

"""
    likelihood_initial_variance(context, T, R, Q, Z, H, state_ids) -> P

The initial variance of the state vector `state_ids` (declaration indices) with `lik_init` 4 and 5 in the likelihood,
as matlab/estimation/dsge_likelihood.m (Dynare 7.2, section 3):

- `lik_init = 4`: the solution of the Riccati equation of the Kalman filter ([`kalman_steady_state`](@ref)); if there is
  none, a warning (once per context; MATLAB prints its message in every evaluation) and the variance of `lik_init = 1`,
  computed as MATLAB does with `qz_criterium = 1 + 1e-6`: zero variance along the unit roots.
- `lik_init = 5`: the unconditional variance of the stationary variables, and `Harvey_scale_factor`, meant for the
  variables that load on a unit root. MATLAB starts from `Harvey_scale_factor * eye(nunit)` (`nunit`: the number of unit
  roots) instead of the size of the state vector, and then assigns the block of the stationary variables, which makes
  the matrix grow with zeros. A nonstationary variable therefore gets `Harvey_scale_factor` only if it is one of the first
  `nunit` of the state vector (in MATLAB's order), otherwise **zero** variance; and if the last variables are
  nonstationary the matrix is too small and MATLAB stops in the Kalman filter (an error here too). A bug of Dynare,
  reproduced; the smoother (`eye(np)`) does what is meant ([`smoother_initial_variance`](@ref)).
"""
function likelihood_initial_variance(context::Context, T, R, Q, Z, H, state_ids)
    options = context.work.likelihood
    if options.lik_init == 4
        try
            return riccati_variance(context, T, R, Q, Z, H)
        catch e
            e isa RiccatiError || rethrow()
            # (Dynare's logger doesn't read maxlog)
            get(context.workspaces, :riccati_warning, false) ||
                @warn "lik_init = 4: I am not able to solve the Riccati equation ($(e.msg)), so I switch to lik_init = 1!"
            context.workspaces[:riccati_warning] = true
            return unconditional_block(T, R, Q, axes(T, 1))
        end
    end
    options.lik_init == 5 || error("lik_init = $(options.lik_init) has no variance here")
    n = size(T, 1)
    p = matlab_state_order(context, state_ids)
    stationary, nunit = stationary_states(T[p, p])
    size_P = max(nunit, maximum(stationary; init = 0))
    size_P == n ||
        error("lik_init = 5: the initial variance of the likelihood has size $size_P instead of $n, because the last " *
              "variables of the state vector are nonstationary (a bug of Dynare 7.2's dsge_likelihood.m, where MATLAB stops " *
              "in the Kalman filter); use diffuse_filter")
    P = zeros(n, n)
    for i in 1:nunit
        P[p[i], p[i]] = options.harvey_scale_factor
    end
    k = p[stationary]
    P[k, k] = unconditional_block(T, R, Q, k)
    return P
end

"""
    smoother_initial_variance(context, T, R, Q, Z, H) -> P

The initial variance of the state with `lik_init` 4 and 5 in the smoothers, as matlab/kalman/DsgeSmoother.m (Dynare
7.2, section 3): with 4 the solution of the Riccati equation, and an error if there is none (MATLAB has no fallback
there); with 5 `Harvey_scale_factor` for every variable that loads on a unit root, the unconditional variance for the
others, and no covariance between the two groups.
"""
function smoother_initial_variance(context::Context, T, R, Q, Z, H)
    options = context.work.likelihood
    if options.lik_init == 4
        try
            return riccati_variance(context, T, R, Q, Z, H)
        catch e
            e isa RiccatiError || rethrow()
            error("the smoother with lik_init = 4: the Riccati equation can't be solved ($(e.msg)), and, as in MATLAB, " *
                  "the smoother doesn't switch to lik_init = 1")
        end
    end
    options.lik_init == 5 || error("lik_init = $(options.lik_init) has no variance here")
    stationary, _ = stationary_states(T)
    P = options.harvey_scale_factor * Matrix{Float64}(I, size(T)...)
    P[stationary, stationary] = unconditional_block(T, R, Q, stationary)
    return P
end
