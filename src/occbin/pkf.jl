# OccBin piecewise Kalman filter (PKF) likelihood. Ported from Dynare 7.2 (Dynare Team, GPL-3+):
# estimation/dsge_likelihood.m (its OccBin set-up; lik_init 2 to 5: diffuse.jl), the OccBin branch of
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
# particles. Not supported either: two constraints, heteroskedastic shocks. See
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

"""
The arrays that one PKF update returns ([`OccbinPKFUpdate`](@ref)), reused between updates, and its
forecast error variance `F` and `PZ = P1 * ZZ'`, which the next period uses again.
"""
mutable struct OccbinPKFSlot
    a::Matrix{Float64}
    a1::Vector{Float64}
    P::Matrix{Float64}
    Pnext::Matrix{Float64}
    P1::Matrix{Float64}
    v::Vector{Float64}
    T::Matrix{Float64}
    R::Matrix{Float64}
    C::Vector{Float64}
    F::Matrix{Float64}
    PZ::Matrix{Float64}
end
OccbinPKFSlot(mm::Int, nexo::Int, pp::Int) =
    OccbinPKFSlot(zeros(mm, 2), zeros(mm), zeros(mm, mm), zeros(mm, mm), zeros(mm, mm), zeros(pp), zeros(mm, mm),
                  zeros(mm, nexo), zeros(mm), zeros(pp, pp), zeros(mm, pp))

"The observation equation of a period (`di`: the observed variables), and work arrays of its sizes."
struct OccbinPKFObserved
    di::Vector{Int}
    ZZ::Matrix{Float64}      # Z[di, :]
    HH::Matrix{Float64}      # H[di, di]
    ZP::Matrix{Float64}      # length(di) × states
    F::Matrix{Float64}
    PZ::Matrix{Float64}      # states × length(di)
    PZI::Matrix{Float64}
    v::Vector{Float64}
    iFv::Vector{Float64}
    LU::Matrix{Float64}      # the factorization of F, then its inverse
    ipiv::Vector{LinearAlgebra.BlasInt}
    sig::Vector{Float64}
    position::Vector{Int}    # ZZ[i, position[i]] = 1, the other elements of ZZ are 0
end
OccbinPKFObserved(Z::Matrix{Float64}, H::Matrix{Float64}, di::Vector{Int}) =
    OccbinPKFObserved(copy(di), Z[di, :], H[di, di], zeros(length(di), size(Z, 2)), zeros(length(di), length(di)),
                      zeros(size(Z, 2), length(di)), zeros(size(Z, 2), length(di)), zeros(length(di)), zeros(length(di)),
                      zeros(length(di), length(di)), zeros(LinearAlgebra.BlasInt, length(di)), zeros(length(di)),
                      Int[only(findall(!iszero, view(Z, i, :))) for i in di])

"""
Work arrays of the PKF likelihood (one evaluation). The first block describes the window (t-1, t) of
the period being updated: the inputs shared by all its updates ([`occbin_pkf_window!`](@ref)).
"""
mutable struct OccbinPKFWork
    a0::Vector{Float64}      # the updated state of t-1 and its variance
    P0::Matrix{Float64}
    a11::Vector{Float64}     # the prediction for t-1 and its variance
    P11::Matrix{Float64}
    T::Matrix{Float64}       # the matrices of t under the regimes guessed in t-1
    R::Matrix{Float64}
    C::Vector{Float64}
    first::OccbinPKFObserved
    second::OccbinPKFObserved
    first_error::Int         # 325 or 326: the forecast error variance of t-1
    L1::Matrix{Float64}
    Zv1::Vector{Float64}     # ZZ' * iF * v of t-1
    Y::Vector{Float64}       # the observed values of t
    updates::Int             # number of updates of the period so far
    slots::Vector{OccbinPKFSlot}
    previous::Int            # the slot of the update chosen in t-1 (0: t-1 wasn't updated here)
    lik::Union{Float64, ComplexF64}      # the likelihood contribution of the last occbin_kalman_update0!
    Q::Matrix{Float64}       # the covariance matrix of the shocks of the period being updated and of the next one:
    Qnext::Matrix{Float64}   # the model's Q, except with heteroskedastic_filter (occbin_period_shocks!)
    QQ0::Matrix{Float64}     # QQ (with Q, and with Qnext) and QRt for the shock matrix of the reference regime
    QQ0next::Matrix{Float64}
    QRt0::Matrix{Float64}
    lapack::Vector{Float64}  # work array of occbin_inverse!
    opts::OccbinSimulOptions # the solver's options, set again by each update
    base::Vector{OccbinRegime}       # the reference regime in three periods
    no_regimes::Vector{OccbinRegime} # no guess
    # of one update
    T2::Matrix{Float64}      # the matrices of t under the regime found by the solver
    R2::Matrix{Float64}
    C2::Vector{Float64}
    C0::Vector{Float64}      # zeros: the constant of the reference regime
    RQ::Matrix{Float64}
    QQ::Matrix{Float64}
    TP::Matrix{Float64}
    K::Matrix{Float64}
    L::Matrix{Float64}
    KP::Matrix{Float64}
    QRt::Matrix{Float64}
    r0::Vector{Float64}      # zeros
    r::Vector{Float64}
    r2::Vector{Float64}
    alphahat::Vector{Float64}   # the smoothed state of t-1 and the smoothed shocks of t
    etahat::Vector{Float64}
    shocks::Matrix{Float64}  # inputs of the solver
    endo_init::Vector{Float64}
    exo_pos::Vector{Int}
end
function OccbinPKFWork(mm::Int, nexo::Int, n_vars::Int, Z::Matrix{Float64}, H::Matrix{Float64})
    pp = size(Z, 1)
    v() = zeros(mm)
    M() = zeros(mm, mm)
    B() = zeros(mm, nexo)
    none = OccbinPKFObserved(Z, H, Int[])
    return OccbinPKFWork(v(), M(), v(), M(), M(), B(), v(), none, none, 0, M(), v(), zeros(pp), 0, [OccbinPKFSlot(mm, nexo, pp) for _ in 1:4],
                         0, 0.0, zeros(0, 0), zeros(0, 0), M(), zeros(0, 0), zeros(nexo, mm), Float64[], OccbinSimulOptions(), OccbinRegime[], OccbinRegime[],
                         M(), B(), v(), v(), B(), M(), M(), M(), M(), M(), zeros(nexo, mm), v(), v(), v(), v(), zeros(nexo),
                         zeros(3, nexo), zeros(n_vars), collect(1:nexo))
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
    Qvec::Union{Nothing, Array{Float64, 3}}   # heteroskedastic_filter: the matrix of each period (heteroskedastic.jl)
    H::Matrix{Float64}
    Z::Matrix{Float64}
    simul::OccbinSimulOptions
    options::OccbinLikelihoodOptions
    work::OccbinPKFWork      # work arrays of the likelihood: one task at a time
end

# the covariance matrix of the shocks of period t
occbin_shock_covariance(m, t::Integer) = m.Qvec === nothing ? m.Q : m.Qvec[:, :, t]

# heteroskedastic_filter: the covariance matrices of the shocks for the update of period t (MATLAB's Qt: the pages t and
# t + 1 of Qvec), and their products with the shock matrix of the reference regime
function occbin_period_shocks!(m::OccbinPKFModel, Qvec::Array{Float64, 3}, t::Int)
    w = m.work
    copyto!(w.Q, view(Qvec, :, :, t))
    copyto!(w.Qnext, view(Qvec, :, :, t + 1))
    mul!(w.QQ0, mul!(w.RQ, m.R0, w.Q), transpose(m.R0))
    mul!(w.QQ0next, mul!(w.RQ, m.R0, w.Qnext), transpose(m.R0))
    mul!(w.QRt0, w.Q, transpose(m.R0))
    return nothing
end

# minus twice the log density of a period, less a constant: complex where det(F) < 0 (an indefinite
# forecast error variance), as MATLAB's log(det(F)) (kalman_update_algo_1.m); the likelihood is then
# complex (dsge_likelihood.m, info 46) unless the filter fails later
const PKFLik = Union{Float64, ComplexF64}

# MATLAB's min of a vector (value and position): by absolute value if an element is complex
occbin_matlab_min(x::AbstractVector) = any(e -> e isa Complex, x) ? ((i = argmin(abs.(x))); (x[i], i)) : findmin(x)

"""
    occbin_rank_deficient(F, dF = det(F))

Whether `rank(F) < size(F, 1)`. `rank` counts the singular values above `n * eps * s[1]`; where the
determinant shows that the smallest one is far above this bound (it is at least `|det(F)| / s[1]^(n-1)`),
the singular values are not computed.
"""
function occbin_rank_deficient(F::Matrix{Float64}, dF::Float64 = det(F))
    n = size(F, 1)
    scale = norm(F)^n
    1e-280 < scale < 1e280 && abs(dF) > 1e-10 * scale && return false
    return rank(F) < n
end

"""
    occbin_kalman_update0!(m, slot, T, R, C) -> error_flag

Ported from the local function occbin_kalman_update0 of matlab/+occbin/kalman_update_algo_1.m:
the Kalman update of the second period of the window (`m.work`) with the matrices `T`, `R`, `C`, then
the smoother over the window. Returns an error code; the likelihood contribution is in `m.work.lik`, the
prediction of the state and its variance and the updated variance are in `slot` (`a1`, `P1`, `P`, and the
forecast errors `v`), the smoothed state of the first period and the smoothed shocks of the second
one in `m.work.alphahat` and `m.work.etahat`. (What MATLAB's function also computes and
kalman_update_algo_1.m doesn't use is left out: the updated state, the other smoothed values.)
"""
function occbin_kalman_update0!(m::OccbinPKFModel, slot::OccbinPKFSlot, T::Matrix{Float64}, R::Matrix{Float64}, C::Vector{Float64})
    w = m.work
    Q = w.Q
    # every product below is the same call on the same operands as in the expression beside it
    reference = occbin_same_bits(R, m.R0)                                # the products of m.R0 are already known
    QQ = reference ? w.QQ0 : mul!(w.QQ, mul!(w.RQ, R, Q), transpose(R))  # R * Q * transpose(R)
    a1 = mul!(slot.a1, T, w.a0)                                          # T * a + C
    a1 .+= C
    P1 = mul!(slot.P1, mul!(w.TP, T, w.P0), T')                          # T * P * T' + QQ
    P1 .+= QQ
    o = w.second
    r = w.r
    if isempty(o.di)
        w.lik = 0.0
        copyto!(slot.P, P1)
        fill!(r, 0.0)
    else
        nobs = length(o.di)
        if size(slot.F, 1) != nobs
            slot.F, slot.PZ = zeros(nobs, nobs), zeros(size(P1, 1), nobs)
        end
        ZZ, F, v = o.ZZ, slot.F, slot.v
        # ZZ selects elements: where the numbers are finite, the products with it are these elements (x * 1, plus
        # zeros), copied here; `+ 0.0` gives the zero of the product where the element is -0.0
        selects = occbin_all_finite(P1) && occbin_all_finite(a1)
        pos = o.position
        if selects                                                       # Y - ZZ * a, ZZ * P * ZZ' + H
            for (j, l) in enumerate(pos)
                v[j] = w.Y[j] - (a1[l] + 0.0)
                for (i, k) in enumerate(pos)
                    F[i, j] = (P1[k, l] + 0.0) + o.HH[i, j]
                end
            end
        else
            mul!(v, ZZ, a1)
            v .= w.Y .- v
            mul!(F, mul!(o.ZP, ZZ, P1), ZZ')
            F .+= o.HH
        end
        any(isnan, F) && return 325
        # det(F) and inv(F), which both factorize F unless it is triangular, with one factorization
        if istriu(F) || istril(F)
            dF = det(F)
            occbin_rank_deficient(F, dF) && return 326
            iF = inv(F)
        else
            factors = occbin_lu!(copyto!(o.LU, F), o.ipiv; check = false)
            dF = det(factors)
            occbin_rank_deficient(F, dF) && return 326
            iF = occbin_inverse!(factors, w.lapack)
        end
        quadratic = dot(mul!(o.iFv, transpose(iF), v), v)                # transpose(v) * iF * v
        if dF < 0
            w.lik = log(complex(dF)) + quadratic + nobs * log(2π)
        else
            w.lik = log(dF) + quadratic + nobs * log(2π)
        end
        if selects                                                       # P * ZZ'
            for (j, l) in enumerate(pos), i in axes(P1, 1)
                slot.PZ[i, j] = P1[i, l] + 0.0
            end
        else
            mul!(slot.PZ, P1, ZZ')
        end
        PZI = mul!(o.PZI, slot.PZ, iF)                                   # P * ZZ' * iF
        K = occbin_place_columns!(w.K, PZI, o)
        L = occbin_eye_minus!(w.L, K)
        slot.P .= P1 .- mul!(w.KP, K, P1)
        occbin_place_rows!(r, mul!(o.iFv, iF, v), o)                     # ZZ' * iF * v + L' * r
        r .+= mul!(w.r2, L', w.r0)
    end
    mul!(w.etahat, reference ? w.QRt0 : mul!(w.QRt, Q, transpose(R)), r)
    r2 = mul!(w.r2, T', r)
    # the first period
    mul!(r, w.L1', r2)
    isempty(w.first.di) || (r .= w.Zv1 .+ r)
    mul!(w.alphahat, w.P11, r)
    w.alphahat .= w.a11 .+ w.alphahat
    return 0
end

# whether two matrices have the same elements, bit for bit (0.0 and -0.0 differ)
occbin_same_bits(A::Matrix{Float64}, B::Matrix{Float64}) =
    A === B || (size(A) == size(B) && all(i -> A[i] === B[i], eachindex(A, B)))

function occbin_all_finite(A::Array{Float64})
    finite = true
    @inbounds @simd for i in eachindex(A)
        finite &= isfinite(A[i])
    end
    return finite
end

# A * ZZ and ZZ' * x, for ZZ = o.ZZ: the columns of A, the elements of x, in their places
function occbin_place_columns!(K::Matrix{Float64}, A::Matrix{Float64}, o::OccbinPKFObserved)
    occbin_all_finite(A) || return mul!(K, A, o.ZZ)
    fill!(K, 0.0)
    for (j, l) in enumerate(o.position), i in axes(A, 1)
        K[i, l] = A[i, j] + 0.0
    end
    return K
end
function occbin_place_rows!(r::Vector{Float64}, x::Vector{Float64}, o::OccbinPKFObserved)
    occbin_all_finite(x) || return mul!(r, o.ZZ', x)
    fill!(r, 0.0)
    for (j, l) in enumerate(o.position)
        r[l] = x[j] + 0.0
    end
    return r
end

# (a function of its own: a closure over a variable that its function assigns twice would box it)
occbin_negative_diagonal(F::Matrix{Float64}) = any(i -> F[i, i] < 0, axes(F, 1))

# L = I - K, with the operations of LinearAlgebra
function occbin_eye_minus!(L::Matrix{Float64}, K::Matrix{Float64})
    L .= .-K
    for i in axes(L, 1)
        L[i, i] += 1.0
    end
    return L
end

"""
Result of one PKF update (the outputs of kalman_update_algo_1.m that the filter uses). The arrays
belong to the model's work arrays: the filter copies them before the next period.
"""
mutable struct OccbinPKFUpdate      # mutable: passed around without a copy
    a::Matrix{Float64}            # mm × 2: the updated state at t and the prediction for t+1
    a1::Vector{Float64}           # the prediction for t and its variance P1
    P::Matrix{Float64}            # the variance of the updated state, and of the prediction for t+1
    Pnext::Matrix{Float64}
    P1::Matrix{Float64}
    v::Vector{Float64}            # the forecast errors of the observed variables of t
    T::Matrix{Float64}            # the matrices of t+1
    R::Matrix{Float64}
    C::Vector{Float64}
    regimes::Vector{OccbinRegime}
    error_flag::Int
    lik::PKFLik
end
OccbinPKFUpdate(s::OccbinPKFSlot, regimes, error_flag, lik) =
    OccbinPKFUpdate(s.a, s.a1, s.P, s.Pnext, s.P1, s.v, s.T, s.R, s.C, regimes, error_flag, lik)

occbin_pkf_failed(slot::OccbinPKFSlot, error_flag) = OccbinPKFUpdate(slot, OccbinRegime[], error_flag, Inf)

# a copy of the options that shares the arrays: the callers replace them, they don't write into them
occbin_copy_options(o::OccbinSimulOptions) =
    OccbinSimulOptions(ntuple(i -> getfield(o, i), Val(fieldcount(OccbinSimulOptions)))...)

# the same into the options `to`
@eval function occbin_copy_options!(to::OccbinSimulOptions, from::OccbinSimulOptions)
    $((:(to.$f = from.$f) for f in fieldnames(OccbinSimulOptions))...)
    return to
end

function occbin_pkf_solve(m::OccbinPKFModel, opts::OccbinSimulOptions)
    return occbin_solve_one_constraint(m.DM, m.difference, m.params, m.ys, opts)::OccbinSolution
end

# the solution for the likelihood, which reads the first two periods: its arrays are overwritten by the next call
occbin_pkf_solve!(m::OccbinPKFModel, opts::OccbinSimulOptions) =
    occbin_solve_one_constraint(m.DM, m.difference, m.params, m.ys, opts; reuse_output = true, used_periods = 2)::OccbinSolution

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
    opts = occbin_copy_options(m.simul)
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
    occbin_pkf_window!(m, a0, P0, a1, P1, v, Y, data_index)

Prepares the updates of a period: copies the updated state `a0`, `P0` and the prediction `a1`, `P1` of the
period before it into `m.work`, with that period's forecast errors `v`, the observations `Y` of the
period and the observed variables of the two (`data_index`), and computes what the smoother needs from
the first period of the window (the start of kalman_update_algo_1.m: it doesn't depend on the regimes).
"""
function occbin_pkf_window!(m::OccbinPKFModel, a0, P0, a1, P1, v, Y, data_index)
    w = m.work
    copyto!(w.a0, a0)
    copyto!(w.P0, P0)
    copyto!(w.a11, a1)
    copyto!(w.P11, P1)
    w.updates = 0
    di1, di2 = data_index
    w.first.di == di1 || (w.first = OccbinPKFObserved(m.Z, m.H, di1))
    w.second.di == di2 || (w.second = OccbinPKFObserved(m.Z, m.H, di2))
    resize!(w.Y, length(di2))
    for (i, j) in enumerate(di2)
        w.Y[i] = Y[j]
    end
    foreach(slot -> resize!(slot.v, length(di2)), w.slots)
    w.first_error = 0
    if isempty(di1)
        copyto!(w.L1, I)
        return nothing
    end
    o = w.first
    ZZ = o.ZZ
    if w.previous != 0
        # the update chosen in t-1 has computed these from the same P1 and ZZ, and has passed the two tests
        F, PZ = w.slots[w.previous].F, w.slots[w.previous].PZ
    else
        F = mul!(o.F, mul!(o.ZP, ZZ, w.P11), ZZ')
        F .+= o.HH
        if any(isnan, F)
            w.first_error = 325
            return nothing
        elseif occbin_rank_deficient(F)
            w.first_error = 326
            return nothing
        end
        PZ = mul!(o.PZ, w.P11, ZZ')
    end
    # sig = sqrt.(abs.(diag(F))), S = sig * sig', iF = inv(F ./ S) ./ S
    sig = o.sig
    for i in eachindex(sig)
        sig[i] = sqrt(abs(F[i, i]))
    end
    FS = o.LU
    for j in eachindex(sig), i in eachindex(sig)
        FS[i, j] = F[i, j] / (sig[i] * sig[j])
    end
    iF = istriu(FS) || istril(FS) ? inv(FS) : occbin_inverse!(occbin_lu!(FS, o.ipiv; check = true), w.lapack)
    for j in eachindex(sig), i in eachindex(sig)
        iF[i, j] /= sig[i] * sig[j]
    end
    if occbin_negative_diagonal(F)
        # MATLAB's sig = sqrt(diag(F)) is imaginary for a negative variance and sig' its conjugate:
        # inv(F./(sig*sig'))./(sig*sig') then has the sign of the elements that pair a negative
        # with a positive variance changed
        iF .*= sign.(diag(F)) * transpose(sign.(diag(F)))
    end
    PZI = mul!(o.PZI, PZ, iF)
    occbin_eye_minus!(w.L1, occbin_place_columns!(w.K, PZI, o))
    for (i, j) in enumerate(di1)
        o.v[i] = v[j]
    end
    occbin_place_rows!(w.Zv1, mul!(o.iFv, iF, o.v), o)
    return nothing
end

"""
    occbin_kalman_update_algo_1(m, regimes0; guess_regime = false)

Ported from matlab/+occbin/kalman_update_algo_1.m (Dynare 7.2): the PKF update of one period,
on the window (t-1, t) prepared by [`occbin_pkf_window!`](@ref). With `regimes0 === nothing` the first
pass uses the reference regime; otherwise it uses the matrices `T`, `R`, `C` of `m.work` (the regimes
guessed from the previous period). The regime is then found by guess and verify: smoothed shocks and
state feed the OccBin solver, whose regime gives new matrices, until the regime no longer changes.
"""
function occbin_kalman_update_algo_1(m::OccbinPKFModel, regimes0::Union{Nothing, Vector{OccbinRegime}};
                                     guess_regime::Bool = false)
    w = m.work
    rv = m.rv
    # a period makes at most two updates before the brute-force guesses, which come in pairs of which the
    # last two are compared (occbin_kalman_update_engine_core): four sets of arrays
    w.updates += 1
    slot = w.slots[w.updates <= 2 ? w.updates : 3 + iseven(w.updates)]
    w.first_error != 0 && return occbin_pkf_failed(slot, w.first_error)
    T2, R2, C2 = w.T, w.R, w.C
    if regimes0 === nothing
        # base regime for the second period (occbin.dynare_resolve with the base regime)
        T2, R2, C2 = m.T0, m.R0, w.C0
        regimes0 = w.base
    elseif guess_regime
        # matrices of the guessed regime, and the regimes it implies for the next two periods
        base = occbin_base_regime(1)
        T2, R2, C2 = occbin_regime_matrices(m, regimes0[1])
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
    error_flag = occbin_kalman_update0!(m, slot, T2, R2, C2)
    error_flag != 0 && return occbin_pkf_failed(slot, error_flag)
    opts = occbin_copy_options!(w.opts, m.simul)
    opts.SHOCKS = fill!(w.shocks, 0.0)
    opts.exo_pos = w.exo_pos
    opts.endo_init = fill!(w.endo_init, 0.0)
    occbin_set_solver_inputs!(w, rv)
    opts.init_regime = w.no_regimes
    if guess_regime
        opts_guess = occbin_copy_options(opts)
        opts_guess.init_regime = regimes0
        out = occbin_pkf_solve!(m, opts_guess)
        out.error_flag != 0 && (out = occbin_pkf_solve!(m, opts))
    else
        out = occbin_pkf_solve!(m, opts)
        if out.error_flag != 0
            opts_retry = occbin_copy_options(opts)
            opts_retry.init_regime = regimes0
            out = occbin_pkf_solve!(m, opts_retry)
        end
    end
    out.error_flag != 0 && return occbin_pkf_failed(slot, out.error_flag)
    regimes_ = out.regime_history
    niter = 1
    if regimes_[1] != regimes0[1]
        regime_hist = [regimes0[1]]
        lik_hist = PKFLik[w.lik]
        is_periodic = false
        while regimes_[1] != regimes0[1] && !is_periodic && out.error_flag == 0 &&
              niter <= m.options.max_number_of_iterations
            niter += 1
            T2, R2, C2 = occbin_solution_matrices!(w.T2, w.R2, w.C2, out, rv, 1)
            push!(regime_hist, regimes_[1])
            error_flag = occbin_kalman_update0!(m, slot, T2, R2, C2)
            error_flag != 0 && return occbin_pkf_failed(slot, error_flag)
            push!(lik_hist, w.lik)
            occbin_set_solver_inputs!(w, rv)
            opts.init_regime = [regimes_[1]]
            opts.periods = max(opts.periods, maximum(maximum(s) for reg in regimes_ for s in reg.regimestart))
            out = occbin_pkf_solve!(m, opts)
            if out.error_flag != 0
                opts_retry = occbin_copy_options(opts)
                opts_retry.init_regime = w.no_regimes
                out = occbin_pkf_solve!(m, opts_retry)
            end
            out.error_flag != 0 && return occbin_pkf_failed(slot, out.error_flag)
            regimes0 = regimes_
            regimes_ = out.regime_history
            k0 = occbin_find_regime(regime_hist, regimes_[1], niter - 1)
            is_periodic = k0 > 0
            if is_periodic
                # options_.occbin.filter.periodic_solution (true by default): project
                # conditional on the regime of the cycle with the smallest lik (the most likely)
                _, im = occbin_matlab_min(lik_hist[k0:end])
                opts.init_regime = [regime_hist[k0+im-1]]
                opts.periods = max(opts.periods, maximum(maximum(s) for reg in regimes0 for s in reg.regimestart))
                opts.maxit = 1
                out = occbin_pkf_solve!(m, opts)
                out.error_flag != 0 && return occbin_pkf_failed(slot, out.error_flag)
                regimes_ = out.regime_history
                T2, R2, C2 = occbin_solution_matrices!(w.T2, w.R2, w.C2, out, rv, 1)
                error_flag = occbin_kalman_update0!(m, slot, T2, R2, C2)
                error_flag != 0 && return occbin_pkf_failed(slot, error_flag)
            end
        end
    end
    error_flag = out.error_flag
    if error_flag == 0 && niter > m.options.max_number_of_iterations && regimes_[1] != regimes0[1]
        error_flag = 331
    end
    if error_flag == 0
        for (i, j) in enumerate(rv), t in 1:2
            slot.a[i, t] = (out.piecewise[t, j] + m.ys[j]) - m.ys[j]
        end
        regimes_ = regimes_[1:3]
    else
        w.lik = Inf
    end
    T, R, _ = occbin_solution_matrices!(slot.T, slot.R, slot.C, out, rv, 2)
    QQ = occbin_same_bits(R, m.R0) ? w.QQ0next : mul!(w.QQ, mul!(w.RQ, R, w.Qnext), transpose(R))
    mul!(slot.Pnext, mul!(w.TP, T, slot.P), transpose(T))
    slot.Pnext .+= QQ
    return OccbinPKFUpdate(slot, regimes_, error_flag, w.lik)
end

# the smoothed shocks and state of occbin_kalman_update0! as inputs of the solver
function occbin_set_solver_inputs!(w::OccbinPKFWork, rv::Vector{Int})
    for j in eachindex(w.etahat)
        w.shocks[1, j] = w.etahat[j]
    end
    for (i, j) in enumerate(rv)
        w.endo_init[j] = w.alphahat[i]
    end
    return nothing
end

# T, R, C = out.T[rv, rv, t], out.R[rv, :, t], out.C[rv, t]
function occbin_solution_matrices!(T, R, C, out::OccbinSolution, rv::Vector{Int}, t::Int)
    for (j, l) in enumerate(rv), (i, k) in enumerate(rv)
        T[i, j] = out.T[k, l, t]
    end
    for j in axes(R, 2), (i, k) in enumerate(rv)
        R[i, j] = out.R[k, j, t]
    end
    for (i, k) in enumerate(rv)
        C[i] = out.C[k, t]
    end
    return T, R, C
end

# the position of `regime` among the first `n` of `regimes`, 0 if it isn't there
function occbin_find_regime(regimes::Vector{OccbinRegime}, regime::OccbinRegime, n::Int)
    for k in 1:n
        regimes[k] == regime && return k
    end
    return 0
end

"""
    occbin_kalman_update_engine_core(update, regimes_, base = occbin_base_regime(1))

The control flow of matlab/+occbin/kalman_update_engine.m (Dynare 7.2), shared by the
multivariate update (kalman_update_algo_1.m, the PKF likelihood) and the univariate one
(kalman_update_algo_3.m, the OccBin smoother): a first update from the reference regime, a
second one from the regimes guessed in the previous period, and the better of the two; when
they find different regimes, the likelihood is their mixture. `update(regimes0, guess_regime)`
runs one update (`regimes0 === nothing`: from the reference regime) and returns a result with
fields `a`, `regimes`, `error_flag` and `lik`. Returns the chosen result, the error code and the
likelihood. `base` is the reference regime (an object to share).
"""
function occbin_kalman_update_engine_core(update, regimes_::Vector{OccbinRegime}, base::OccbinRegime = occbin_base_regime(1))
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
        if info2 == 0 && use !== nothing
            info0 = 0
            info1 = 0
            # (a variable of its own: captured by the comparison, `use`, which this function reassigns, is
            # boxed and the result type-unstable)
            guessed = use.regimes[1]
            if !any(==(guessed), regvec)
                push!(regvec, guessed)
                push!(likvec, use.lik)
            end
        end
        if info2 == 0 && use !== nothing && real(use.lik) < real(lik)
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
    occbin_kalman_update_engine(m, regimes_)

Ported from matlab/+occbin/kalman_update_engine.m (Dynare 7.2, multivariate filter): see
[`occbin_kalman_update_engine_core`](@ref), with the updates of kalman_update_algo_1.m on the window
prepared by [`occbin_pkf_window!`](@ref).
"""
function occbin_kalman_update_engine(m::OccbinPKFModel, regimes_::Vector{OccbinRegime})
    update = (regimes0, guess) -> occbin_kalman_update_algo_1(m, regimes0; guess_regime = guess)
    return occbin_kalman_update_engine_core(update, regimes_, m.DM.work.relaxed)
end

"""
    OccbinPKFModel(context; all_endogenous = false, nobs = 0)

The state space of the PKF at the current parameters: steady state, first-order solution and
its variance (reference regime), OccBin regime matrices, and the restricted state vector
(MATLAB's `dr.restrict_var_list` order: the observed variables, then the other state variables).
With `all_endogenous = true` (the OccBin smoother), the state vector is all endogenous variables
in declaration order. `nobs`: the number of observations, for the covariance matrices of the shocks of each period with
`heteroskedastic_filter` ([`heteroskedastic_covariances`](@ref)).
"""
function OccbinPKFModel(context::Context; all_endogenous::Bool = false, nobs::Int = 0)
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
    obs_ids = Int[symboltable[name].orderintype for name in context.work.observed_variables]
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
    R0, Q = DM.decruleb[rv, :], copy(model.Sigma_e)
    work = OccbinPKFWork(length(rv), size(DM.decruleb, 2), DM.n_vars, Z, H)
    mul!(work.QQ0, mul!(work.RQ, R0, Q), transpose(R0))
    mul!(work.QRt0, Q, transpose(R0))
    Qvec = heteroskedastic_covariances(context, Q, nobs)
    # one matrix for all periods: the same arrays; else those that occbin_period_shocks! fills
    work.Q, work.Qnext, work.QQ0next = Qvec === nothing ? (Q, Q, work.QQ0) : (copy(Q), copy(Q), copy(work.QQ0))
    append!(work.base, fill(DM.work.relaxed, 3))
    return OccbinPKFModel(DM, setup.difference, copy(context.work.params), ys, rv, DM.decrulea[rv, rv], R0, Q, Qvec, H, Z,
                          simul, options, work)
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
    m = OccbinPKFModel(context; nobs = size(observations, 2))
    obs_ids = m.rv[1:size(m.Z, 1)]
    # missing observations: NaN in Y, and the observed variables of each period in data_index
    # (MATLAB: missing_observations_kalman_filter.m)
    Y = Float64.(coalesce.(observations, NaN)) .- m.ys[obs_ids]
    pp, last = size(Y)
    mm = length(m.rv)
    nc = 1
    base = occbin_base_regime(nc)
    data_index = any(ismissing, observations) ? [findall(!ismissing, view(observations, :, t)) for t in 1:last] :
                 fill(collect(1:pp), last)            # (one vector for all periods: only read)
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
    # the matrices of the next period under the regimes found so far: the reference regime
    w = m.work
    copyto!(w.T, m.T0)
    copyto!(w.R, m.R0)
    fill!(w.C, 0.0)
    regimes_ = fill(base, last + 2)
    w.previous = 0
    regimes_t = [base, base]
    a0 = zeros(mm, last)
    a1 = zeros(mm, last)
    P0 = zeros(mm, mm, last)
    P1 = zeros(mm, mm, last)
    vv = zeros(pp, last)
    lik = zeros(last)
    lik_imag = zeros(last)
    first_period = 1
    Qvec = m.Qvec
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
        Qvec === nothing || occbin_period_shocks!(m, Qvec, t)
        if t == 1
            # the window (0, 1): no observation in period 0, whose updated state and prediction are those given
            occbin_pkf_window!(m, a, P, a, P, view(vv, :, 1), view(Y, :, 1), (Int[], data_index[1]))
        else
            occbin_pkf_window!(m, view(a0, :, t-1), view(P0, :, :, t-1), view(a1, :, t-1), view(P1, :, :, t-1),
                               view(vv, :, t-1), view(Y, :, t), (data_index[t-1], data_index[t]))
        end
        copyto!(regimes_t, 1, regimes_, t, 2)
        res, error_flag, l = occbin_kalman_update_engine(m, regimes_t)
        (error_flag != 0 || isinf(l)) && return trace ? (-Inf, nothing) : -Inf
        lik[t] = real(l)
        lik_imag[t] = imag(l)
        regimes_[t:t+2] = res.regimes
        copyto!(a0, (t - 1) * mm + 1, res.a, 1, mm)
        copyto!(a1, (t - 1) * mm + 1, res.a1, 1, mm)
        copyto!(a, 1, res.a, mm + 1, mm)
        for (i, j) in enumerate(data_index[t])
            vv[j, t] = res.v[i]
        end
        w.previous = findfirst(slot -> slot.P1 === res.P1, w.slots)::Int
        copyto!(w.T, res.T)
        copyto!(w.R, res.R)
        copyto!(w.C, res.C)
        copyto!(P0, (t - 1) * mm^2 + 1, res.P, 1, mm^2)
        copyto!(P1, (t - 1) * mm^2 + 1, res.P1, 1, mm^2)
        copyto!(P, res.Pnext)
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
