# OccBin piecewise-linear solver. Ported from matlab/+occbin/ (Dynare 7.2): solve_one_constraint.m,
# solve_two_constraints.m, mkdatap_anticipated_dyn.m, mkdatap_anticipated_2constraints_dyn.m,
# get_deriv.m, get_pq.m, map_regime.m and mkdata.m. Original code by the Dynare Team (GPL-3+),
# based on Guerrieri and Iacoviello's OccBin.
#
# The two solvers are kept as two functions, as in MATLAB, because they differ in small ways
# (the periodic-solution threshold test, how violations are counted); only the regime-matrix
# recursion is shared. MATLAB's persistent cache of solved regime sequences is reproduced as a
# cache in OccbinDM (one parameter vector): the matrices of the periods i..T_max depend only on
# the regimes of those periods, so they are computed once per regime sequence, with the same
# operations as without the cache (bit-identical results). The work arrays of the solver are in
# OccbinDM too: an OccbinDM can't be used by two tasks at the same time.

"""
Matrices of the model linearized at the reference steady state, for each regime: in the
notation of matlab/+occbin/get_deriv.m, `C` multiplies y(-1), `B` y(0), `A` y(+1), `J` the
shocks, and `D` is the residual at the reference steady state (the constant of a binding
regime). `regimes[k]` holds the matrices for the switch parameters in `switches[k]`
(e.g. `[1, 0]`: first constraint binding, second relaxed).
"""
struct OccbinRegimeMatrices
    C::Matrix{Float64}
    B::Matrix{Float64}
    A::Matrix{Float64}
    J::Matrix{Float64}
    D::Vector{Float64}
end

"One period of the piecewise solution: y(t) = T y(t-1) + R e(t) + C."
struct OccbinSS
    T::Matrix{Float64}
    R::Matrix{Float64}
    C::Vector{Float64}
end

"""
The solution of a period under a sequence of regimes, and those of the period before it, one for
each combination of binding constraints (`nothing` until needed): a tree over the regime sequences
read backwards from their last period.
"""
struct OccbinSSNode
    ss::OccbinSS
    previous::Vector{Union{Nothing, OccbinSSNode}}
end
occbin_ss_nodes(nc::Int) = Vector{Union{Nothing, OccbinSSNode}}(nothing, 2^nc)

"""
What tells the solver with one constraint up to which period the constraint may bind on a path that
follows the reference regime, without simulating it to the end ([`occbin_last_doubtful_period`](@ref)).
`states`: the variables with a nonzero column in the decision rule `A`; `response[k, j]`:
`A^k[variable, states[j]]` for `k = 1..horizon`; `margin`: how far the constraint's variable can move
from its steady state before the constraint binds (0: unknown), downwards if `below`; `rounding`: a
bound of the rounding errors, per unit of the largest state ([`occbin_rounding_bound`](@ref));
`reach[k]`: the largest sum of `abs.(response[l, :])` over `l >= k`; `deviation`: work array. It belongs to one `OccbinDM`, whose solver calls must all have the same
parameters, steady state and constraints (an `OccbinDM` is made for one parameter vector).
"""
mutable struct OccbinRelaxedBound          # mutable: passed around without a copy
    horizon::Int
    states::Vector{Int}
    response::Matrix{Float64}
    below::Bool
    margin::Float64
    rounding::Float64
    reach::Vector{Float64}
    deviation::Vector{Float64}
end

"""
Arrays that the OccBin solver reuses from one call to the next with the same `OccbinDM`. None of them
leaves the solver, except `relaxed`, and those of the solution (`piecewise`, `T`, `R`, `C`) with
`reuse_output = true` ([`occbin_solve_one_constraint`](@ref)).
"""
mutable struct OccbinSolverWork
    history::Matrix{Float64}                # variables × periods: the simulated path (see OccbinPath)
    ss::Vector{OccbinSS}                    # the solutions of periods 1..T_max (occbin_mkdatap)
    errvec::Vector{Float64}
    shock_impact::Vector{Float64}
    binding::Matrix{Bool}                   # the constraints along the path (OccbinDifference)
    relax::Matrix{Bool}
    err_binding::Matrix{Float64}
    err_relax::Matrix{Float64}
    binding_indicator::Vector{Bool}         # occbin_solve_one_constraint's variables of the same names
    binding_indicator_history::Vector{Vector{Bool}}
    max_err::Vector{Float64}
    regime_violates_constraint_in_expectation::Vector{Bool}
    number_of_periods_with_violations::Vector{Float64}
    piecewise::Matrix{Float64}
    T::Array{Float64, 3}
    R::Array{Float64, 3}
    C::Matrix{Float64}
    relaxed_bound::OccbinRelaxedBound       # horizon -1: not computed yet
    relaxed::OccbinRegime                   # the reference regime, shared by the regime histories
    regimes::Vector{OccbinRegime}           # the other regimes met, shared too (occbin_shared_regime!)
    regime::Vector{Bool}                    # the sequence of a regime and its starts (occbin_map_regime!)
    regime_start::Vector{Int}
    endo_init::Vector{Float64}
    lhs::Matrix{Float64}                    # of occbin_ss_from
    rhs::Matrix{Float64}
    c::Vector{Float64}
    ipiv::Vector{LinearAlgebra.BlasInt}
end
OccbinSolverWork(n_vars::Int, n_exo::Int) =
    OccbinSolverWork(zeros(n_vars, 0), OccbinSS[], zeros(n_exo), zeros(n_vars), Matrix{Bool}(undef, 0, 1),
                     Matrix{Bool}(undef, 0, 1), zeros(0, 1), zeros(0, 1), Bool[], Vector{Bool}[], Float64[], Bool[],
                     Float64[], zeros(0, 0), zeros(0, 0, 0), zeros(0, 0, 0), zeros(0, 0),
                     OccbinRelaxedBound(-1, Int[], zeros(0, 0), true, 0.0, 0.0, Float64[], Float64[]), occbin_base_regime(1),
                     OccbinRegime[], Bool[], Int[], Float64[], zeros(n_vars, n_vars), zeros(n_vars, n_vars + n_exo + 1),
                     zeros(n_vars), zeros(LinearAlgebra.BlasInt, n_vars))

mutable struct OccbinDM                    # mutable: passed around without a copy
    n_vars::Int
    n_exo::Int
    base::OccbinRegimeMatrices
    regimes::Dict{Vector{Int}, OccbinRegimeMatrices}  # binding pattern (one entry per constraint) => matrices
    decrulea::Matrix{Float64}   # first-order decision rule of the reference regime (get_pq.m)
    decruleb::Matrix{Float64}
    # the solutions of the periods i..T_max under each regime sequence met so far (see occbin_mkdatap):
    # the nodes of the last periods, T_max
    ss_cache::Vector{Union{Nothing, OccbinSSNode}}
    work::OccbinSolverWork
end
OccbinDM(n_vars, n_exo, base, regimes, decrulea, decruleb) =
    OccbinDM(n_vars, n_exo, base, regimes, decrulea, decruleb, occbin_ss_nodes(length(first(keys(regimes)))),
             OccbinSolverWork(n_vars, n_exo))

"""
The path that `occbin_mkdatap` simulates, periods × variables, in deviations from the steady state:
the `n_periods` columns of `history` from column `first` on. It lives in the work array of the
`OccbinDM`, which the next call of `occbin_mkdatap` overwrites: the solvers copy what they keep.
"""
struct OccbinPath <: AbstractMatrix{Float64}
    history::Matrix{Float64}
    first::Int
    n_periods::Int
end
Base.size(z::OccbinPath) = (z.n_periods, size(z.history, 1))
Base.@propagate_inbounds function Base.getindex(z::OccbinPath, t::Int, i::Int)
    @boundscheck checkbounds(z, t, i)
    return z.history[i, z.first+t-1]
end

"The path `path` in levels: the input of the constraints' difference function."
struct OccbinLevels <: AbstractMatrix{Float64}
    path::OccbinPath
    ys::Vector{Float64}
end
Base.size(Y::OccbinLevels) = size(Y.path)
Base.@propagate_inbounds Base.getindex(Y::OccbinLevels, t::Int, i::Int) = Y.path[t, i] + Y.ys[i]

"""
    occbin_get_deriv(context, ws, params, ys)

Ported from matlab/+occbin/get_deriv.m: the dynamic Jacobian at the steady state `ys` for the
parameters `params`, split into lag, current, lead and shock blocks, and the residual.
"""
function occbin_get_deriv(context::Context, ws::DynamicWs, params::Vector{Float64}, ys::Vector{Float64})
    ensure_model_functions!(context)
    model = context.models[1]
    n = model.endogenous_nbr
    y3 = repeat(ys, 3)
    x = zeros(model.exogenous_nbr)
    jacobian = Matrix(get_dynamic_jacobian!(ws, params, y3, x, ys, model, 2))
    return OccbinRegimeMatrices(jacobian[:, 1:n], jacobian[:, n .+ (1:n)], jacobian[:, 2n .+ (1:n)],
                                jacobian[:, 3n+1:end], copy(ws.residuals))
end

"""
    OccbinDM(context, constraints)

Regime matrices for every combination of binding constraints, and the decision rule of the
reference regime, evaluated at the current parameters (all switch parameters as calibrated) and
steady state. Assumes the first-order solution has been computed.
"""
function OccbinDM(context::Context, constraints::Vector{OccbinConstraint})
    model = context.models[1]
    results = context.results.model_results[1]
    ys = copy(results.trends.endogenous_steady_state)
    params = copy(context.work.params)
    ws = DynamicWs(context, order = 1)
    base = occbin_get_deriv(context, ws, params, ys)
    nc = length(constraints)
    regimes = Dict{Vector{Int}, OccbinRegimeMatrices}()
    for pattern in Iterators.product(ntuple(_ -> 0:1, nc)...)
        p = collect(pattern)
        any(p .== 1) || continue
        params_r = copy(params)
        for c in 1:nc
            p[c] == 1 && (params_r[constraints[c].switch_parameter] = 1.0)
        end
        regimes[p] = occbin_get_deriv(context, ws, params_r, ys)
    end
    A = zeros(model.endogenous_nbr, model.endogenous_nbr)
    B = zeros(model.endogenous_nbr, model.exogenous_nbr)
    make_A_B!(A, B, model, results)
    return OccbinDM(model.endogenous_nbr, model.exogenous_nbr, base, regimes, A, B)
end

"""
    occbin_map_regime(binding_indicator)

Ported from matlab/+occbin/map_regime.m: the sequence of regimes and the period in which each
starts, and an error code (1 if the binding regime is never left or binds at the end).
"""
function occbin_map_regime(binding_indicator::AbstractVector{Bool})
    regime = Bool[]
    regime_start = Int[]
    return regime, regime_start, occbin_map_regime!(regime, regime_start, binding_indicator)
end

# occbin_map_regime with the sequence and the starts written into given vectors; returns the error code
function occbin_map_regime!(regime::Vector{Bool}, regime_start::Vector{Int}, binding_indicator::AbstractVector{Bool})
    current = !isempty(binding_indicator) && binding_indicator[1]
    push!(empty!(regime), current)
    push!(empty!(regime_start), 1)
    # after the last binding period and the one that follows it, nothing changes
    for i in 2:min(occbin_last_binding(binding_indicator) + 1, length(binding_indicator))
        if binding_indicator[i] != current
            current = binding_indicator[i]
            push!(regime, current)
            push!(regime_start, i)
        end
    end
    error_flag = 0
    if regime[1] && length(regime_start) == 1
        error_flag = 1
    end
    if regime[end]
        error_flag = 1
    end
    return error_flag
end

# the last period in which the constraint binds, 0 if there is none (by blocks, which the compiler vectorizes)
function occbin_last_binding(binding_indicator::AbstractVector{Bool})
    i = length(binding_indicator)
    @inbounds while i >= 32
        found = false
        @simd for k in i-31:i
            found |= binding_indicator[k]
        end
        found && break
        i -= 32
    end
    @inbounds while i > 0 && !binding_indicator[i]
        i -= 1
    end
    return i
end

# the OccbinRegime of a sequence and its starts (one constraint; copied): the same object each time the regime is
# met with this OccbinDM (nothing writes into regimes)
function occbin_shared_regime!(w::OccbinSolverWork, regime::Vector{Bool}, regime_start::Vector{Int})
    for r in w.regimes
        r.regimestart[1] == regime_start && r.regime[1] == regime && return r
    end
    length(w.regimes) >= 64 && empty!(w.regimes)
    r = OccbinRegime([copy(regime)], [copy(regime_start)])
    push!(w.regimes, r)
    return r
end

# temp = -(M1)\[M2 M3 M4], split into T, R, C as in the mkdatap_* files; M1 is `w.lhs` (overwritten)
function occbin_ss_from(w::OccbinSolverWork, C::Matrix{Float64}, J::Matrix{Float64}, c::Vector{Float64})
    n, nx = size(C, 2), size(J, 2)
    lhs, rhs = w.lhs, w.rhs
    copyto!(rhs, 1, C, 1, length(C))
    copyto!(rhs, length(C) + 1, J, 1, length(J))
    copyto!(rhs, length(C) + length(J) + 1, c, 1, length(c))
    # what `lhs \ rhs` calls, in place
    if istril(lhs) || istriu(lhs)
        copyto!(rhs, lhs \ rhs)
    else
        ldiv!(occbin_lu!(lhs, w.ipiv; check = true), rhs)
    end
    T, R, C1 = Matrix{Float64}(undef, n, n), Matrix{Float64}(undef, n, nx), Vector{Float64}(undef, n)
    copyto!(T, 1, rhs, 1, n * n)
    copyto!(R, 1, rhs, n * n + 1, n * nx)
    copyto!(C1, 1, rhs, n * (n + nx) + 1, n)
    T .= .-T
    R .= .-R
    C1 .= .-C1
    return OccbinSS(T, R, C1)
end

"""
    occbin_lu!(A, ipiv; check)

`lu!(A; check)` with a given vector for the pivots: the same LAPACK call, without its allocations.
"""
function occbin_lu!(A::Matrix{Float64}, ipiv::Vector{LinearAlgebra.BlasInt}; check::Bool)
    n = LinearAlgebra.checksquare(A)
    length(ipiv) == n || throw(DimensionMismatch("occbin_lu!: $(length(ipiv)) pivots for a matrix of size $n"))
    check && LAPACK.chkfinite(A)
    info = Ref{LinearAlgebra.BlasInt}()
    ccall((LinearAlgebra.BLAS.@blasfunc(dgetrf_), LinearAlgebra.libblastrampoline), Cvoid,
          (Ref{LinearAlgebra.BlasInt}, Ref{LinearAlgebra.BlasInt}, Ptr{Float64}, Ref{LinearAlgebra.BlasInt},
           Ptr{LinearAlgebra.BlasInt}, Ref{LinearAlgebra.BlasInt}), n, n, A, max(1, n), ipiv, info)
    F = LU{Float64, Matrix{Float64}, Vector{LinearAlgebra.BlasInt}}(A, ipiv, info[])
    check && LinearAlgebra.checknonsingular(info[])
    return F
end

"""
    occbin_inverse!(F, work)

`inv!(F)` (LAPACK's `getri`) for the `LU` of [`occbin_lu!`](@ref), with a given vector for LAPACK's work array: the
same calls, without its allocations. Returns the inverse, in the arrays of `F`.
"""
function occbin_inverse!(F::LU{Float64, Matrix{Float64}, Vector{LinearAlgebra.BlasInt}}, work::Vector{Float64})
    LinearAlgebra.checknonsingular(F.info)
    A = F.factors
    n = size(A, 1)
    isempty(work) && resize!(work, 1)
    info = Ref{LinearAlgebra.BlasInt}()
    lwork = LinearAlgebra.BlasInt(-1)
    for i in 1:2                   # the first call returns the size of the work array
        ccall((LinearAlgebra.BLAS.@blasfunc(dgetri_), LinearAlgebra.libblastrampoline), Cvoid,
              (Ref{LinearAlgebra.BlasInt}, Ptr{Float64}, Ref{LinearAlgebra.BlasInt}, Ptr{LinearAlgebra.BlasInt},
               Ptr{Float64}, Ref{LinearAlgebra.BlasInt}, Ref{LinearAlgebra.BlasInt}), n, A, max(1, n), F.ipiv, work, lwork, info)
        info[] == 0 || throw(LinearAlgebra.LAPACKException(info[]))
        if i == 1
            lwork = LinearAlgebra.BlasInt(work[1])
            length(work) < lwork && resize!(work, lwork)
        end
    end
    return A
end

"""
    occbin_mkdatap(n_periods, DM, T_max, binding_indicator, exo_pos, shocks, init; bound = nothing, min_periods = 0)

Ported from matlab/+occbin/mkdatap_anticipated_dyn.m (one constraint: `binding_indicator` has
one column) and mkdatap_anticipated_2constraints_dyn.m (two constraints): the path for
`n_periods + 1` periods under the anticipated regime sequence, starting from `init`, with the
shocks `shocks` (for the variables `exo_pos`) in the first period. Returns the path (an
[`OccbinPath`](@ref) in the work arrays of `DM`, overwritten by the next call with the same `DM`) and the
per-period solutions for periods 1:T_max (a work array too).
With an [`OccbinRelaxedBound`](@ref) as `bound`, the path has at least `min_periods` periods and those of
the regimes of `binding_indicator`, and stops where the constraint doesn't bind in the rest of it.
"""
function occbin_mkdatap(n_periods::Int, DM::OccbinDM, T_max::Int, binding_indicator::AbstractVecOrMat{Bool},
                        exo_pos::Vector{Int}, shocks::AbstractVector{Float64}, init::AbstractVector{Float64};
                        bound::Union{Nothing, OccbinRelaxedBound} = nothing, min_periods::Int = 0)
    n_vars = DM.n_vars
    w = DM.work
    ss = occbin_period_solutions!(DM, T_max, binding_indicator)
    # MATLAB allocates n_periods + 1 columns, but the loop below writes column n_periods + 2 and
    # MATLAB grows the matrix: the path has n_periods + 1 periods, one per binding indicator entry
    # every column is written below; the array is reused between calls (one per OccbinDM), with some
    # more columns for occbin_shift_path!
    if size(w.history, 2) < n_periods + 2
        w.history = Matrix{Float64}(undef, n_vars, n_periods + 10)
    end
    history = w.history
    history[:, 1] = init
    errvec = fill!(w.errvec, 0.0)
    errvec[exo_pos] = shocks
    # first period: the shock arrives
    # (in place, with the operations in the order of `T*y + C + E*e`: same results)
    shock_impact = w.shock_impact
    h2 = view(history, :, 2)
    if 1 <= T_max
        mul!(h2, ss[1].T, view(history, :, 1))
        h2 .+= ss[1].C
        mul!(shock_impact, ss[1].R, errvec)
    else
        mul!(h2, DM.decrulea, view(history, :, 1))
        mul!(shock_impact, DM.decruleb, errvec)
    end
    h2 .+= shock_impact
    # column irfpos is the path's period irfpos - 1; `stop`: the last period to simulate
    stop = n_periods + 1
    first_check = bound === nothing ? 0 : max(T_max, min_periods, 1) + 1
    for irfpos in 2:n_periods+1
        if irfpos == first_check
            stop = irfpos - 1 + occbin_last_doubtful_period(bound, history, irfpos, n_periods + 2 - irfpos)
        end
        irfpos > stop && break
        h = view(history, :, irfpos+1)
        if irfpos <= T_max
            mul!(h, ss[irfpos].T, view(history, :, irfpos))
            h .+= ss[irfpos].C
        else
            mul!(h, DM.decrulea, view(history, :, irfpos))
        end
    end
    # the path, periods × variables (MATLAB: zdatalinear_)
    return OccbinPath(history, 2, stop), ss
end

"""
    occbin_last_doubtful_period(bound, history, t, n)

The last of the `n` periods after the one in column `t` of `history` in which the constraint may bind,
when they follow the reference regime (0: in none of them). As `y[t+k] = A^k y[t]`, the variable of the
constraint is `response[k, :]' * y[states]` away from its steady state, up to rounding errors of at most
`rounding * maximum(abs, y[states])` in that product and in the simulated path; a thousandth of the
margin (at least 1e-9 of the levels) is left for the levels, `y + ys` and `ys - level`. So, where this
function says that the constraint doesn't bind, the simulated path shows the same. `n` for a path with
NaN or Inf.
"""
function occbin_last_doubtful_period(bound::OccbinRelaxedBound, history::Matrix{Float64}, t::Int, n::Int)
    bound.margin > 0 || return n
    deviation = bound.deviation
    response = bound.response
    largest = 0.0
    for i in bound.states
        largest = max(largest, abs(history[i, t]))
    end
    limit = -0.999 * bound.margin + bound.rounding * largest
    # from the period on where reach[k] * largest, a bound of the deviation, stays within the limit (NaN: never),
    # there is nothing to compute (reach doesn't increase: bisection; 1e-9: the rounding of the sums)
    last = 0
    while last < n
        k = (last + n + 1) >> 1
        if (1 + 1e-9) * bound.reach[k] * largest < -limit
            n = k - 1
        else
            last = k
        end
    end
    fill!(view(deviation, 1:n), 0.0)
    for (j, i) in enumerate(bound.states)
        y = history[i, t]
        bound.below || (y = -y)
        @inbounds for k in 1:n
            deviation[k] += response[k, j] * y
        end
    end
    for k in n:-1:1
        deviation[k] > limit || return k
    end
    return 0
end

# the OccbinRelaxedBound of DM for paths of up to `horizon` periods, or nothing if the constraint isn't a
# comparison of one variable with a constant level
function occbin_relaxed_bound!(DM::OccbinDM, difference::OccbinDifference, params::Vector{Float64}, ys::Vector{Float64}, horizon::Int)
    threshold = difference.thresholds[1]
    threshold === nothing && return nothing
    bound = DM.work.relaxed_bound
    bound.horizon >= horizon && return bound
    return DM.work.relaxed_bound = occbin_relaxed_bound(DM.decrulea, threshold.variable, threshold.below,
                                                        threshold.level(params, ys)::Float64, ys, horizon + 20)
end

function occbin_relaxed_bound(A::Matrix{Float64}, variable::Int, below::Bool, level::Float64, ys::Vector{Float64}, horizon::Int)
    states = [j for j in axes(A, 2) if any(!iszero, view(A, :, j))]
    As = A[states, states]
    row = A[variable, states]              # row `variable` of A^k
    next = similar(row)
    response = Matrix{Float64}(undef, horizon, length(states))
    response[1, :] = row
    for k in 2:horizon
        for j in eachindex(next)
            x = 0.0
            for l in eachindex(row)
                x += row[l] * As[l, j]
            end
            next[j] = x
            response[k, j] = x
        end
        row, next = next, row
    end
    margin = below ? ys[variable] - level : level - ys[variable]
    # a margin of the size of the rounding of the levels proves nothing (NaN: false too)
    margin > 1e-6 * (abs(ys[variable]) + abs(level)) || (margin = 0.0)
    rounding = occbin_rounding_bound(As, response, size(A, 1), horizon)
    isfinite(rounding) || (margin = 0.0)
    reach = [sum(abs, view(response, k, :)) for k in 1:horizon]
    for k in horizon-1:-1:1
        reach[k] = max(reach[k], reach[k+1])
    end
    return OccbinRelaxedBound(horizon, states, response, below, margin, rounding, reach, zeros(horizon))
end

"""
    occbin_rounding_bound(As, response, n, horizon)

A bound, per unit of `y = maximum(abs, y[states])`, of the difference between the variable of the
constraint on the path simulated with `horizon` products `y = A * y` in floating point and
`response[k, :]' * y[states]` as computed. `As`: the rows and columns of `A` of the `states`; `n`: the size
of `A`. Each product is off by at most `u * abs.(A) * abs.(y)`, `u = n * eps()` (twice the usual bound, for
any order of the sums, with or without FMA). With `M` a bound of the norms of the powers of `As` up to
`horizon` (maximum absolute row sums), `a = max(1, norm of As)` and `S` the sum over k of
`sum(abs, response[k, :])`:
- the states of the simulated path are at most `2M * y` (when `horizon * M * a * u` is small), so that
  the errors of its products, each multiplied by the response of the periods left, add up to `4 M a S u * y`;
- the errors of the products that give `response` (a row times `As`) add up to `M a S u * y`, and the
  last product is off by `S u * y`.
The sum, `6 M a S u`, is doubled for the rounding of `M`, `a` and `S`. `Inf` when `horizon * M * a * u`
isn't small: nothing is known then.
"""
function occbin_rounding_bound(As::Matrix{Float64}, response::Matrix{Float64}, n::Int, horizon::Int)
    isempty(As) && return 0.0
    # A^k = (A^16)^q A^r: the largest norm of the factors
    power = Matrix{Float64}(I, size(As))
    next = similar(As)
    Mr = 1.0
    for _ in 1:15
        mul!(next, power, As)
        power, next = next, power
        Mr = max(Mr, opnorm(power, Inf))
    end
    A16 = power * As
    copyto!(power, I)
    Mq = 1.0
    for _ in 1:cld(horizon, 16)
        mul!(next, power, A16)
        power, next = next, power
        Mq = max(Mq, opnorm(power, Inf))
    end
    M = Mr * Mq
    a = max(1.0, opnorm(As, Inf))
    S = sum(abs, response)
    u = n * eps()
    return horizon * M * a * u < 1e-3 ? 12 * M * a * S * u : Inf
end

# the first period's T, R and C (of the reference regime without a binding period), into the arrays of
# the solution
function occbin_store_first_period!(SS_T, SS_R, SS_C, shock_period::Int, DM::OccbinDM, ss::Vector{OccbinSS}, first::Int = 1)
    n, nx = DM.n_vars, DM.n_exo
    offset = shock_period - 1
    T, R = first <= length(ss) ? (ss[first].T, ss[first].R) : (DM.decrulea, DM.decruleb)
    copyto!(SS_T, offset * n * n + 1, T, 1, n * n)
    copyto!(SS_R, offset * n * nx + 1, R, 1, n * nx)
    if first <= length(ss)
        copyto!(SS_C, offset * n + 1, ss[first].C, 1, n)
    else
        fill!(view(SS_C, :, shock_period), 0.0)
    end
    return nothing
end

"""
    occbin_period_solutions!(DM, T_max, binding_indicator)

The solutions of the periods 1..T_max under the regimes of `binding_indicator` (periods ×
constraints), from the last one backwards. That of period i depends on the regimes of periods
i..T_max only: it is computed the first time these regimes are met and looked up in `DM.ss_cache`
afterwards. Returns a work array of `DM`.
"""
function occbin_period_solutions!(DM::OccbinDM, T_max::Int, binding_indicator::AbstractVecOrMat{Bool})
    nc = size(binding_indicator, 2)
    w = DM.work
    ss = resize!(w.ss, max(T_max, 0))
    nodes = DM.ss_cache
    for i in T_max:-1:1
        k = 1
        for c in 1:nc
            binding_indicator[i, c] && (k += 1 << (c - 1))
        end
        node = nodes[k]
        if node === nothing
            solution = if i == T_max
                # last binding period: the regime that holds at T_max, followed by the reference regime
                M = DM.regimes[occbin_terminal_pattern(binding_indicator[T_max, :], nc)]
                mul!(w.lhs, M.A, DM.decrulea)                             # M.A * DM.decrulea + M.B
                w.lhs .+= M.B
                occbin_ss_from(w, M.C, M.J, M.D)
            else
                next = ss[i+1]
                p = Int.(binding_indicator[i, :])
                binds = any(p .== 1)
                M = binds ? DM.regimes[p] : DM.base
                mul!(w.lhs, M.A, next.T)                                  # M.B + M.A * next.T
                w.lhs .= M.B .+ w.lhs
                mul!(w.c, M.A, next.C)                                    # M.A * next.C (+ M.D)
                binds && (w.c .+= M.D)
                occbin_ss_from(w, M.C, M.J, w.c)
            end
            node = nodes[k] = OccbinSSNode(solution, occbin_ss_nodes(nc))
        end
        ss[i] = node.ss
        nodes = node.previous
    end
    return ss
end

# The regime at T_max, as MATLAB chooses it: with one constraint it binds; with two constraints
# mkdatap_anticipated_2constraints_dyn.m takes (1,0), (1,1), and otherwise (0,1).
function occbin_terminal_pattern(row::AbstractVector{Bool}, nc::Int)
    if nc == 1
        return [1]
    elseif row[1] && !row[2]
        return [1, 0]
    elseif row[1] && row[2]
        return [1, 1]
    else
        return [0, 1]
    end
end

"""
    occbin_mkdata(n_periods, decrulea, decruleb, exo_pos, shocks, init)

Ported from matlab/+occbin/mkdata.m: the linear (reference regime) simulation.
"""
function occbin_mkdata(n_periods::Int, decrulea::Matrix{Float64}, decruleb::Matrix{Float64},
                       exo_pos::Vector{Int}, shocks::Matrix{Float64}, init::Vector{Float64})
    n = size(decrulea, 1)
    history = zeros(n, n_periods + 1)
    history[:, 1] = init
    err_vec = zeros(size(decruleb, 2))
    for i in 2:n_periods+1
        if i <= size(shocks, 1) + 1
            err_vec[exo_pos] = shocks[i-1, :]
            history[:, i] = decrulea * history[:, i-1] + decruleb * err_vec
        else
            history[:, i] = decrulea * history[:, i-1]
        end
    end
    return copy(transpose(history[:, 2:end]))
end

# MATLAB's `zdatalinear_(1:end-1,:) = zdatalinear_(2:end,:); zdatalinear_(end,:) = T*zdatalinear_(end-1,:)'`:
# the path one period later, with one more column of the work array unless min_periods periods are enough
function occbin_shift_path!(DM::OccbinDM, z::OccbinPath, T::Matrix{Float64}, min_periods::Int = typemax(Int))
    n = z.n_periods
    min_periods <= 0 && return OccbinPath(z.history, z.first + 1, max(n - 1, 0))      # not used any more
    n > 1 || throw(BoundsError(z, (n - 1, :)))
    n > min_periods && return OccbinPath(z.history, z.first + 1, n - 1)
    last = z.first + n - 1
    history = z.history
    if size(history, 2) == last
        DM.work.history = history = hcat(history, Matrix{Float64}(undef, size(history, 1), last))
    end
    mul!(view(history, :, last + 1), T, view(history, :, last))
    return OccbinPath(history, z.first + 1, n)
end

const OCCBIN_NO_PATH = zeros(0, 0)
const OCCBIN_NO_MATRICES = zeros(0, 0, 0)

occbin_failed(error_flag) = OccbinSolution(zeros(0, 0), zeros(0, 0), OccbinRegime[], zeros(0, 0, 0),
                                           zeros(0, 0, 0), zeros(0, 0), error_flag)

# `A` if it has the given size, otherwise a new array
occbin_sized(A::Array{Float64, N}, dims::Vararg{Int, N}) where {N} = size(A) == dims ? A : Array{Float64, N}(undef, dims)

# the constraints along the path `z`, one row per period, in the work arrays of `DM`
function occbin_constraints!(DM::OccbinDM, difference::OccbinDifference, z::OccbinPath, params::Vector{Float64}, ys::Vector{Float64})
    w = DM.work
    n = size(z, 1)
    if size(w.binding, 1) < n
        w.binding = Matrix{Bool}(undef, n + 10, 1)
        w.relax = Matrix{Bool}(undef, n + 10, 1)
        w.err_binding = Matrix{Float64}(undef, n + 10, 1)
        w.err_relax = Matrix{Float64}(undef, n + 10, 1)
    end
    difference.fill!(w.binding, w.relax, w.err_binding, w.err_relax, OccbinLevels(z, ys), params, ys)
    return nothing
end

"""
    occbin_solve_one_constraint(DM, difference, params, ys, opts; reuse_output = false, used_periods = typemax(Int))

Ported from matlab/+occbin/solve_one_constraint.m (Dynare 7.2). Returns an `OccbinSolution`;
`error_flag` is 0, or MATLAB's code (310: loops between two regimes, 311: no convergence within
`maxit`, 312: the regime binds at the end of the horizon, 313: infinite loop of guesses).
With `reuse_output = true`, `piecewise`, `T`, `R` and `C` of the solution are work arrays of `DM`,
overwritten by the next such call (the likelihoods, which copy what they need), and `piecewise` may have
more rows than there are periods, the rows after them being of other calls. With `used_periods` the caller reads
only that many rows of `piecewise`: where the constraint is known not to bind any more, the path isn't simulated
further, and the other rows are not set (used if only the first period has shocks).
"""
function occbin_solve_one_constraint(DM::OccbinDM, difference::OccbinDifference, params::Vector{Float64},
                                     ys::Vector{Float64}, opts; reuse_output::Bool = false, used_periods::Int = typemax(Int))
    w = DM.work
    shocks_sequence = opts.SHOCKS
    n_periods = opts.periods
    curb_retrench = opts.curb_retrench
    max_iter = opts.maxit
    init_orig = opts.endo_init
    endo_init = copyto!(resize!(w.endo_init, length(init_orig)), init_orig)
    periodic_solution = opts.periodic_solution
    exo_pos = opts.exo_pos
    n_shocks_periods = size(shocks_sequence, 1)
    n_periods = max(n_periods, n_shocks_periods)
    nperiods_0 = max(opts.check_ahead_periods, n_periods - n_shocks_periods)
    max_check = opts.max_check_ahead_periods
    error_flag = 0
    # the periods of the path that the solution needs
    n_used = used_periods < n_periods && all(iszero, view(shocks_sequence, 2:n_shocks_periods, :)) ? used_periods : n_periods
    # the arrays of the solution: every element is written below
    zdatapiecewise = reuse_output && size(w.piecewise, 1) >= n_periods ? w.piecewise : Matrix{Float64}(undef, n_periods, DM.n_vars)
    SS_T = occbin_sized(reuse_output ? w.T : OCCBIN_NO_MATRICES, DM.n_vars, DM.n_vars, n_shocks_periods)
    SS_R = occbin_sized(reuse_output ? w.R : OCCBIN_NO_MATRICES, DM.n_vars, DM.n_exo, n_shocks_periods)
    SS_C = occbin_sized(reuse_output ? w.C : OCCBIN_NO_PATH, DM.n_vars, n_shocks_periods)
    if reuse_output
        w.piecewise, w.T, w.R, w.C = zdatapiecewise, SS_T, SS_R, SS_C
    end
    binding_indicator = w.binding_indicator
    occbin_set_indicator!(binding_indicator, vec(opts.init_binding_indicator))
    occbin_extend_indicator!(binding_indicator, nperiods_0 + 1)
    # initial guess of the regime history (MATLAB: opts_simul_.init_regime); as in MATLAB, the
    # returned history starts from the guess, so a guess longer than the shock sequence is kept
    regime_history_guess = opts.init_regime
    guess_history = !isempty(regime_history_guess)
    regime_history = Vector{OccbinRegime}(undef, max(n_shocks_periods, length(regime_history_guess)))
    regime_history[1:length(regime_history_guess)] = regime_history_guess
    zdatalinear = OccbinPath(w.history, 1, 0)
    SS = w.ss
    ss_first = 1                  # the first period of the path in SS, after the shifts of the path
    max_err = resize!(w.max_err, max_iter)
    regime_violates_constraint_in_expectation = resize!(w.regime_violates_constraint_in_expectation, max_iter)
    number_of_periods_with_violations = resize!(w.number_of_periods_with_violations, max_iter)
    # the binding indicator of each iteration
    binding_indicator_history = w.binding_indicator_history
    while length(binding_indicator_history) < max_iter
        push!(binding_indicator_history, Bool[])
    end
    for shock_period in 1:n_shocks_periods
        regime_change_this_iteration = true
        iter = 0
        nperiods_endogenously_increased = false
        guess_history_it = guess_history && shock_period <= length(regime_history_guess)
        is_periodic = false
        is_periodic_loop = false
        fill!(max_err, NaN)
        fill!(regime_violates_constraint_in_expectation, false)
        fill!(number_of_periods_with_violations, 0.0)
        merr = NaN
        error_code_period = 0
        while regime_change_this_iteration && iter < max_iter && !is_periodic && !is_periodic_loop
            iter += 1
            if binding_indicator[end] && nperiods_0 < max_check
                push!(binding_indicator, false)
                nperiods_0 += 1
                nperiods_endogenously_increased = true
                opts.debug && println("nperiods has been endogenously increased up to $nperiods_0.")
            elseif nperiods_0 >= max_check
                occbin_set_indicator!(binding_indicator, binding_indicator[1:Int(max_check)+1])
                binding_indicator[end] = false
            end
            occbin_extend_indicator!(binding_indicator, nperiods_0 + 1)
            if iter == 1 && guess_history_it
                guess = regime_history_guess[shock_period]
                regime = guess.regime[1]
                regime_start = guess.regimestart[1]
                binding_indicator .= regime[end]
                for ir in 1:length(regime)-1
                    last_period = regime_start[ir+1] - 1
                    # MATLAB grows the vector when the guess reaches beyond it
                    occbin_extend_indicator!(binding_indicator, last_period)
                    binding_indicator[regime_start[ir]:last_period] .= regime[ir]
                end
                nperiods_0 = length(binding_indicator) - 1
            end
            occbin_set_indicator!(binding_indicator_history[iter], binding_indicator)
            if occbin_last_binding(binding_indicator) > 0
                regime, regime_start = w.regime, w.regime_start
                error_code_period = occbin_map_regime!(regime, regime_start, binding_indicator)
                regime_history[shock_period] = occbin_shared_regime!(w, regime, regime_start)
            else
                regime, regime_start, error_code_period = w.relaxed.regime[1], w.relaxed.regimestart[1], 0
                regime_history[shock_period] = w.relaxed
            end
            if shock_period == 1 || any(!iszero, view(shocks_sequence, shock_period, :))
                # the path can stop where the constraint is known to stay relaxed, if the guess is relaxed to the end
                # (curb_retrench also looks at `relax` in the periods after); the solution needs its periods up to n_periods
                bound = regime[end] || curb_retrench ? nothing :
                        occbin_relaxed_bound!(DM, difference, params, ys, nperiods_0 + 1)
                zdatalinear, SS = occbin_mkdatap(nperiods_0, DM, regime_start[end] - 1, binding_indicator, exo_pos,
                                                 view(shocks_sequence, shock_period, :), endo_init;
                                                 bound = bound, min_periods = n_used - shock_period + 1)
                ss_first = 1
                occbin_store_first_period!(SS_T, SS_R, SS_C, shock_period, DM, SS)
                occbin_constraints!(DM, difference, zdatalinear, params, ys)
                n = length(binding_indicator)
                # the constraints are checked in periods 1 to end_periods; in the periods after them, none binds
                end_periods = !isinf(max_check) && max_check < n ? Int(max_check) : n
                end_periods <= nperiods_0 + 1 || throw(BoundsError(zdatalinear, (1:end_periods, :)))
                # after a path that stopped early, the guess and the constraint are relaxed
                end_periods = min(end_periods, size(zdatalinear, 1))
                regime_change_this_iteration, regime_violates_constraint_in_expectation[iter], max_err[iter] =
                    occbin_violations(w, binding_indicator, end_periods)
                number_of_periods_with_violations[iter] =
                    occbin_update_indicator!(binding_indicator, w, end_periods, curb_retrench)
                if iter > 1 && regime_change_this_iteration && !nperiods_endogenously_increased
                    is_periodic_loop_all = [binding_indicator_history[k] == binding_indicator for k in 1:iter-1]
                    is_periodic_loop = any(is_periodic_loop_all)
                    is_periodic_all = falses(iter - 1)
                    kiter = iter - 1
                    is_periodic_all[kiter] = binding_indicator_history[kiter] == binding_indicator &&
                        sum(binding_indicator_history[iter] .- binding_indicator) <= opts.periodic_solution_threshold
                    is_periodic = any(is_periodic_all)
                    is_periodic_strict = is_periodic
                    if is_periodic_loop && !is_periodic
                        if !opts.periodic_solution_strict &&
                           any(number_of_periods_with_violations[1:iter][.!regime_violates_constraint_in_expectation[1:iter]] .<=
                               opts.periodic_solution_threshold)
                            is_periodic = true
                            is_periodic_all = falses(length(is_periodic_loop_all))
                            is_periodic_all[1] = true
                        end
                    end
                    if is_periodic && periodic_solution
                        inx = collect(findfirst(is_periodic_all):iter)
                        inx1 = inx[.!regime_violates_constraint_in_expectation[inx]]
                        isempty(inx1) || (inx = inx1)
                        if is_periodic_strict || isempty(inx1)
                            merr, imerr = findmin(max_err[inx])
                        else
                            merr, imerr = findmin(number_of_periods_with_violations[inx])
                        end
                        inx = inx[imerr]
                        occbin_set_indicator!(binding_indicator, binding_indicator_history[inx])
                        if inx < iter
                            regime, regime_start = w.regime, w.regime_start
                            error_code_period = occbin_map_regime!(regime, regime_start, binding_indicator)
                            regime_history[shock_period] = occbin_shared_regime!(w, regime, regime_start)
                            zdatalinear, SS = occbin_mkdatap(nperiods_0, DM, regime_start[end] - 1, binding_indicator, exo_pos,
                                                             view(shocks_sequence, shock_period, :), endo_init)
                            occbin_store_first_period!(SS_T, SS_R, SS_C, shock_period, DM, SS)
                        end
                    end
                end
            else
                regime_change_this_iteration = false
                zdatalinear = occbin_shift_path!(DM, zdatalinear, DM.decrulea, n_used - shock_period + 1)
                ss_first += 1
                occbin_store_first_period!(SS_T, SS_R, SS_C, shock_period, DM, SS, ss_first)
            end
        end
        if regime_change_this_iteration
            if max_iter > opts.algo_truncation
                opts.debug && println("occbin solver:: period $shock_period::")
                if is_periodic
                    opts.debug && println("OccBin solver loops between two regimes.")
                    if !periodic_solution
                        return occbin_failed(310)
                    end
                else
                    opts.debug && println(is_periodic_loop ? "Did not converge -- infinite loop of guess regimes." :
                                          "Did not converge -- increase maxit.")
                    return occbin_failed(is_periodic_loop ? 313 : 311)
                end
            else
                occbin_set_indicator!(binding_indicator, binding_indicator_history[iter])
            end
        end
        if error_code_period != 0
            opts.debug && println("Increase nperiods.")
            return occbin_failed(312)
        end
        if shock_period <= n_used
            for i in eachindex(endo_init)
                endo_init[i] = zdatalinear[1, i]
                zdatapiecewise[shock_period, i] = endo_init[i]
            end
        end
        # the indicator one period later
        n = length(binding_indicator)
        copyto!(binding_indicator, 1, binding_indicator, 2, n - 1)
        binding_indicator[n] = false
    end
    for i in 1:DM.n_vars, t in 2:n_used-n_shocks_periods+1
        zdatapiecewise[n_shocks_periods+t-1, i] = zdatalinear[t, i]
    end
    linear = opts.piecewise_only ? OCCBIN_NO_PATH :
        occbin_mkdata(max(n_periods, n_shocks_periods), DM.decrulea, DM.decruleb, exo_pos,
                      shocks_sequence, init_orig)
    return OccbinSolution(zdatapiecewise, linear, regime_history, SS_T, SS_R, SS_C, error_flag)
end

# binding_indicator = source (a copy)
occbin_set_indicator!(binding_indicator::Vector{Bool}, source::AbstractVector{Bool}) =
    copyto!(resize!(binding_indicator, length(source)), source)

# binding_indicator with at least `n` periods: false in the new ones
function occbin_extend_indicator!(binding_indicator::Vector{Bool}, n::Int)
    n0 = length(binding_indicator)
    n0 < n && fill!(view(resize!(binding_indicator, n), n0+1:n), false)
    return binding_indicator
end

# Whether the constraints computed along the path (the work arrays of `w`) contradict the regimes of
# `binding_indicator` in periods 1 to end_periods, whether one of them binds where it is assumed
# relaxed, and the largest violation (MATLAB: max_err)
function occbin_violations(w::OccbinSolverWork, binding_indicator::Vector{Bool}, end_periods::Int)
    binding, relax = w.binding, w.relax
    violated = false
    relaxed = false
    max_err = 0.0
    for t in 1:end_periods
        if binding_indicator[t]
            if relax[t, 1]
                relaxed = true
                max_err = max(max_err, abs(w.err_relax[t, 1]))
            end
        elseif binding[t, 1]
            violated = true
            max_err = max(max_err, abs(w.err_binding[t, 1]))
        end
    end
    return violated || relaxed, violated, max_err
end

# The next guess of the regimes, in place: with binding and relaxed the constraints computed along the
# path (binding false and relaxed true after end_periods), (indicator | binding) & ~(indicator & relaxed),
# or with curb_retrench (indicator | binding) but for the last period to relax. Returns the sum over the
# periods of the indicator minus the first of these expressions (MATLAB: number_of_periods_with_violations).
function occbin_update_indicator!(binding_indicator::Vector{Bool}, w::OccbinSolverWork, end_periods::Int, curb_retrench::Bool)
    binding, relax = w.binding, w.relax
    n = length(binding_indicator)
    violations = 0
    last_relax = 0                 # the last period with `relax`, with the indicator, and with both
    last_indicator = 0
    last_both = 0
    for t in 1:min(n, end_periods)
        b = binding[t, 1]
        r = relax[t, 1]
        bi = binding_indicator[t]
        new = (bi | b) & !(bi & r)
        violations += bi - new
        if curb_retrench
            r && (last_relax = t)
            bi && (last_indicator = t)
            r & bi && (last_both = t)
            new = bi | b
        end
        binding_indicator[t] = new
    end
    # after end_periods: false, unless curb_retrench keeps the indicator
    for t in end_periods+1:n
        violations += binding_indicator[t]
    end
    curb_retrench || fill!(view(binding_indicator, end_periods+1:n), false)
    curb_retrench && last_both > 0 && last_relax >= last_indicator && (binding_indicator[last_both] = false)
    return violations
end

"""
    occbin_solve_two_constraints(DM, difference, params, ys, opts)

Ported from matlab/+occbin/solve_two_constraints.m (Dynare 7.2). Same output and error codes as
[`occbin_solve_one_constraint`](@ref).
"""
function occbin_solve_two_constraints(DM::OccbinDM, difference, params::Vector{Float64},
                                      ys::Vector{Float64}, opts)
    isempty(opts.init_regime) ||
        error("OccBin: an initial regime guess with two constraints is not supported yet")
    shocks_sequence = opts.SHOCKS
    n_periods = opts.periods
    curb_retrench = opts.curb_retrench
    max_iter = opts.maxit
    endo_init = copy(opts.endo_init)
    periodic_solution = opts.periodic_solution
    exo_pos = opts.exo_pos
    n_shocks_periods = size(shocks_sequence, 1)
    n_periods = max(n_periods, n_shocks_periods)
    nperiods_0 = max(opts.check_ahead_periods, n_periods - n_shocks_periods)
    max_check = opts.max_check_ahead_periods
    error_flag = 0
    init_orig = copy(endo_init)
    zdatapiecewise = zeros(n_periods, DM.n_vars)
    binding_indicator = Matrix{Bool}(reshape(opts.init_binding_indicator, :, 2))
    if size(binding_indicator, 1) < nperiods_0 + 1
        binding_indicator = vcat(binding_indicator, falses(nperiods_0 + 1 - size(binding_indicator, 1), 2))
    end
    SS_T = fill(NaN, DM.n_vars, DM.n_vars, n_shocks_periods)
    SS_R = fill(NaN, DM.n_vars, DM.n_exo, n_shocks_periods)
    SS_C = fill(NaN, DM.n_vars, n_shocks_periods)
    regime_history = Vector{OccbinRegime}(undef, n_shocks_periods)
    zdatalinear = OccbinPath(DM.work.history, 1, 0)
    SS = DM.work.ss
    ss_first = 1                  # the first period of the path in SS, after the shifts of the path
    shock_period = 0
    for sp in 1:n_shocks_periods
        shock_period = sp
        regime_change_this_iteration = true
        nperiods_endogenously_increased = false
        iter = 0
        is_periodic = false
        is_periodic_loop = false
        binding_indicator_history = Vector{Matrix{Bool}}()
        max_err = fill(NaN, max_iter)
        regime_violates_constraint_in_expectation = falses(max_iter)
        number_of_periods_with_violations = Float64[]
        error_code_period = [0, 0]
        min_err = NaN
        while regime_change_this_iteration && iter < max_iter && !is_periodic && !is_periodic_loop
            iter += 1
            if any(binding_indicator[end, :]) && nperiods_0 < max_check
                binding_indicator = vcat(binding_indicator, falses(1, 2))
                nperiods_0 += 1
                nperiods_endogenously_increased = true
                opts.debug && println("nperiods has been endogenously increased up to $nperiods_0.")
            elseif nperiods_0 >= max_check
                binding_indicator = binding_indicator[1:Int(max_check)+1, :]
                binding_indicator[end, :] .= false
            end
            if size(binding_indicator, 1) < nperiods_0 + 1
                binding_indicator = vcat(binding_indicator, falses(nperiods_0 + 1 - size(binding_indicator, 1), 2))
            end
            push!(binding_indicator_history, copy(binding_indicator))
            regime_1, regime_start_1, error_code_period[1] = occbin_map_regime(binding_indicator[:, 1])
            regime_2, regime_start_2, error_code_period[2] = occbin_map_regime(binding_indicator[:, 2])
            regime_history[shock_period] = OccbinRegime([regime_1, regime_2], [regime_start_1, regime_start_2])
            if shock_period == 1 || any(shocks_sequence[shock_period, :] .!= 0)
                Tmax = max(regime_start_1[end], regime_start_2[end]) - 1
                zdatalinear, SS = occbin_mkdatap(nperiods_0, DM, Tmax, binding_indicator, exo_pos,
                                                 shocks_sequence[shock_period, :], endo_init)
                ss_first = 1
                occbin_store_first_period!(SS_T, SS_R, SS_C, shock_period, DM, SS)
                binding, relax, err_b, err_r = difference(OccbinLevels(zdatalinear, ys), params, ys)
                nbi = size(binding_indicator, 1)
                if !isinf(max_check) && max_check < nbi
                    end_periods = Int(max_check)
                    last_indicator = falses(nbi - end_periods)
                else
                    end_periods = nbi
                    last_indicator = falses(0)
                end
                ep = 1:end_periods
                binding_constraint_new = vcat(binding[ep, 1], binding[ep, 2])
                relaxed_constraint_new = vcat(relax[ep, 1], relax[ep, 2])
                my_binding_indicator = vec(binding_indicator[ep, :])
                err_binding_constraint_new = vcat(err_b[ep, 1], err_b[ep, 2])
                err_relaxed_constraint_new = vcat(err_r[ep, 1], err_r[ep, 2])
                if any(binding_constraint_new .& .!my_binding_indicator) ||
                   any(relaxed_constraint_new .& my_binding_indicator)
                    err_violation = err_binding_constraint_new[binding_constraint_new .& .!my_binding_indicator]
                    err_relax = err_relaxed_constraint_new[relaxed_constraint_new .& my_binding_indicator]
                    max_err[iter] = maximum(abs.(vcat(err_violation, err_relax)))
                    regime_change_this_iteration = true
                    regime_violates_constraint_in_expectation[iter] = any(binding_constraint_new .& .!my_binding_indicator)
                else
                    regime_change_this_iteration = false
                    max_err[iter] = 0
                end
                binding_constraint_new = vcat(binding[ep, 1], last_indicator, binding[ep, 2], last_indicator)
                relaxed_constraint_new = vcat(relax[ep, 1], .!last_indicator, relax[ep, 2], .!last_indicator)
                # MATLAB: sum(bi - (bi | b) & ~(bi & r)), where - binds tighter than &
                tmp_nper = zeros(2)
                for c in 1:2
                    bic = binding_indicator[:, c]
                    bc = vcat(binding[ep, c], last_indicator)
                    rc = vcat(relax[ep, c], .!last_indicator)
                    tmp_nper[c] = sum(((bic .- (bic .| bc)) .!= 0) .& .!(bic .& rc))
                end
                push!(number_of_periods_with_violations, maximum(tmp_nper))
                bi_vec = vec(binding_indicator)
                if curb_retrench
                    retrench = falses(length(bi_vec))
                    max_relax_constraint_1 = findlast(relax[ep, 1] .& binding_indicator[ep, 1])
                    if max_relax_constraint_1 !== nothing &&
                       findlast(relax[ep, 1]) >= something(findlast(binding_indicator[ep, 1]), 0)
                        retrench[max_relax_constraint_1] = true
                    end
                    max_relax_constraint_2 = findlast(relax[ep, 2] .& binding_indicator[ep, 2])
                    if max_relax_constraint_2 !== nothing &&
                       findlast(relax[ep, 2]) >= something(findlast(binding_indicator[ep, 2]), 0)
                        retrench[max_relax_constraint_2 + nperiods_0 + 1] = true
                    end
                    bi_vec = (bi_vec .| binding_constraint_new) .& .!retrench
                else
                    bi_vec = (bi_vec .| binding_constraint_new) .& .!(bi_vec .& relaxed_constraint_new)
                end
                binding_indicator = Matrix{Bool}(reshape(bi_vec, nperiods_0 + 1, 2))
                if iter > 1 && regime_change_this_iteration && !nperiods_endogenously_increased
                    # (a `let`, so that the comprehension doesn't capture binding_indicator, which this
                    # function reassigns: captured, it is boxed and every use of it is type-unstable)
                    is_periodic_loop_all = let bi = binding_indicator
                        [binding_indicator_history[k] == bi for k in 1:iter-1]
                    end
                    is_periodic_loop = any(is_periodic_loop_all)
                    is_periodic_all = falses(iter - 1)
                    kiter = iter - 1
                    h = binding_indicator_history[iter]
                    is_periodic_all[kiter] = binding_indicator_history[kiter] == binding_indicator &&
                        sum(h[:, 1] .- binding_indicator[:, 1]) <= opts.periodic_solution_threshold &&
                        sum(h[:, 2] .- binding_indicator[:, 2]) <= opts.periodic_solution_threshold
                    is_periodic = any(is_periodic_all)
                    is_periodic_strict = is_periodic
                    if is_periodic_loop && !is_periodic
                        if !opts.periodic_solution_strict &&
                           any(number_of_periods_with_violations[.!regime_violates_constraint_in_expectation[1:iter]] .<
                               opts.periodic_solution_threshold)
                            is_periodic = true
                            is_periodic_all = falses(length(is_periodic_loop_all))
                            is_periodic_all[1] = true
                        end
                    end
                    if is_periodic && periodic_solution
                        inx = collect(findfirst(is_periodic_all):iter)
                        inx1 = inx[.!regime_violates_constraint_in_expectation[inx]]
                        isempty(inx1) || (inx = inx1)
                        if is_periodic_strict || isempty(inx1)
                            min_err, index_min_err = findmin(max_err[inx])
                        else
                            min_err, index_min_err = findmin(number_of_periods_with_violations[inx])
                        end
                        inx = inx[index_min_err]
                        binding_indicator = copy(binding_indicator_history[inx])
                        if inx < iter
                            regime_1, regime_start_1, error_code_period[1] = occbin_map_regime(binding_indicator[:, 1])
                            regime_2, regime_start_2, error_code_period[2] = occbin_map_regime(binding_indicator[:, 2])
                            regime_history[shock_period] = OccbinRegime([regime_1, regime_2], [regime_start_1, regime_start_2])
                            Tmax = max(regime_start_1[end], regime_start_2[end]) - 1
                            zdatalinear, SS = occbin_mkdatap(nperiods_0, DM, Tmax, binding_indicator, exo_pos,
                                                             shocks_sequence[shock_period, :], endo_init)
                            occbin_store_first_period!(SS_T, SS_R, SS_C, shock_period, DM, SS)
                        end
                    end
                end
            else
                regime_change_this_iteration = false
                zdatalinear = occbin_shift_path!(DM, zdatalinear, DM.decrulea)
                ss_first += 1
                occbin_store_first_period!(SS_T, SS_R, SS_C, shock_period, DM, SS, ss_first)
                push!(binding_indicator_history, copy(binding_indicator))
            end
        end
        if regime_change_this_iteration
            if max_iter > opts.algo_truncation
                opts.debug && println("occbin solver: period $shock_period:")
                if is_periodic
                    opts.debug && println("OccBin solver loops between two regimes.")
                    if !periodic_solution
                        return occbin_failed(310)
                    end
                else
                    opts.debug && println(is_periodic_loop ? "Did not converge -- infinite loop of guess regimes." :
                                          "Did not converge -- increase maxit.")
                    return occbin_failed(is_periodic_loop ? 313 : 311)
                end
            else
                binding_indicator = copy(binding_indicator_history[end])
            end
        end
        if any(error_code_period .!= 0)
            opts.debug && println("Increase nperiods.")
            return occbin_failed(312)
        end
        endo_init = zdatalinear[1, :]
        zdatapiecewise[shock_period, :] = endo_init
        binding_indicator = vcat(binding_indicator[2:end, :], falses(1, 2))
    end
    zdatapiecewise[shock_period+1:end, :] = zdatalinear[2:n_periods-shock_period+1, :]
    linear = opts.piecewise_only ? zeros(0, 0) :
        occbin_mkdata(n_periods, DM.decrulea, DM.decruleb, exo_pos, shocks_sequence, init_orig)
    return OccbinSolution(zdatapiecewise, linear, regime_history, SS_T, SS_R, SS_C, error_flag)
end
