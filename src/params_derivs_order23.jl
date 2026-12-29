# The derivatives of the decision rule of order 2 and 3 with respect to the parameters of the model, the standard errors and the correlations of the shocks.
# The kernel of identification(order = 2) and (order = 3). The derivatives at order 1: params_derivs.jl.
#
# Ported from MATLAB Dynare 7.2 (Dynare Team, GPL-3): matlab/+identification/get_perturbation_params_derivs.m, the parts for order > 1, with
# get_perturbation_params_derivs_numerical_objective.m, unfold_g3.m and the legacy_dynamic_g*.m files, whose layout the results have.

#############################################################################################
# Matrices with their derivatives
#############################################################################################

"""
    DerivedMatrix(v, d)

A matrix `v` and its derivatives `d[k]` with respect to a list of parameters (`nothing` for a derivative that is zero). The sums, products, Kronecker products and the
other operations below carry the derivatives by the product rule, so that an equation written with `DerivedMatrix` gives its value and its derivatives at once.
"""
struct DerivedMatrix
    v::Matrix{Float64}
    d::Vector{Union{Nothing, Matrix{Float64}}}
end
DerivedMatrix(v::AbstractMatrix{Float64}, np::Int) = DerivedMatrix(v, Union{Nothing, Matrix{Float64}}[nothing for _ in 1:np])
# the derivatives as an array rows x columns x parameters
function DerivedMatrix(v::AbstractMatrix{Float64}, d::AbstractArray{Float64, 3})
    size(d)[1:2] == size(v) || error("DerivedMatrix: a matrix $(size(v)) and derivatives $(size(d))")
    return DerivedMatrix(v, Union{Nothing, Matrix{Float64}}[(x = d[:, :, k]; all(iszero, x) ? nothing : x) for k in axes(d, 3)])
end
Base.size(a::DerivedMatrix, i...) = size(a.v, i...)
Base.length(a::DerivedMatrix) = length(a.v)
parameters_nbr(a::DerivedMatrix) = length(a.d)

# a derivative given by terms that are matrices or nothing
add_terms(::Nothing, ::Nothing) = nothing
add_terms(a, ::Nothing) = a
add_terms(::Nothing, b) = b
add_terms(a, b) = a + b
linear(f, a::DerivedMatrix) = DerivedMatrix(f(a.v), Union{Nothing, Matrix{Float64}}[x === nothing ? nothing : f(x) for x in a.d])
bilinear(f, a::DerivedMatrix, b::DerivedMatrix) =
    DerivedMatrix(f(a.v, b.v), Union{Nothing, Matrix{Float64}}[add_terms(x === nothing ? nothing : f(x, b.v), y === nothing ? nothing : f(a.v, y)) for (x, y) in zip(a.d, b.d)])

Base.:-(a::DerivedMatrix) = linear(-, a)
Base.:+(a::DerivedMatrix, b::DerivedMatrix) = DerivedMatrix(a.v + b.v, Union{Nothing, Matrix{Float64}}[add_terms(x, y) for (x, y) in zip(a.d, b.d)])
Base.:-(a::DerivedMatrix, b::DerivedMatrix) = a + (-b)
Base.:*(a::DerivedMatrix, b::DerivedMatrix) = bilinear(*, a, b)
Base.:*(a::AbstractMatrix{Float64}, b::DerivedMatrix) = linear(x -> a*x, b)
Base.:*(a::DerivedMatrix, b::AbstractMatrix{Float64}) = linear(x -> x*b, a)
Base.:*(a::Real, b::DerivedMatrix) = linear(x -> a*x, b)
Base.:/(a::DerivedMatrix, b::Real) = linear(x -> x/b, a)
Base.kron(a::DerivedMatrix, b::DerivedMatrix) = bilinear(kron, a, b)
Base.kron(a::DerivedMatrix, b::AbstractMatrix{Float64}) = linear(x -> kron(x, b), a)
Base.kron(a::AbstractMatrix{Float64}, b::DerivedMatrix) = linear(x -> kron(a, x), b)
Base.adjoint(a::DerivedMatrix) = linear(permutedims, a)
Base.transpose(a::DerivedMatrix) = a'
Base.reshape(a::DerivedMatrix, m::Int, n::Int) = linear(x -> reshape(x, m, n), a)
Base.getindex(a::DerivedMatrix, i, j) = linear(x -> x[i, j], a)
function Base.vcat(a::DerivedMatrix, more::DerivedMatrix...)
    blocks = (a, more...)
    d = map(1:parameters_nbr(a)) do k
        all(b -> b.d[k] === nothing, blocks) && return nothing
        reduce(vcat, [something(b.d[k], zeros(size(b))) for b in blocks])
    end
    return DerivedMatrix(reduce(vcat, [b.v for b in blocks]), Vector{Union{Nothing, Matrix{Float64}}}(d))
end
# the columns in the positions `columns` of a matrix with n columns, zeros elsewhere
function spread_columns(a::DerivedMatrix, columns, n::Int)
    return linear(a) do x
        y = zeros(size(x, 1), n)
        y[:, columns] = x
        y
    end
end
# rows x columns x parameters
function derivatives_array(a::DerivedMatrix)
    out = zeros(size(a)..., parameters_nbr(a))
    for (k, x) in enumerate(a.d)
        x === nothing || (out[:, :, k] = x)
    end
    return out
end

"""
    permuted(X, n, p)

`X`, whose columns are numbered by three indices of sizes `n` (the last one varies fastest), with these indices exchanged: column `(i1, i2, i3)` of the result is the column of `X` with
the indices `(i[p[1]], i[p[2]], i[p[3]])`. Products of Kronecker products with the permutation matrices `P_x_xx`, `P_x_xu`... of the MATLAB file.
"""
function permuted(X::DerivedMatrix, n::NTuple{3, Int}, p::NTuple{3, Int})
    # the sizes of the indices of X: its q-th index is i[p[q]]
    m = (n[p[1]], n[p[2]], n[p[3]])
    columns = Vector{Int}(undef, prod(n))
    c = 0
    for i1 in 1:n[1], i2 in 1:n[2], i3 in 1:n[3]
        i = (i1, i2, i3)
        columns[c += 1] = ((i[p[1]] - 1)*m[2] + i[p[2]] - 1)*m[3] + i[p[3]]
    end
    return X[:, columns]
end

#############################################################################################
# The second and third derivatives of the dynamic model
#############################################################################################

"""
    DerivedTensor{K}

The derivatives of order `K` of the equations of the model at the steady state with respect to its variables, and their total derivatives with respect to the parameters.
Each derivative is listed once: `equation[e]`, `index[e]` (the numbers of the `K` variables, in the order of `lead_lag_incidence` followed by the shocks), its value `v[e]` and its
derivatives `d[e, k]`. `n`, `nc`: the numbers of equations and of variables.
"""
struct DerivedTensor{K}
    n::Int
    nc::Int
    equation::Vector{Int}
    index::Vector{NTuple{K, Int}}
    v::Vector{Float64}
    d::Matrix{Float64}
end

tensor_order(::DerivedTensor{K}) where {K} = K
different_orders(i::NTuple{2, Int}) = i[1] == i[2] ? (i,) : (i, (i[2], i[1]))
different_orders(i::NTuple{3, Int}) = unique(((i[1], i[2], i[3]), (i[1], i[3], i[2]), (i[2], i[1], i[3]), (i[2], i[3], i[1]), (i[3], i[1], i[2]), (i[3], i[2], i[1])))

"""
    unfolded(t, values) -> sparse matrix

`values` of a [`DerivedTensor`](@ref) as MATLAB's matrix `n x nc^K` with the symmetric elements (legacy_dynamic_g2.m, unfold_g3.m).
"""
function unfolded(t::DerivedTensor{K}, values::AbstractVector{Float64}) where {K}
    I, J, V = Int[], Int[], Float64[]
    for (e, i, v) in zip(t.equation, t.index, values)
        v == 0 && continue
        for p in different_orders(i)
            push!(I, e)
            push!(J, foldl((c, j) -> c*t.nc + j - 1, p; init = 0) + 1)
            push!(V, v)
        end
    end
    return sparse(I, J, V, t.n, t.nc^K)
end

# out' += v * kron(x, y) (or kron(x, y, z)) for the columns of the transposed matrices
function add_kron!(out, v, X, i, Y, j)
    m1, m2 = size(X, 1), size(Y, 1)
    @inbounds for a in 1:m1
        w = v*X[a, i]
        w == 0 && continue
        o = (a - 1)*m2
        @simd for b in 1:m2
            out[o+b] += w*Y[b, j]
        end
    end
end
function add_kron!(out, v, X, i, Y, j, Z, k)
    m1, m2, m3 = size(X, 1), size(Y, 1), size(Z, 1)
    @inbounds for a in 1:m1
        wa = v*X[a, i]
        wa == 0 && continue
        for b in 1:m2
            w = wa*Y[b, j]
            w == 0 && continue
            o = ((a - 1)*m2 + b - 1)*m3
            @simd for c in 1:m3
                out[o+c] += w*Z[c, k]
            end
        end
    end
end

function tensor_product(t::DerivedTensor{K}, values::AbstractVector{Float64}, position::Vector{Int}, X::Vararg{Matrix{Float64}, K}) where {K}
    out = zeros(prod(size(x, 1) for x in X), t.n)
    for (e, i, v) in zip(t.equation, t.index, values)
        v == 0 && continue
        column = view(out, :, e)
        for p in different_orders(i)
            if K == 2
                add_kron!(column, v, X[1], position[p[1]], X[2], position[p[2]])
            else
                add_kron!(column, v, X[1], position[p[1]], X[2], position[p[2]], X[3], position[p[3]])
            end
        end
    end
    return permutedims(out)
end

"""
    tensor_product(t, position, X...) -> DerivedMatrix

`g*kron(X1, X2)` or `g*kron(X1, kron(X2, X3))`, with the derivatives `g` of the model unfolded (`n x nc^K`); variable `i` of `g` is row `position[i]` of the `X`.
"""
function tensor_product(t::DerivedTensor{K}, position::Vector{Int}, X::Vararg{DerivedMatrix, K}) where {K}
    x = map(a -> permutedims(a.v), X)
    d = map(1:parameters_nbr(X[1])) do k
        out = any(!iszero, view(t.d, :, k)) ? tensor_product(t, view(t.d, :, k), position, x...) : nothing
        for q in 1:K
            X[q].d[k] === nothing && continue
            out = add_terms(out, tensor_product(t, t.v, position, ntuple(r -> r == q ? permutedims(X[q].d[k]) : x[r], K)...))
        end
        out
    end
    return DerivedMatrix(tensor_product(t, t.v, position, x...), Vector{Union{Nothing, Matrix{Float64}}}(d))
end

# the entries of the derivatives of order K of the model in the preprocessor's files: equations and variables (columns of compact_columns), and the numbers of the entries
function tensor_pattern(context::Context, K::Int)
    m = context.models[1]
    isfile(joinpath(context.modfileinfo.modfilepath, "model", "julia", "SparseDynamicG$(K)!.jl")) ||
        error("params_derivs: order = $K needs the derivatives of order $K of the model, which the preprocessor didn't write (it writes them up to the largest order of " *
              "the .mod file's commands)")
    indices = K == 2 ? m.dynamic_g2_sparse_indices : read_dynamic_g3_sparse_indices(context)
    position = zeros(Int, 3*m.endogenous_nbr + m.exogenous_nbr)
    columns = compact_columns(m)
    position[columns] .= eachindex(columns)
    return Int[i[1] for i in indices], NTuple{K, Int}[ntuple(q -> position[i[q+1]], K) for i in indices]
end

# the values of the derivatives of order K at the steady state y with parameters p, in the order of tensor_pattern
function tensor_values(context::Context, K::Int, number::Int, y::Vector{T}, exogenous::Vector{Float64}, p::Vector{T}) where {T <: Real}
    m = context.models[1]
    temporary = zeros(T, sum(m.dynamic_tmp_nbr[1:min(K + 1, end)]))
    values = zeros(T, number)
    f! = K == 2 ? DFunctions.dynamic_derivatives2! : DFunctions.dynamic_derivatives3!
    f!(temporary, values, repeat(y, 3), T.(exogenous), p, y)
    return values
end

"""
    DerivedTensor(context, Val(K), ys, dys, parameters, shocks)

The derivatives of order `K` of the model and their total derivatives with respect to `parameters` (their numbers), given those of the steady state `dys` (declaration order x `parameters`),
by forward differentiation of the model's functions; the first `shocks` parameters are those of the shocks, with zero derivatives. MATLAB adds the preprocessor's derivatives with
respect to the parameters at a given steady state (`g2p`, `g3p`) and `g3*dys`, `g4*dys`: the same.
"""
function DerivedTensor(context::Context, ::Val{K}, ys::Vector{Float64}, dys::Matrix{Float64}, parameters::Vector{Int}, shocks::Int) where {K}
    m = context.models[1]
    params = context.work.params
    exogenous = current_steady_state(context)[2]
    equation, index = tensor_pattern(context, K)
    number = length(equation)
    d = zeros(number, shocks + length(parameters))
    if number > 0
        p = DerivedNumber.(params)
        for (k, j) in enumerate(parameters)
            p[j] = DerivedNumber(params[j], 1.0)
            d[:, shocks+k] .= (x -> x.d).(tensor_values(context, K, number, DerivedNumber.(ys, view(dys, :, k)), exogenous, p))
            p[j] = DerivedNumber(params[j])
        end
    end
    v = number == 0 ? Float64[] : tensor_values(context, K, number, ys, exogenous, params)
    return checked_tensor(DerivedTensor{K}(m.endogenous_nbr, length(compact_columns(m)), equation, index, v, d))
end

# without the entries of variables that are not in the Jacobian (they are zero)
function checked_tensor(t::DerivedTensor{K}) where {K}
    kept = findall(i -> all(>(0), i), t.index)
    length(kept) == length(t.index) && return t
    out = setdiff(eachindex(t.index), kept)
    all(iszero, view(t.v, out)) && all(iszero, view(t.d, out, :)) ||
        error("params_derivs: a derivative with respect to a variable absent from the first derivatives of the model")
    return DerivedTensor{K}(t.n, t.nc, t.equation[kept], t.index[kept], t.v[kept], t.d[kept, :])
end

#############################################################################################
# The derivatives of the decision rule
#############################################################################################

"""
    HigherOrderParamsDerivs

The derivatives of the decision rule of order 2 or 3 with respect to the parameters ([`higher_order_params_derivs`](@ref)), in the layout of MATLAB's `DERIVS`
(get_perturbation_params_derivs.m, Dynare 7.2). The parameters are in the order of [`ParamsDerivs`](@ref), which `first` holds (the steady state, the Jacobian of the model and
the first-order solution); in all the arrays below the last dimension is the parameters (standard errors, correlations, parameters of the model). Rows: the
variables in the order of the decision rule.

- `g2`, `g3`: the second and third derivatives of the model with their derivatives ([`DerivedTensor`](@ref); [`unfolded`](@ref)`(g2, g2.d[:, k])` is MATLAB's `dg2`
  for parameter `k`); `g3` is `nothing` at order 2;
- `dghxx`, `dghxu`, `dghuu`, `dghs2` (`n x parameters`), at order 3 `dghxxx`, `dghxxu`, `dghxuu`, `dghuuu`, `dghxss`, `dghuss` (empty at order 2).
"""
struct HigherOrderParamsDerivs
    order::Int
    first::ParamsDerivs
    g2::DerivedTensor{2}
    g3::Union{Nothing, DerivedTensor{3}}
    dghxx::Array{Float64, 3}
    dghxu::Array{Float64, 3}
    dghuu::Array{Float64, 3}
    dghs2::Matrix{Float64}
    dghxxx::Array{Float64, 3}
    dghxxu::Array{Float64, 3}
    dghxuu::Array{Float64, 3}
    dghuuu::Array{Float64, 3}
    dghxss::Array{Float64, 3}
    dghuss::Array{Float64, 3}
end

const RULE_ORDER2 = (:ghxx, :ghxu, :ghuu, :ghs2)
const RULE_ORDER3 = (:ghxxx, :ghxxu, :ghxuu, :ghuuu, :ghxss, :ghuss)

"""
    higher_order_params_derivs(context, parameters, dr; stderr, corr, mode = 0, options, dynatol_x, steady_state_start, dSigma_e = nothing) -> HigherOrderParamsDerivs

The derivatives of the decision rule `dr` of order 2 or 3 (the solution at the current parameters of `context`) with respect to the standard errors `stderr`, the correlations
`corr` and the parameters `parameters`. Ported from matlab/+identification/get_perturbation_params_derivs.m (Dynare 7.2). The arguments are those of
[`params_derivs`](@ref), with the same `mode`s (`analytic_derivation_mode`; and `dSigma_e`, not in mode -1: the derivatives of the covariance matrix of the shocks with respect to `stderr`, `corr`
and `parameters`, the last dimension, in place of those at given correlations):

- `0`: analytic: the equations of the decision rule, differentiated; those of `ghxx`, `ghxxx` and `ghxss` give generalized Sylvester equations;
- `1`: as in MATLAB, mode 0, with its message (the Kronecker products of mode 1 exist at order 1 only);
- `-1`: two-sided finite differences of the decision rule; `-2`: of the derivatives of the model, then the equations of mode 0.

The equations are those of the comments of the MATLAB file. With `fy+` the derivatives of the model with respect to the leads, `A = fy0 + fy+ ghx`, `B = fy+` and `x_` the rows of the states, for example

    A ghxx + B ghxx (ghx_ ⊗ ghx_) + g2 (zx ⊗ zx) = 0

is evaluated with matrices that carry their derivatives ([`DerivedMatrix`](@ref)), the unknown one with a zero derivative: what comes out as the derivative is the right-hand side of the
equation for the derivative of `ghxx`.

Difference from MATLAB, a fault: the permutation matrix `P_uu_u` of the equation of `ghuss` exchanges the wrong shocks (`[1,3,4,2]` in place of `[1,3,2,4]`), so that
with two or more shocks MATLAB's `dghuss` of modes 0 and -2 is not the derivative of `ghuss` (its own mode -1 is).
"""
function higher_order_params_derivs(context::Context, parameters::AbstractVector{<:Integer}, dr::StochSimulDecisionRule;
                                    stderr::AbstractVector{<:Integer} = Int[],
                                    corr::AbstractVector{<:Tuple{Integer, Integer}} = Tuple{Int, Int}[],
                                    mode::Integer = 0,
                                    options::StochSimulOptions = StochSimulOptions(order = dr.order),
                                    dynatol_x::Float64 = 1e-5,
                                    steady_state_start::AbstractVector{Float64} = mode_search_steady_state_start(context),
                                    dSigma_e::Union{Nothing, Array{Float64, 3}} = nothing)
    order = dr.order
    order in (2, 3) || error("params_derivs: a decision rule of order $order: the orders are 2 and 3")
    options.order == order || error("params_derivs: a decision rule of order $order and options of order $(options.order)")
    if mode == 1
        println("As order > 1, reset 'analytic_derivation_mode' to 0")
        mode = 0
    end
    first_order = with_order(options, 1)
    parameters, stderr = Vector{Int}(parameters), Vector{Int}(stderr)
    corr = Tuple{Int, Int}[(i, j) for (i, j) in corr]
    start = Vector{Float64}(steady_state_start)
    D = params_derivs(context, parameters; stderr = stderr, corr = corr, mode = mode, dr = dr, options = first_order, dynatol_x = dynatol_x, steady_state_start = start)
    if dSigma_e !== nothing
        mode == -1 && error("params_derivs: dSigma_e is not compatible with analytic_derivation_mode = -1")
        D = with_covariance_derivatives(D, dr, dSigma_e)
    end
    shocks = length(stderr) + length(corr)
    rule = nothing
    if mode < 0
        g2, g3, rule = numerical_higher_order_derivs(context, dr, D, options, dynatol_x, start)
    else
        dys = D.dYss[dr.inv_order_var, :]
        g2 = DerivedTensor(context, Val(2), dr.ys, dys, parameters, shocks)
        g3 = order == 3 ? DerivedTensor(context, Val(3), dr.ys, dys, parameters, shocks) : nothing
    end
    mode == -1 || (rule = solution_higher_order_derivs(context, dr, D, g2, g3))
    get3(q) = haskey(rule, q) ? rule[q] : zeros(0, 0, 0)
    return HigherOrderParamsDerivs(order, D, g2, g3, rule[:ghxx], rule[:ghxu], rule[:ghuu], dropdims(rule[:ghs2]; dims = 2), map(get3, RULE_ORDER3)...)
end

# D with other derivatives of the covariance matrix of the shocks, those with respect to the parameters of the shocks
function with_covariance_derivatives(D::ParamsDerivs, dr::StochSimulDecisionRule, dSigma_e::Array{Float64, 3})
    size(dSigma_e) == size(D.dSigma_e) || error("params_derivs: dSigma_e is $(size(dSigma_e)), not $(size(D.dSigma_e))")
    dOm = copy(D.dOm)
    for k in 1:length(D.stderr)+length(D.corr)
        dOm[:, :, k] = dr.ghu*dSigma_e[:, :, k]*dr.ghu'
    end
    return ParamsDerivs((q == :dSigma_e ? dSigma_e : q == :dOm ? dOm : getfield(D, q) for q in fieldnames(ParamsDerivs))...)
end

with_order(o::StochSimulOptions, order::Int) =
    StochSimulOptions(; (k => (k == :order ? order : getfield(o, k)) for k in fieldnames(StochSimulOptions))...)

# the derivatives of the decision rule from those of the model (modes 0 and -2)
function solution_higher_order_derivs(context::Context, dr::StochSimulDecisionRule, D::ParamsDerivs, g2::DerivedTensor{2}, g3::Union{Nothing, DerivedTensor{3}})
    m = context.models[1]
    n, ns, nx = m.endogenous_nbr, dr.nspred, m.exogenous_nbr
    np = size(D.dghx, 3)
    shocks = np - size(D.dg1, 3)
    klag, kcurr, klead = dr_columns(m, dr.order_var)
    states = dr.nstatic .+ (1:ns)
    forward = findall(>(0), klead)
    lead = klead[forward]
    nc = g2.nc
    # the variables of the model as rows of z: the states at t-1, all the variables at t, the forward variables at t+1 (order of the decision rule), the shocks
    position = zeros(Int, nc)
    position[[klag[states]; kcurr; lead; nc-nx+1:nc]] .= 1:nc
    constant(x) = DerivedMatrix(x, np)
    rows(k...) = constant(zeros(k...))
    Ix, Iu = Matrix{Float64}(I, ns, ns), Matrix{Float64}(I, nx, nx)

    g1 = DerivedMatrix(compact_jacobian(context, dr.ys), cat(zeros(n, nc, shocks), D.dg1; dims = 3))
    ghx, ghu = DerivedMatrix(dr.ghx, D.dghx), DerivedMatrix(dr.ghu, D.dghu)
    vΣ = reshape(DerivedMatrix(m.Sigma_e, D.dSigma_e), nx^2, 1)
    fw(x) = x[forward, :]
    st(x) = x[states, :]
    fyp = g1[:, lead]
    ghx_, ghu_ = st(ghx), st(ghu)
    A = g1[:, kcurr] + spread_columns(fyp*fw(ghx), states, n)
    B = spread_columns(fyp, forward, n)
    FA = lu(A.v)
    out = Dict{Symbol, Array{Float64, 3}}()
    # the equation A x + ... = 0 (or A x + B x C + ... = 0): its derivative at a given x gives that of x
    solve(residual, F) = map!(r -> r === nothing ? nothing : -(F\r), similar(residual.d), residual.d)
    function solve_sylvester(residual, C)
        rhs = -derivatives_array(residual)
        k = [j for j in 1:np if residual.d[j] !== nothing]
        x = sylvester3(A.v, B.v, C, rhs[:, :, k])
        d = Vector{Union{Nothing, Matrix{Float64}}}(nothing, np)
        foreach(((i, j),) -> d[j] = x[:, :, i], enumerate(k))
        return d
    end
    function unknown(q, value, residual, C = nothing; F = FA)
        x = DerivedMatrix(value, C === nothing ? solve(residual(constant(value)), F) : solve_sylvester(residual(constant(value)), C))
        out[q] = derivatives_array(x)
        return x
    end
    T2(x, y) = tensor_product(g2, position, x, y)

    # order 2
    zx = vcat(constant(Ix), ghx, fw(ghx)*ghx_, rows(nx, ns))
    zu = vcat(rows(ns, nx), ghu, fw(ghx)*ghu_, constant(Iu))
    zup = vcat(rows(ns + n, nx), fw(ghu), rows(nx, nx))
    xx, xu, uu = kron(ghx_, ghx_), kron(ghx_, ghu_), kron(ghu_, ghu_)
    ghxx = unknown(:ghxx, dr.ghxx, x -> A*x + B*x*xx + T2(zx, zx), xx.v)
    ghxu = unknown(:ghxu, dr.ghxu, x -> A*x + B*(ghxx*xu) + T2(zx, zu))
    ghuu = unknown(:ghuu, dr.ghuu, x -> A*x + B*(ghxx*uu) + T2(zu, zu))
    S = A + B
    ghs2 = unknown(:ghs2, reshape(dr.ghs2, :, 1), x -> S*x + (T2(zup, zup) + fyp*fw(ghuu))*vΣ; F = lu(S.v))
    g3 === nothing && return out

    # order 3
    T3(x, y, z) = tensor_product(g3, position, x, y, z)
    fyp_ghxx = fyp*fw(ghxx)
    zxx = vcat(rows(ns, ns^2), ghxx, fw(ghxx)*xx + fw(ghx)*st(ghxx), rows(nx, ns^2))
    zxu = vcat(rows(ns, ns*nx), ghxu, fw(ghxx)*xu + fw(ghx)*st(ghxu), rows(nx, ns*nx))
    zuu = vcat(rows(ns, nx^2), ghuu, fw(ghxx)*uu + fw(ghx)*st(ghuu), rows(nx, nx^2))
    # the term of three pairings: one variable with the pair of the two others
    three(x, k) = x + permuted(x, (k, k, k), (2, 1, 3)) + permuted(x, (k, k, k), (3, 1, 2))
    # f(a, b, c) + f(b, a, c); f(a, b, c) + f(a, c, b)
    first_two(x, n) = x + permuted(x, n, (2, 1, 3))
    last_two(x, n) = x + permuted(x, n, (1, 3, 2))
    pair(x, y, x_, y_) = T2(x, y) + fyp_ghxx*kron(x_, y_)
    xxx = kron(ghx_, xx)
    ghxxx = unknown(:ghxxx, dr.ghxxx, x -> A*x + B*x*xxx + T3(zx, zx, zx) + three(pair(zx, zxx, ghx_, st(ghxx)), ns), xxx.v)
    B_ghxxx = B*ghxxx
    ghxxu = unknown(:ghxxu, dr.ghxxu, x -> A*x + B_ghxxx*kron(xx, ghu_) + T3(zx, zx, zu) + first_two(pair(zx, zxu, ghx_, st(ghxu)), (ns, ns, nx)) + pair(zxx, zu, st(ghxx), ghu_))
    ghxuu = unknown(:ghxuu, dr.ghxuu, x -> A*x + B_ghxxx*kron(ghx_, uu) + T3(zx, zu, zu) + last_two(pair(zxu, zu, st(ghxu), ghu_), (ns, nx, nx)) + pair(zx, zuu, ghx_, st(ghuu)))
    unknown(:ghuuu, dr.ghuuu, x -> A*x + B_ghxxx*kron(ghu_, uu) + T3(zu, zu, zu) + three(pair(zu, zuu, ghu_, st(ghuu)), nx))
    # the second derivatives with respect to the perturbation parameter: future shocks
    zss = vcat(rows(ns, 1), ghs2, fw(ghs2) + fw(ghx)*st(ghs2), rows(nx, 1))
    zupup = vcat(rows(ns + n, nx^2), fw(ghuu), rows(nx, nx^2))
    # the terms with the variance of the shocks for the direction z (of the states or of the shocks), whose effect on the states is s
    function future_shocks(z, s)
        k = size(s, 2)
        zsup = vcat(rows(ns + n, k*nx), fw(ghxu)*kron(s, Iu), rows(nx, k*nx))
        F = T3(z, zup, zup) + last_two(T2(zsup, zup), (k, nx, nx)) + T2(z, zupup) + fyp*(fw(ghxuu)*kron(s, Matrix{Float64}(I, nx^2, nx^2)))
        return F*kron(Matrix{Float64}(I, k, k), vΣ) + fyp_ghxx*kron(s, st(ghs2)) + T2(z, zss)
    end
    ghxss = unknown(:ghxss, dr.ghxss, x -> A*x + B*x*ghx_ + future_shocks(zx, ghx_), ghx_.v)
    unknown(:ghuss, dr.ghuss, x -> A*x + B*(ghxss*ghu_) + future_shocks(zu, ghu_))
    return out
end

"""
    numerical_higher_order_derivs(context, dr, D, options, dynatol_x, start) -> g2, g3, rule

Two-sided finite differences at order 2 or 3 (fjaco.m, get_perturbation_params_derivs_numerical_objective.m): of the derivatives of the model with respect to its variables and, in mode -1 (`D.mode`),
of the decision rule, also with respect to the standard errors and the correlations of the shocks.
"""
function numerical_higher_order_derivs(context0::Context, dr::StochSimulDecisionRule, D::ParamsDerivs, options::StochSimulOptions, dynatol_x::Float64, start::Vector{Float64})
    context = deepcopy(context0)
    m = context.models[1]
    params, params0, Σ0 = context.work.params, copy(context0.work.params), copy(m.Sigma_e)
    ws, css_ws = StochSimulWs(context, 1).dynamicws, ComputeStochSimulWs(context)
    results = context.results.model_results[1]
    shocks, np = length(D.stderr) + length(D.corr), size(D.dghx, 3)
    patterns = [tensor_pattern(context, K) for K in 2:dr.order]
    fields = D.mode == -1 ? (dr.order == 3 ? (RULE_ORDER2..., RULE_ORDER3...) : RULE_ORDER2) : ()
    # mode -2: the derivatives of the model only, for which the first-order solution is enough
    o = D.mode == -1 ? options : with_order(options, 1)
    covariance = shock_covariances(context0, D.stderr, D.corr)
    function solution(k, x)
        copyto!(params, params0)
        copyto!(m.Sigma_e, Σ0)
        k <= shocks ? copyto!(m.Sigma_e, covariance(k, x)) : (params[D.parameters[k-shocks]] = x)
        reset_steady_state_start!(context, start)
        context.modfileinfo.has_endval && (results.trends.endogenous_terminal_steady_state = copy(start))
        try
            compute_stoch_simul!(context, ws, css_ws, params, o; variance_decomposition = false)
        catch e
            info = osr_failure(e, context, options)
            info === nothing && rethrow()
            error("params_derivs: the model can't be solved with parameter $k = $x, a point of the two-sided finite differences (info = $(info[1])). Use analytic derivatives " *
                  "(analytic_derivation_mode = 0) or change its value.")
        end
        ys = copy(results.trends.endogenous_steady_state)
        exogenous = current_steady_state(context)[2]
        g = [tensor_values(context, K, length(patterns[K-1][1]), ys, exogenous, params) for K in 2:dr.order]
        isempty(fields) && return g, nothing
        return g, StochSimulDecisionRule(m, results.solution_derivatives, dr.order, ys)
    end
    values = [tensor_values(context0, K, length(patterns[K-1][1]), dr.ys, current_steady_state(context0)[2], params0) for K in 2:dr.order]
    d = [zeros(length(v), np) for v in values]
    matrix(x::AbstractVector) = reshape(x, :, 1)
    matrix(x::AbstractMatrix) = x
    rule = Dict(q => zeros(size(matrix(getfield(dr, q)))..., np) for q in fields)
    current = vcat([sqrt(Σ0[i, i]) for i in D.stderr], [context.work.Correlation_matrix[i, j] for (i, j) in D.corr], params0[D.parameters])
    for k in 1:np
        k <= shocks && isempty(fields) && continue
        x1, x0, h = difference_points(current[k], dynatol_x)
        (ga, a), (gb, b) = solution(k, x1), solution(k, x0)
        k > shocks && foreach(i -> d[i][:, k] = (ga[i] - gb[i])/h, eachindex(d))
        for q in fields
            rule[q][:, :, k] = (matrix(getfield(a, q)) - matrix(getfield(b, q)))/h
        end
    end
    tensor(K) = checked_tensor(DerivedTensor{K}(m.endogenous_nbr, length(compact_columns(m)), patterns[K-1]..., values[K-1], d[K-1]))
    return tensor(2), dr.order == 3 ? tensor(3) : nothing, rule
end
