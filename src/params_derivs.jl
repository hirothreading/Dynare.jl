# The derivatives of the model's first-order solution with respect to the parameters of the model, the standard errors and the
# correlations of the shocks. A kernel for identification, analytic_derivation (src/estimation/analytic_derivation.jl) and the method of moments.
#
# Ported from MATLAB Dynare 7.2 (Dynare Team, GPL-3): matlab/+identification/get_perturbation_params_derivs.m at order 1, its second derivatives
# (d2flag) for the parameters of the model, get_perturbation_params_derivs_numerical_objective.m, fjaco.m and hessian_sparse.m of the same folder,
# sylvester3.m and sylvester3a.m. Orders 2 and 3: params_derivs_order23.jl.

#############################################################################################
# Numbers that carry a derivative
#############################################################################################

"""
    DerivedNumber(value, derivative) <: Real

A number and its derivative in one direction (forward differentiation): the generated functions of the model, evaluated with
parameters, variables and steady state of this type, return the exact derivative of their results along that direction. It has the
operations and functions that the preprocessor writes in the Julia files.
"""
struct DerivedNumber <: Real
    v::Float64
    d::Float64
end
DerivedNumber(v::Real) = DerivedNumber(Float64(v), 0.0)
DerivedNumber(a::DerivedNumber) = a

Base.promote_rule(::Type{DerivedNumber}, ::Type{<:Real}) = DerivedNumber
Base.convert(::Type{DerivedNumber}, a::Real) = DerivedNumber(a)
Base.convert(::Type{DerivedNumber}, a::DerivedNumber) = a
Base.zero(::Type{DerivedNumber}) = DerivedNumber(0.0, 0.0)
Base.one(::Type{DerivedNumber}) = DerivedNumber(1.0, 0.0)
Base.float(a::DerivedNumber) = a

Base.:+(a::DerivedNumber) = a
Base.:-(a::DerivedNumber) = DerivedNumber(-a.v, -a.d)
Base.:+(a::DerivedNumber, b::DerivedNumber) = DerivedNumber(a.v + b.v, a.d + b.d)
Base.:-(a::DerivedNumber, b::DerivedNumber) = DerivedNumber(a.v - b.v, a.d - b.d)
Base.:*(a::DerivedNumber, b::DerivedNumber) = DerivedNumber(a.v*b.v, a.d*b.v + a.v*b.d)
Base.:/(a::DerivedNumber, b::DerivedNumber) = (q = a.v/b.v; DerivedNumber(q, (a.d - q*b.d)/b.v))
# the terms of a zero derivative are left out: 0*log(0), 0*Inf
function Base.:^(a::DerivedNumber, b::DerivedNumber)
    v = a.v^b.v
    d = 0.0
    a.d != 0 && b.v != 0 && (d += b.v*a.v^(b.v - 1)*a.d)
    b.d != 0 && !(a.v == 0 && b.v > 0) && (d += v*log(a.v)*b.d)
    return DerivedNumber(v, d)
end
Base.:^(a::DerivedNumber, b::Integer) = a^DerivedNumber(b)
Base.:^(a::DerivedNumber, b::Real) = a^DerivedNumber(b)
Base.:^(a::Real, b::DerivedNumber) = DerivedNumber(a)^b

for op in (:<, :<=, :(==), :isless)
    @eval Base.$op(a::DerivedNumber, b::DerivedNumber) = $op(a.v, b.v)
end
for f in (:isnan, :isinf, :isfinite)
    @eval Base.$f(a::DerivedNumber) = $f(a.v)
end
Base.max(a::DerivedNumber, b::DerivedNumber) = a.v >= b.v ? a : b
Base.min(a::DerivedNumber, b::DerivedNumber) = a.v <= b.v ? a : b
Base.abs(a::DerivedNumber) = DerivedNumber(abs(a.v), sign(a.v)*a.d)
for f in (:sign, :floor, :ceil)
    @eval Base.$f(a::DerivedNumber) = DerivedNumber($f(a.v), 0.0)
end
# function => its derivative at x, where the value is y
for (f, df) in ((:exp, :y), (:log, :(1/x)), (:log10, :(1/(x*log(10)))), (:sqrt, :(1/(2*y))), (:cbrt, :(1/(3*y^2))),
                (:sin, :(cos(x))), (:cos, :(-sin(x))), (:tan, :(1 + y^2)), (:asin, :(1/sqrt(1 - x^2))),
                (:acos, :(-1/sqrt(1 - x^2))), (:atan, :(1/(1 + x^2))), (:sinh, :(cosh(x))), (:cosh, :(sinh(x))),
                (:tanh, :(1 - y^2)), (:asinh, :(1/sqrt(x^2 + 1))), (:acosh, :(1/sqrt(x^2 - 1))), (:atanh, :(1/(1 - x^2))))
    @eval function Base.$f(a::DerivedNumber)
        x = a.v
        y = $f(x)
        return DerivedNumber(y, a.d == 0 ? 0.0 : $df*a.d)
    end
end
StatsFuns.normcdf(a::DerivedNumber) = DerivedNumber(normcdf(a.v), normpdf(a.v)*a.d)
StatsFuns.normpdf(a::DerivedNumber) = (y = normpdf(a.v); DerivedNumber(y, -a.v*y*a.d))

"""
    SecondDerivedNumber(v, d) <: Real

A [`DerivedNumber`](@ref) whose value `v` and derivative `d` are themselves `DerivedNumber`s: a number with its derivatives in two directions,
`v.d` and `d.v`, and its second derivative along both, `d.d`.
"""
struct SecondDerivedNumber <: Real
    v::DerivedNumber
    d::DerivedNumber
end
SecondDerivedNumber(v::Real) = SecondDerivedNumber(DerivedNumber(v), DerivedNumber(0.0, 0.0))
SecondDerivedNumber(a::SecondDerivedNumber) = a
SecondDerivedNumber(v::Real, d1::Real, d2::Real, d12::Real) = SecondDerivedNumber(DerivedNumber(v, d1), DerivedNumber(d2, d12))

Base.promote_rule(::Type{SecondDerivedNumber}, ::Type{<:Real}) = SecondDerivedNumber
Base.promote_rule(::Type{DerivedNumber}, ::Type{SecondDerivedNumber}) = SecondDerivedNumber
Base.convert(::Type{SecondDerivedNumber}, a::Real) = SecondDerivedNumber(a)
Base.convert(::Type{SecondDerivedNumber}, a::SecondDerivedNumber) = a
Base.zero(::Type{SecondDerivedNumber}) = SecondDerivedNumber(0.0)
Base.one(::Type{SecondDerivedNumber}) = SecondDerivedNumber(1.0)
Base.float(a::SecondDerivedNumber) = a

no_derivative(a::DerivedNumber) = a.v == 0 && a.d == 0
Base.:+(a::SecondDerivedNumber) = a
Base.:-(a::SecondDerivedNumber) = SecondDerivedNumber(-a.v, -a.d)
Base.:+(a::SecondDerivedNumber, b::SecondDerivedNumber) = SecondDerivedNumber(a.v + b.v, a.d + b.d)
Base.:-(a::SecondDerivedNumber, b::SecondDerivedNumber) = SecondDerivedNumber(a.v - b.v, a.d - b.d)
Base.:*(a::SecondDerivedNumber, b::SecondDerivedNumber) = SecondDerivedNumber(a.v*b.v, a.d*b.v + a.v*b.d)
Base.:/(a::SecondDerivedNumber, b::SecondDerivedNumber) = (q = a.v/b.v; SecondDerivedNumber(q, (a.d - q*b.d)/b.v))
function Base.:^(a::SecondDerivedNumber, b::SecondDerivedNumber)
    v = a.v^b.v
    d = DerivedNumber(0.0, 0.0)
    !no_derivative(a.d) && !no_derivative(b.v) && (d += b.v*a.v^(b.v - DerivedNumber(1.0))*a.d)
    no_derivative(b.d) || (a.v.v == 0 && b.v.v > 0) || (d += v*log(a.v)*b.d)
    return SecondDerivedNumber(v, d)
end
Base.:^(a::SecondDerivedNumber, b::Integer) = a^SecondDerivedNumber(b)
Base.:^(a::SecondDerivedNumber, b::Real) = a^SecondDerivedNumber(b)
Base.:^(a::Real, b::SecondDerivedNumber) = SecondDerivedNumber(a)^b
for op in (:<, :<=, :(==), :isless)
    @eval Base.$op(a::SecondDerivedNumber, b::SecondDerivedNumber) = $op(a.v.v, b.v.v)
end
for f in (:isnan, :isinf, :isfinite)
    @eval Base.$f(a::SecondDerivedNumber) = $f(a.v.v)
end
Base.max(a::SecondDerivedNumber, b::SecondDerivedNumber) = a.v.v >= b.v.v ? a : b
Base.min(a::SecondDerivedNumber, b::SecondDerivedNumber) = a.v.v <= b.v.v ? a : b
Base.abs(a::SecondDerivedNumber) = a.v.v < 0 ? -a : a
for f in (:sign, :floor, :ceil)
    @eval Base.$f(a::SecondDerivedNumber) = SecondDerivedNumber($f(a.v.v))
end
# function => its derivative at x, where the value is y (as for DerivedNumber)
for (f, df) in ((:exp, :y), (:log, :(1/x)), (:log10, :(1/(x*log(10)))), (:sqrt, :(1/(2*y))), (:cbrt, :(1/(3*y^2))),
                (:sin, :(cos(x))), (:cos, :(-sin(x))), (:tan, :(1 + y^2)), (:asin, :(1/sqrt(1 - x^2))),
                (:acos, :(-1/sqrt(1 - x^2))), (:atan, :(1/(1 + x^2))), (:sinh, :(cosh(x))), (:cosh, :(sinh(x))),
                (:tanh, :(1 - y^2)), (:asinh, :(1/sqrt(x^2 + 1))), (:acosh, :(1/sqrt(x^2 - 1))), (:atanh, :(1/(1 - x^2))))
    @eval function Base.$f(a::SecondDerivedNumber)
        x = a.v
        y = $f(x)
        return SecondDerivedNumber(y, no_derivative(a.d) ? DerivedNumber(0.0, 0.0) : $df*a.d)
    end
end
StatsFuns.normcdf(a::SecondDerivedNumber) = SecondDerivedNumber(normcdf(a.v), normpdf(a.v)*a.d)
StatsFuns.normpdf(a::SecondDerivedNumber) = (y = normpdf(a.v); SecondDerivedNumber(y, -a.v*y*a.d))

#############################################################################################
# The derivatives of the static and the dynamic model with respect to the parameters
#############################################################################################

# Whether the preprocessor wrote DynamicParamsDerivs.jl and StaticParamsDerivs.jl for the loaded model with derivatives in them: the pinned
# preprocessor writes them for every model, with zeros only unless the .mod file has a command that needs them
has_params_derivs_files() = all(s -> s !== nothing && occursin(r"^rp(_v)?\["m, s), DFunctions.loaded_sources[][17:18])

# the second derivatives of the steady state, which nothing at order 1 uses (ss_param_2nd_deriv)
struct NoSecondDerivatives <: AbstractArray{Float64, 3}
    size::NTuple{3, Int}
end
Base.size(a::NoSecondDerivatives) = a.size
Base.getindex(::NoSecondDerivatives, ::Int, ::Int, ::Int) = 0.0

"""
    static_params_jacobian(context, ys, exogenous, params, source) -> rp

The derivative of the residuals of the static model with respect to every parameter (equations x parameters), at the steady
state `ys`: MATLAB's `rp_static`.
"""
function static_params_jacobian(context::Context, ys::Vector{Float64}, exogenous::Vector{Float64}, params::Vector{Float64}, source::Symbol)
    source == :preprocessor && return Matrix{Float64}(DFunctions.SparseStaticParametersDerivatives!(ys, exogenous, params)[1])
    m = context.models[1]
    rp = zeros(m.endogenous_nbr, m.parameter_nbr)
    T = zeros(DerivedNumber, sum(m.static_tmp_nbr[1:min(2, end)]))
    residuals = zeros(DerivedNumber, m.endogenous_nbr)
    y, x, p = DerivedNumber.(ys), DerivedNumber.(exogenous), DerivedNumber.(params)
    for j in axes(rp, 2)
        p[j] = DerivedNumber(params[j], 1.0)
        DFunctions.static_resid!(T, residuals, y, x, p)
        p[j] = DerivedNumber(params[j])
        rp[:, j] .= (r -> r.d).(residuals)
    end
    return rp
end

"""
    compact_columns(model) -> columns

The columns, in the preprocessor's Jacobian (`[y(-1) y y(+1) x]`, `3n + nx`), of the variables of the dynamic model in the order of
`lead_lag_incidence`, followed by the exogenous variables: MATLAB's `+identification/legacy_dynamic_g1.m`.
"""
function compact_columns(m::Model)
    n = m.endogenous_nbr
    lli = m.lead_lag_incidence
    offset = (1 - m.maximum_endo_lag)*n   # without lags, the first row is the current period
    columns = zeros(Int, maximum(lli) + m.exogenous_nbr)
    for i in axes(lli, 1), j in 1:n
        lli[i, j] > 0 && (columns[lli[i, j]] = offset + (i - 1)*n + j)
    end
    columns[end-m.exogenous_nbr+1:end] .= 3n .+ (1:m.exogenous_nbr)
    return columns
end

"""
    dynamic_jacobian_params_derivs(context, ys, exogenous, params, dys, parameters, source) -> dg1

The total derivative of the Jacobian of the dynamic model at the steady state with respect to `parameters`, given the derivatives
`dys` of the steady state with respect to every parameter; columns: [`compact_columns`](@ref).

With `source = :preprocessor`, as MATLAB (Ratto and Iskrev, 2012, formula 7): the derivatives of the Jacobian at a given steady state
(`g1p` of DynamicParamsDerivs.jl) plus its derivatives with respect to the variables (SparseDynamicG2!.jl) times `dys`.
With `source = :forward`, the same derivative in one step, by evaluating the Jacobian with [`DerivedNumber`](@ref)s.
"""
function dynamic_jacobian_params_derivs(context::Context, ys::Vector{Float64}, exogenous::Vector{Float64}, params::Vector{Float64},
                                        dys::Matrix{Float64}, parameters::Vector{Int}, source::Symbol)
    m = context.models[1]
    n = m.endogenous_nbr
    np = m.parameter_nbr
    columns = compact_columns(m)
    position = zeros(Int, 3n + m.exogenous_nbr)
    position[columns] .= eachindex(columns)
    dg1 = zeros(n, length(columns), length(parameters))
    if source == :forward
        T = zeros(DerivedNumber, sum(m.dynamic_tmp_nbr[1:min(2, end)]))
        values = zeros(DerivedNumber, length(m.dynamic_g1_sparse_rowval))
        x = DerivedNumber.(exogenous)
        p = DerivedNumber.(params)
        for (k, j) in enumerate(parameters)
            y = DerivedNumber.(ys, view(dys, :, j))
            p[j] = DerivedNumber(params[j], 1.0)
            DFunctions.dynamic_derivatives!(T, values, repeat(y, 3), x, p, y)
            p[j] = DerivedNumber(params[j])
            for (v, row, column) in zip(values, m.dynamic_g1_sparse_rowval, m.dynamic_g1_sparse_colval)
                position[column] > 0 && (dg1[row, position[column], k] = v.d)
            end
        end
        return dg1
    end
    # the direct derivatives
    page = zeros(Int, np)
    page[parameters] .= eachindex(parameters)
    d2ys = NoSecondDerivatives((n, np, np))
    if occursin("steady_state, it_,", DFunctions.loaded_sources[][17])
        # the pinned preprocessor: compact variables, x a matrix, and an array equations x compact columns x parameters
        compact = columns[1:end-m.exogenous_nbr]
        gp = DFunctions.SparseDynamicParametersDerivatives!(repeat(ys, 3)[compact], reshape(exogenous, 1, :), params, ys, 1, dys, d2ys)[2]
        dg1 .= view(gp, :, :, parameters)
    else
        # the preprocessor of Dynare 7.2: rows (equation, column, parameter, value)
        g1p = DFunctions.SparseDynamicParametersDerivatives!(repeat(ys, 3), exogenous, params, ys, dys, d2ys)[2]
        for (row, column, j, v) in eachrow(g1p)
            k = page[Int(j)]
            k > 0 && (dg1[Int(row), position[Int(column)], k] = v)
        end
    end
    # the contribution of the steady state
    isempty(m.dynamic_g2_sparse_indices) && return dg1
    values2 = zeros(length(m.dynamic_g2_sparse_indices))
    T = zeros(sum(m.dynamic_tmp_nbr[1:min(3, end)]))
    DFunctions.dynamic_derivatives2!(T, values2, repeat(ys, 3), exogenous, params, ys)
    for (v, (row, c1, c2)) in zip(values2, m.dynamic_g2_sparse_indices)
        # each pair of columns is listed once; the exogenous variables don't depend on the parameters
        for (a, b) in (c1 == c2 ? ((c1, c2),) : ((c1, c2), (c2, c1)))
            b > 3n && continue
            variable = mod1(b, n)
            for (k, j) in enumerate(parameters)
                dg1[row, position[a], k] += v*dys[variable, j]
            end
        end
    end
    return dg1
end

"""
    steady_state_params_derivs(static_jacobian, rp, qz_criterium) -> dys

The derivatives of the steady state with respect to every parameter by the implicit function theorem, `-static_jacobian \\ rp`
(Ratto and Iskrev, 2012, equation 5; variables in declaration order).

Where the static Jacobian is singular (nonstationary variables), MATLAB inverts it on the invariant subspace of the
eigenvalues of modulus above `qz_criterium - 1`. The derivatives of the nonstationary variables are then those of one of the steady
states only (the one orthogonal to the null space), not of the one that the `steady_state_model` block gives. MATLAB does so when
the division gives a NaN; here also when it gives an infinite value or the reciprocal condition number is below `eps()`.
"""
function steady_state_params_derivs(static_jacobian::Matrix{Float64}, rp::Matrix{Float64}, qz_criterium::Float64)
    F = lu(static_jacobian; check = false)
    if issuccess(F) && matlab_rcond(static_jacobian) >= eps()
        dys = -(F\rp)
        all(isfinite, dys) && return dys
    end
    S = schur(static_jacobian)
    S = ordschur(S, abs.(S.values) .< qz_criterium - 1)
    k = count(λ -> abs(λ) < qz_criterium - 1, S.values)
    U = S.Z[:, k+1:end]
    return -U*(S.T[k+1:end, k+1:end]\(U'*rp))
end

#############################################################################################
# The Sylvester equations
#############################################################################################

"""
    sylvester3(a, b, c, d) -> x

Solves `a*x[:, :, j] + b*x[:, :, j]*c = d[:, :, j]` for every `j`, with one Schur decomposition of `c` for all of them, then improves
the solutions with the fixed-point iterations of MATLAB's sylvester3a. Ported from matlab/sylvester3.m and sylvester3a.m (Dynare 7.2).

Differences: `a` and `b` are not reduced by a QZ decomposition (MATLAB solves the reduced systems with `\\`, so that it doesn't
change the solution); MATLAB's test `i == n` for the first 2 x 2 block, which leaves out the columns already solved when a block
starts at column `n` (the number of rows of `a`), is not copied: at order 1 `c` has at most `n` columns and no block starts there.
"""
function sylvester3(a::Matrix{Float64}, b::Matrix{Float64}, c::Matrix{Float64}, d::Array{Float64, 3})
    n, m, p = size(d)
    (n == 0 || m == 0 || p == 0) && return zeros(n, m, p)
    S = schur(c)
    t, u = S.T, S.Z
    # the columns of the unknown last: n x p x m
    by_column(z) = reshape(permutedims(z, (1, 3, 2)), n*p, m)
    dt = by_column(d)*u
    x = zeros(n*p, m)
    rhs(i, k) = reshape(dt[:, k], n, p) - b*reshape(view(x, :, 1:i-1)*view(t, 1:i-1, k), n, p)
    i = 1
    while i <= m
        if i == m || t[i+1, i] == 0
            x[:, i] = vec((a + b*t[i, i])\rhs(i, i))
            i += 1
        else
            z = [a+b*t[i, i] b*t[i+1, i]; b*t[i, i+1] a+b*t[i+1, i+1]]\[rhs(i, i); rhs(i, i + 1)]
            x[:, i] = vec(z[1:n, :])
            x[:, i+1] = vec(z[n+1:2n, :])
            i += 2
        end
    end
    y = permutedims(reshape(x*u', n, p, m), (1, 3, 2))
    # sylvester3a
    F = lu(a)
    ab = F\b
    for j in 1:p
        ad = F\d[:, :, j]
        yj = y[:, :, j]
        for _ in 1:500
            z = ad - ab*yj*c
            gap = maximum(abs, z - yj)
            yj = z
            gap > 1e-8 || break
        end
        y[:, :, j] = yj
    end
    return y
end

#############################################################################################
# The derivatives of the solution
#############################################################################################

"""
    ParamsDerivs

The derivatives of the first-order solution with respect to the parameters ([`params_derivs`](@ref)), in the layout of MATLAB's
`DERIVS` (get_perturbation_params_derivs.m, Dynare 7.2). The parameters are always in the order: the `np1` standard errors (`stderr`), the `np2`
correlations (`corr`), the `np3` parameters of the model (`parameters`), each in the order given; `np = np1 + np2 + np3`. "DR order" is the order
of the decision rule (`order_var`: static, backward, both, forward variables), `n` the number of variables, `nx` of shocks, `ns` of states.

- `dYss` (`n x np3`): the steady state, in DR order;
- `dg1` (`n x nc x np3`): the Jacobian of the dynamic model. Rows: the equations; columns: the variables in the order of
  `lead_lag_incidence` (`t-1`, `t`, `t+1`, each in declaration order), then the shocks. (The header of the MATLAB file says "in DR order".);
- `dghx` (`n x ns x np`) and `dghu` (`n x nx x np`): the decision rule, rows and states in DR order, shocks in declaration order; zero for the
  standard errors and the correlations;
- `dOm` (`n x n x np`): `ghu*Sigma_e*ghu'`, in DR order;
- `dSigma_e`, `dCorrelation_matrix` (`nx x nx x np`): in declaration order.

With `second = true`, the second derivatives with respect to the parameters of the model alone (empty otherwise): `d2Yss` (`n x pairs`), `d2ghx`
(`n x ns x pairs`) and `d2ghu` (`n x nx x pairs`), for the pairs `i >= j` in the order (1,1), (2,1), (2,2), (3,1), ... MATLAB's `d2KalmanA` and `d2Om`,
which also hold the pairs with the standard errors and correlations, follow from them.

`mode` is MATLAB's `analytic_derivation_mode`. The derivatives of the transition matrix of the state-space form are `dghx` in the columns
of the states (`nstatic .+ (1:ns)`) and zeros elsewhere.
"""
struct ParamsDerivs
    mode::Int
    stderr::Vector{Int}
    corr::Vector{Tuple{Int, Int}}
    parameters::Vector{Int}
    order_var::Vector{Int}
    dYss::Matrix{Float64}
    dg1::Array{Float64, 3}
    dghx::Array{Float64, 3}
    dghu::Array{Float64, 3}
    dOm::Array{Float64, 3}
    dSigma_e::Array{Float64, 3}
    dCorrelation_matrix::Array{Float64, 3}
    d2Yss::Matrix{Float64}
    d2ghx::Array{Float64, 3}
    d2ghu::Array{Float64, 3}
end

"""
    params_derivs(context, parameters; stderr = Int[], corr = Tuple{Int, Int}[], mode = 0, kwargs...) -> ParamsDerivs

The derivatives of the first-order solution of the model with respect to the standard errors of the shocks `stderr`, the
correlations of the shocks `corr` (pairs) and the parameters of the model `parameters` (indices in declaration order), at the
current parameters and solution of `context`. Ported from matlab/+identification/get_perturbation_params_derivs.m (Dynare 7.2) at order 1,
with `second = true` with the second derivatives with respect to the parameters of the model (`d2flag`). The layout of the result: [`ParamsDerivs`](@ref).

`mode` is MATLAB's `analytic_derivation_mode`:
- `0`: analytic, with generalized Sylvester equations (Ratto and Iskrev, 2012);
- `1`: analytic, with Kronecker products (Iskrev, 2010): the same derivatives, with a system of `n^2` equations;
- `-1`: two-sided finite differences of the whole solution;
- `-2`: two-sided finite differences of the steady state and of the Jacobian, then the equations of mode 0.

The modes differ where MATLAB's do. When the `steady_state_model` block changes parameters (which the preprocessor calls endogenous
parameters), modes 0 and 1 hold them constant and only -1 and -2 give the derivatives of the solution. When the steady state is
found by the numerical solver, the finite differences are wrong if the solver accepts the steady state it starts from at the perturbed
parameters (steps of `dynatol_x`, 1e-5, against a tolerance of 6e-6 on the residuals): use modes 0 and 1. When a correlation is in `corr`, mode -1
keeps the other calibrated covariances constant and the analytic modes keep the correlations constant.

Keywords:
- `dr`: the decision rule (default: the solution in `context`, which must be the solution at the current parameters);
- `options`: the `StochSimulOptions` of the solution, for modes -1 and -2; its `qz_criterium` is also used for a singular static Jacobian;
- `dynatol_x = 1e-5`: the step, relative to `max(|x|, 1)` (MATLAB's `options_.dynatol.x`);
- `steady_state_start`: where the numerical computation of the steady state starts in modes -1 and -2 (MATLAB's `oo_.steady_state`);
- `source`: where the derivatives of the model itself come from in modes 0 and 1; both are exact. `:forward` (default): forward
  differentiation of the model's functions, for any model. `:preprocessor`: the files DynamicParamsDerivs.jl and StaticParamsDerivs.jl, as
  MATLAB; the preprocessor writes them only for a .mod file with `identification` or an `analytic_derivation` option, aborts there on a model with
  `STEADY_STATE()` and writes them wrongly with temporary terms (an error here); without these, Julia takes minutes to compile them for a
  medium-scale model (Smets and Wouters).

The second derivatives are exact in modes 0 and 1 (forward differentiation of the functions of the model, twice) and come in mode -2 from the
finite differences of the steady state and of the Jacobian of hessian_sparse.m (`gstep`: `options_.gstep`); not in mode -1 (an error). On a singular
static Jacobian the second derivatives of the steady state are taken on the same subspace as the first ones, with all their terms (MATLAB
leaves out those of the curvature of the model, with a message).

`context` is not changed (modes -1 and -2 work on a copy).
"""
function params_derivs(context::Context, parameters::AbstractVector{<:Integer};
                       stderr::AbstractVector{<:Integer} = Int[],
                       corr::AbstractVector{<:Tuple{Integer, Integer}} = Tuple{Int, Int}[],
                       mode::Integer = 0,
                       dr::Union{Nothing, StochSimulDecisionRule} = nothing,
                       options::StochSimulOptions = StochSimulOptions(),
                       dynatol_x::Float64 = 1e-5,
                       steady_state_start::AbstractVector{Float64} = mode_search_steady_state_start(context),
                       source::Symbol = :forward,
                       second::Bool = false,
                       gstep::AbstractVector{Float64} = [1e-2, 1.0])
    m = context.models[1]
    second && mode == -1 && error("params_derivs: the second derivatives are not supported with analytic_derivation_mode = -1")
    check_params_derivs_arguments(context, parameters, stderr, corr, mode, options, source)
    ensure_model_functions!(context)
    parameters = Vector{Int}(parameters)
    stderr = Vector{Int}(stderr)
    corr = Tuple{Int, Int}[(i, j) for (i, j) in corr]
    results = context.results.model_results[1]
    dr === nothing && (dr = StochSimulDecisionRule(m, [results.linearrationalexpectations.g1], 1, copy(results.trends.endogenous_steady_state)))
    n, nx, ns = m.endogenous_nbr, m.exogenous_nbr, dr.nspred
    nshock = length(stderr) + length(corr)
    np = nshock + length(parameters)

    dSigma_e = mode == -1 ? numerical_dSigma_e(context, stderr, corr, np, dynatol_x) : analytic_dSigma_e(context, stderr, corr, np)
    dCorrelation_matrix = zeros(nx, nx, np)
    for (k, (i, j)) in enumerate(corr)
        dCorrelation_matrix[i, j, length(stderr)+k] = dCorrelation_matrix[j, i, length(stderr)+k] = 1.0
    end

    if mode < 0
        dYss, dg1, dghx3, dghu3 = numerical_params_derivs(context, parameters, options, dynatol_x, Vector{Float64}(steady_state_start))
    else
        dYss, dg1, d2Yss, d2g1 = analytic_params_derivs(context, dr, parameters, options.LRE_options.generalized_schur.criterium, source; second = second)
    end
    if mode == -2 && second
        d2Yss, d2g1 = numerical_second_params_derivs(context, parameters, options, gstep, Vector{Float64}(steady_state_start))
    end
    if mode != -1
        g1 = compact_jacobian(context, dr.ys)
        dghx3, dghu3 = mode == 1 ? kronecker_params_derivs(m, dr, g1, dg1) : sylvester_params_derivs(m, dr, g1, dg1)
    end
    if second
        d2ghx, d2ghu = second_solution_params_derivs(m, dr, g1, dg1, d2g1, dghx3, dghu3)
    else
        d2Yss, d2ghx, d2ghu = zeros(0, 0), zeros(0, 0, 0), zeros(0, 0, 0)
    end

    dghx = zeros(n, ns, np)
    dghu = zeros(n, nx, np)
    dghx[:, :, nshock+1:end] = dghx3
    dghu[:, :, nshock+1:end] = dghu3
    dOm = zeros(n, n, np)
    Σghu = m.Sigma_e*dr.ghu'
    for k in 1:np
        if k <= nshock
            dOm[:, :, k] = dr.ghu*dSigma_e[:, :, k]*dr.ghu'
        else
            a = dghu[:, :, k]*Σghu
            dOm[:, :, k] = a + a'
        end
    end
    return ParamsDerivs(mode, stderr, corr, parameters, dr.order_var, dYss, dg1, dghx, dghu, dOm, dSigma_e, dCorrelation_matrix,
                        d2Yss, d2ghx, d2ghu)
end

function check_params_derivs_arguments(context::Context, parameters, stderr, corr, mode, options, source)
    m = context.models[1]
    mode in (0, 1, -1, -2) || error("params_derivs: analytic_derivation_mode = $mode: the modes are 0, 1, -1 and -2")
    source in (:forward, :preprocessor) || error("params_derivs: source = :$source: it is :forward or :preprocessor")
    m.exogenous_deterministic_nbr > 0 &&
        error("params_derivs: not compatible with deterministic exogenous variables, please declare as endogenous.")
    options.order == 1 || error("params_derivs: order = $(options.order): the derivatives of the first-order solution (those of orders 2 and 3: higher_order_params_derivs)")
    options.loglinear && error("params_derivs: the derivatives are not compatible with the option loglinear")
    (is_discretionary_policy(context) || context.modfileinfo.has_ramsey_model) &&
        error("params_derivs: discretionary_policy and ramsey_policy are not supported yet")
    m.n_current == m.endogenous_nbr ||
        error("params_derivs: some variables don't appear as current in the model: this is not supported")
    distinct(x, n, what) = (all(i -> 1 <= i <= n, x) && allunique(x)) ||
        error("params_derivs: $what: distinct indices from 1 to $n are needed")
    distinct(parameters, m.parameter_nbr, "parameters")
    distinct(stderr, m.exogenous_nbr, "stderr")
    (all(((i, j),) -> 1 <= i <= m.exogenous_nbr && 1 <= j <= m.exogenous_nbr && i != j, corr) && allunique(minmax(i, j) for (i, j) in corr)) ||
        error("params_derivs: corr: distinct pairs of two different shocks are needed")
    return nothing
end

# the derivatives of Sigma_e: a standard deviation changes the covariances at given correlations
function analytic_dSigma_e(context::Context, stderr, corr, np::Int)
    Σ = context.models[1].Sigma_e
    C = context.work.Correlation_matrix
    nx = size(Σ, 1)
    dΣ = zeros(nx, nx, np)
    for (k, i) in enumerate(stderr)
        dΣ[i, i, k] = 2*sqrt(Σ[i, i])
        isdiag(Σ) && continue
        for j in 1:nx
            j != i && (dΣ[i, j, k] = dΣ[j, i, k] = C[i, j]*sqrt(Σ[j, j]))
        end
    end
    for (k, (i, j)) in enumerate(corr)
        dΣ[i, j, length(stderr)+k] = dΣ[j, i, length(stderr)+k] = sqrt(Σ[i, i])*sqrt(Σ[j, j])
    end
    return dΣ
end

# the two points of fjaco.m around x and the distance between them
function difference_points(x::Float64, dynatol_x::Float64)
    h = dynatol_x*max(abs(x), 1.0)
    return x + h, x - h, (x + h) - (x - h)
end

# the derivatives of Sigma_e by finite differences of matlab/set_all_parameters.m, with the calibrated covariances of
# matlab/estimation/check_for_calibrated_covariances.m (Dynare 7.2), which are kept when a correlation is among the parameters
function numerical_dSigma_e(context::Context, stderr, corr, np::Int, dynatol_x::Float64)
    work = context.work
    Σ0 = context.models[1].Sigma_e
    nx = size(Σ0, 1)
    covariance = shock_covariances(context, stderr, corr)
    dΣ = zeros(nx, nx, np)
    values = vcat([sqrt(Σ0[i, i]) for i in stderr], [work.Correlation_matrix[i, j] for (i, j) in corr])
    for (k, x) in enumerate(values)
        x1, x0, h = difference_points(x, dynatol_x)
        dΣ[:, :, k] = (covariance(k, x1) - covariance(k, x0))/h
    end
    return dΣ
end

# covariance(k, x): Sigma_e with the value x of the k-th of the standard errors and correlations
function shock_covariances(context::Context, stderr, corr)
    work = context.work
    Σ0 = context.models[1].Sigma_e
    pairs = Set(minmax(i, j) for (i, j) in corr)
    kept = isempty(corr) ? CartesianIndex{2}[] :
        [I for I in CartesianIndices(Σ0) if I[1] != I[2] && work.calibrated_Sigma_e[I] != 0 && !(minmax(I[1], I[2]) in pairs)]
    return function (k, x)
        Σ, C = copy(Σ0), copy(work.Correlation_matrix)
        if k <= length(stderr)
            Σ[stderr[k], stderr[k]] = x^2
        else
            i, j = corr[k-length(stderr)]
            C[i, j] = C[j, i] = x
        end
        D = Diagonal(sqrt.(diag(Σ)))
        Σ = D*C*D
        Σ[kept] = work.calibrated_Sigma_e[kept]
        return Σ
    end
end

# the Jacobian of the dynamic model at the steady state ys, with the columns of compact_columns
function compact_jacobian(context::Context, ys::Vector{Float64})
    m = context.models[1]
    J = get_dynamic_jacobian!(DynamicWs(context), context.work.params, repeat(ys, 3), current_steady_state(context)[2], ys, m, 2)
    return Matrix{Float64}(J[:, compact_columns(m)])
end

# modes 0 and 1: the derivatives of the steady state (DR order) and of the Jacobian of the dynamic model
function analytic_params_derivs(context::Context, dr::StochSimulDecisionRule, parameters::Vector{Int}, qz_criterium::Float64, source::Symbol;
                                second::Bool = false)
    m = context.models[1]
    n, nc = m.endogenous_nbr, length(compact_columns(m))
    isempty(parameters) && return zeros(n, 0), zeros(n, nc, 0), zeros(n, 0), zeros(n, nc, 0)
    source == :preprocessor && !has_params_derivs_files() &&
        error("params_derivs: the preprocessor wrote no derivatives with respect to the parameters (DynamicParamsDerivs.jl and " *
              "StaticParamsDerivs.jl): it does for a .mod file with identification or an analytic_derivation option; or use source = :forward")
    # the 7.2 build doesn't declare the vector T; the pinned one leaves it at zero in the dynamic file: the derivatives would be wrong
    source == :preprocessor && any(s -> occursin("T[", s), DFunctions.loaded_sources[][17:18]) &&
        error("params_derivs: the files of the preprocessor with the derivatives with respect to the parameters can't be used with " *
              "temporary terms (it writes them wrongly for Julia): run without usetmpterms, or use source = :forward")
    params = context.work.params
    exogenous = current_steady_state(context)[2]
    static_jacobian = Matrix{Float64}(get_static_jacobian!(StaticWs(context), params, dr.ys, exogenous, m))
    rp = static_params_jacobian(context, dr.ys, exogenous, params, source)
    dys = steady_state_params_derivs(static_jacobian, rp, qz_criterium)
    dg1 = dynamic_jacobian_params_derivs(context, dr.ys, exogenous, params, dys, parameters, source)
    second || return dys[dr.order_var, parameters], dg1, zeros(n, 0), zeros(n, nc, 0)
    d2ys = steady_state_params_derivs(static_jacobian, static_params_curvature(context, dr.ys, exogenous, params, dys, parameters), qz_criterium)
    d2g1 = dynamic_jacobian_second_params_derivs(context, dr.ys, exogenous, params, dys, d2ys, parameters)
    return dys[dr.order_var, parameters], dg1, d2ys[dr.order_var, :], d2g1
end

# the pairs i >= j of 1:np in the order of the second derivatives
parameter_pairs(np::Int) = [(i, j) for i in 1:np for j in 1:i]

"""
    static_params_curvature(context, ys, exogenous, params, dys, parameters) -> r

The second derivatives of the residuals of the static model with respect to each pair of `parameters` along the first derivatives `dys` of the
steady state: `rpp_static + gam` of get_perturbation_params_derivs.m (Ratto and Iskrev, 2012, equation 15). Minus the static Jacobian's inverse
times `r` gives the second derivatives of the steady state.
"""
function static_params_curvature(context::Context, ys::Vector{Float64}, exogenous::Vector{Float64}, params::Vector{Float64},
                                 dys::Matrix{Float64}, parameters::Vector{Int})
    m = context.models[1]
    pairs = parameter_pairs(length(parameters))
    r = zeros(m.endogenous_nbr, length(pairs))
    T = zeros(SecondDerivedNumber, sum(m.static_tmp_nbr[1:min(2, end)]))
    residuals = zeros(SecondDerivedNumber, m.endogenous_nbr)
    x, p = SecondDerivedNumber.(exogenous), SecondDerivedNumber.(params)
    for (k, (i, j)) in enumerate(pairs)
        a, b = parameters[i], parameters[j]
        y = SecondDerivedNumber.(ys, view(dys, :, a), view(dys, :, b), 0.0)
        p[a] = SecondDerivedNumber(params[a], 1.0, a == b, 0.0)
        p[b] = SecondDerivedNumber(params[b], a == b, 1.0, 0.0)
        DFunctions.static_resid!(T, residuals, y, x, p)
        p[a], p[b] = SecondDerivedNumber(params[a]), SecondDerivedNumber(params[b])
        r[:, k] .= (z -> z.d.d).(residuals)
    end
    return r
end

# the total second derivatives of the Jacobian of the dynamic model at the steady state (columns: compact_columns) for each pair of parameters
function dynamic_jacobian_second_params_derivs(context::Context, ys::Vector{Float64}, exogenous::Vector{Float64}, params::Vector{Float64},
                                               dys::Matrix{Float64}, d2ys::Matrix{Float64}, parameters::Vector{Int})
    m = context.models[1]
    columns = compact_columns(m)
    position = zeros(Int, 3*m.endogenous_nbr + m.exogenous_nbr)
    position[columns] .= eachindex(columns)
    pairs = parameter_pairs(length(parameters))
    d2g1 = zeros(m.endogenous_nbr, length(columns), length(pairs))
    T = zeros(SecondDerivedNumber, sum(m.dynamic_tmp_nbr[1:min(2, end)]))
    values = zeros(SecondDerivedNumber, length(m.dynamic_g1_sparse_rowval))
    x, p = SecondDerivedNumber.(exogenous), SecondDerivedNumber.(params)
    for (k, (i, j)) in enumerate(pairs)
        a, b = parameters[i], parameters[j]
        y = SecondDerivedNumber.(ys, view(dys, :, a), view(dys, :, b), view(d2ys, :, k))
        p[a] = SecondDerivedNumber(params[a], 1.0, a == b, 0.0)
        p[b] = SecondDerivedNumber(params[b], a == b, 1.0, 0.0)
        DFunctions.dynamic_derivatives!(T, values, repeat(y, 3), x, p, y)
        p[a], p[b] = SecondDerivedNumber(params[a]), SecondDerivedNumber(params[b])
        for (v, row, column) in zip(values, m.dynamic_g1_sparse_rowval, m.dynamic_g1_sparse_colval)
            position[column] > 0 && (d2g1[row, position[column], k] = v.d.d)
        end
    end
    return d2g1
end

# modes -1 and -2: two-sided finite differences of the solution at each parameter (fjaco.m,
# get_perturbation_params_derivs_numerical_objective.m): the steady state (DR order), the Jacobian, ghx and ghu
function numerical_params_derivs(context0::Context, parameters::Vector{Int}, options::StochSimulOptions, dynatol_x::Float64,
                                 steady_state_start::Vector{Float64})
    m = context0.models[1]
    params0 = copy(context0.work.params)
    f = solution_function(context0, options, steady_state_start)
    solution(j, x) = f([j], [x])
    n, np = m.endogenous_nbr, length(parameters)
    dYss, dg1 = zeros(n, np), zeros(n, length(compact_columns(m)), np)
    dghx, dghu = zeros(n, m.n_states, np), zeros(n, m.exogenous_nbr, np)
    for (k, j) in enumerate(parameters)
        x1, x0, h = difference_points(params0[j], dynatol_x)
        s1, s0 = solution(j, x1), solution(j, x0)
        dYss[:, k] = (s1[1] - s0[1])/h
        for (d, a, b) in ((dg1, s1[2], s0[2]), (dghx, s1[3], s0[3]), (dghu, s1[4], s0[4]))
            d[:, :, k] = (a - b)/h
        end
    end
    return dYss, dg1, dghx, dghu
end

"""
    numerical_second_params_derivs(context, parameters, options, gstep, steady_state_start) -> d2Yss, d2g1

The second derivatives of the steady state (DR order) and of the Jacobian of the dynamic model (columns: [`compact_columns`](@ref)) by the finite
differences of matlab/+identification/hessian_sparse.m (Dynare 7.2), mode -2: the formulas and steps of [`dynare_hessian`](@ref).
"""
function numerical_second_params_derivs(context0::Context, parameters::Vector{Int}, options::StochSimulOptions, gstep::AbstractVector{Float64},
                                        steady_state_start::Vector{Float64})
    f = solution_function(context0, options, steady_state_start)
    x = context0.work.params[parameters]
    np = length(x)
    n = context0.models[1].endogenous_nbr
    value(moves...) = (y = copy(x); foreach(((i, h),) -> y[i] += h, moves); s = f(parameters, y); vcat(s[1], vec(s[2])))
    h = max.(abs.(x), sqrt(gstep[1])).*eps()^(1/6).*gstep[2]
    h1 = (x .+ h) .- x
    h_1 = x .- (x .- h)
    f0 = value()
    fp = [value((i, h1[i])) for i in 1:np]
    fm = [value((i, -h_1[i])) for i in 1:np]
    out = zeros(length(f0), (np*(np + 1)) ÷ 2)
    for (k, (i, j)) in enumerate(parameter_pairs(np))
        if i == j
            out[:, k] = (fp[i] + fm[i] - 2*f0)/(h1[i]*h_1[i])
        else
            out[:, k] = -(-value((i, h1[i]), (j, h_1[j])) - value((i, -h1[i]), (j, -h_1[j])) + (fp[i] + fm[i] - f0) + (fp[j] + fm[j] - f0))/(2*h1[i]*h_1[j])
        end
    end
    return out[1:n, :], reshape(out[n+1:end, :], n, :, size(out, 2))
end

# the solution of the model as a function of the values of some parameters: f(parameters, values) -> steady state (DR order), Jacobian (columns:
# compact_columns), ghx, ghu. It works on a copy of the context; every solution starts from the same steady state
function solution_function(context0::Context, options::StochSimulOptions, steady_state_start::Vector{Float64})
    context = deepcopy(context0)
    m = context.models[1]
    params = context.work.params
    params0 = copy(params)
    model_results = context.results.model_results[1]
    columns = compact_columns(m)
    ws = StochSimulWs(context, 1).dynamicws
    css_ws = ComputeStochSimulWs(context)
    return function (parameters, values)
        copyto!(params, params0)
        params[parameters] = values
        # every solution starts from the same steady state
        model_results.trends.endogenous_steady_state = copy(steady_state_start)
        context.modfileinfo.has_endval && (model_results.trends.endogenous_terminal_steady_state = copy(steady_state_start))
        try
            compute_stoch_simul!(context, ws, css_ws, params, options; variance_decomposition = false)
        catch e
            info = osr_failure(e, context, options)
            info === nothing && rethrow()
            point = join(("$(get_parameter(context.symboltable)[j]) = $x" for (j, x) in zip(parameters, values)), ", ")
            error("params_derivs: the model can't be solved with the parameter $point, a point of the " *
                  "two-sided finite differences (info = $(info[1]), $(first(sprint(showerror, e), 300))). Use analytic derivatives " *
                  "(analytic_derivation_mode = 0) or change its value.")
        end
        dr = StochSimulDecisionRule(m, [model_results.linearrationalexpectations.g1], 1, copy(model_results.trends.endogenous_steady_state))
        return dr.ys[dr.order_var], Matrix{Float64}(ws.derivatives[1][:, columns]), dr.ghx, dr.ghu
    end
end

# the numbers of the columns of the compact Jacobian of the variables at t-1, t and t+1, in DR order; 0: the variable doesn't appear
function dr_columns(m::Model, order_var::Vector{Int})
    lli = m.lead_lag_incidence
    absent = zeros(Int, m.endogenous_nbr)
    klag = m.maximum_endo_lag > 0 ? lli[1, order_var] : absent
    kcurr = lli[1+(m.maximum_endo_lag > 0), order_var]
    klead = m.maximum_endo_lead > 0 ? lli[end, order_var] : absent
    return klag, kcurr, klead
end

"""
    sylvester_params_derivs(model, dr, g1, dg1) -> dghx, dghu

The derivatives of the first-order decision rule from those of the Jacobian (modes 0 and -2). With `A = fy0 + fy+ ghx` (rows and columns in
DR order) and `B = fy+`, the differential of the equation of `ghx` is `A dghx + B dghx ghx_states = -dg1 zx`, and that of the equation of `ghu`,
`A dghu = -(dfu + dA ghu)`.
"""
function sylvester_params_derivs(m::Model, dr::StochSimulDecisionRule, g1::Matrix{Float64}, dg1::Array{Float64, 3})
    n, ns, np = m.endogenous_nbr, dr.nspred, size(dg1, 3)
    klag, kcurr, klead = dr_columns(m, dr.order_var)
    states = dr.nstatic .+ (1:ns)
    forward = findall(>(0), klead)
    lead = klead[forward]
    shocks = size(g1, 2)-m.exogenous_nbr+1:size(g1, 2)
    ghx, ghu = dr.ghx, dr.ghu
    A = g1[:, kcurr]
    A[:, states] += g1[:, lead]*ghx[forward, :]
    B = zeros(n, n)
    B[:, forward] = g1[:, lead]
    zx = [Matrix{Float64}(I, ns, ns); ghx; ghx[forward, :]*ghx[states, :]]
    dynamic = [klag[states]; kcurr; lead]
    d = zeros(n, ns, np)
    for k in 1:np
        d[:, :, k] = -dg1[:, dynamic, k]*zx
    end
    dghx = sylvester3(A, B, ghx[states, :], d)
    dghu = zeros(n, m.exogenous_nbr, np)
    F = lu(A)
    for k in 1:np
        dA = dg1[:, kcurr, k]
        dA[:, states] += dg1[:, lead, k]*ghx[forward, :] + g1[:, lead]*dghx[forward, :, k]
        dghu[:, :, k] = -(F\(dg1[:, shocks, k] + dA*ghu))
    end
    return dghx, dghu
end

"""
    second_solution_params_derivs(model, dr, g1, dg1, d2g1, dghx, dghu) -> d2ghx, d2ghu

The second derivatives of the first-order decision rule for each pair of parameters from those of the Jacobian (`d2g1`): the equations of
[`sylvester_params_derivs`](@ref) differentiated once more (Ratto and Iskrev, 2012, equations 17 and 18; the last section of
get_perturbation_params_derivs.m). With `C = ghx_states`, `A d2ghx + B d2ghx C = -(...)`, the same matrices `A` and `B`.
"""
function second_solution_params_derivs(m::Model, dr::StochSimulDecisionRule, g1::Matrix{Float64}, dg1::Array{Float64, 3}, d2g1::Array{Float64, 3},
                                       dghx::Array{Float64, 3}, dghu::Array{Float64, 3})
    n, ns, nx, np = m.endogenous_nbr, dr.nspred, m.exogenous_nbr, size(dg1, 3)
    klag, kcurr, klead = dr_columns(m, dr.order_var)
    states = dr.nstatic .+ (1:ns)
    forward = findall(>(0), klead)
    lead = klead[forward]
    lag = klag[states]
    shocks = size(g1, 2)-nx+1:size(g1, 2)
    X, U = dr.ghx, dr.ghu
    C = X[states, :]
    Gp = g1[:, lead]
    # (dG X)-type products act on the forward variables only
    fw(Z) = Z[forward, :]
    st(Z) = Z[states, :]
    A = g1[:, kcurr]
    A[:, states] += Gp*fw(X)
    B = zeros(n, n)
    B[:, forward] = Gp
    # the first derivatives of A
    dA = dg1[:, kcurr, :]
    for i in 1:np
        dA[:, states, i] += dg1[:, lead, i]*fw(X) + Gp*fw(dghx[:, :, i])
    end
    pairs = parameter_pairs(np)
    rhs = zeros(n, ns, length(pairs))
    for (k, (i, j)) in enumerate(pairs)
        Xi, Xj = dghx[:, :, i], dghx[:, :, j]
        rhs[:, :, k] = -(d2g1[:, lag, k] + d2g1[:, kcurr, k]*X + d2g1[:, lead, k]*(fw(X)*C) +
                         dg1[:, kcurr, i]*Xj + dg1[:, kcurr, j]*Xi +
                         dg1[:, lead, i]*(fw(Xj)*C + fw(X)*st(Xj)) + dg1[:, lead, j]*(fw(Xi)*C + fw(X)*st(Xi)) +
                         Gp*(fw(Xi)*st(Xj) + fw(Xj)*st(Xi)))
    end
    d2ghx = sylvester3(A, B, C, rhs)
    d2ghu = zeros(n, nx, length(pairs))
    F = lu(A)
    for (k, (i, j)) in enumerate(pairs)
        d2A = d2g1[:, kcurr, k]
        d2A[:, states] += d2g1[:, lead, k]*fw(X) + dg1[:, lead, i]*fw(dghx[:, :, j]) + dg1[:, lead, j]*fw(dghx[:, :, i]) + Gp*fw(d2ghx[:, :, k])
        d2ghu[:, :, k] = -(F\(d2g1[:, shocks, k] + d2A*U + dA[:, :, i]*dghu[:, :, j] + dA[:, :, j]*dghu[:, :, i]))
    end
    return d2ghx, d2ghu
end

"""
    kronecker_params_derivs(model, dr, g1, dg1) -> dghx, dghu

The same derivatives as [`sylvester_params_derivs`](@ref) with Kronecker products (mode 1; Iskrev, 2010, appendix A, equations 31 to 33), for the
transition matrix `K` of all the variables: `F(p, K) = GAM0 K - GAM1 K K - GAM2 = 0` with `GAM0 = fy0`, `GAM1 = -fy+`, `GAM2 = -fy-`.
"""
function kronecker_params_derivs(m::Model, dr::StochSimulDecisionRule, g1::Matrix{Float64}, dg1::Array{Float64, 3})
    n, nx, np = m.endogenous_nbr, m.exogenous_nbr, size(dg1, 3)
    klag, kcurr, klead = dr_columns(m, dr.order_var)
    states = dr.nstatic .+ (1:dr.nspred)
    # the columns k of the Jacobian or of its derivatives, zero where the variable doesn't appear
    function full_columns(z, k)
        out = zeros(n, n, size(z, 3))
        out[:, findall(>(0), k), :] = z[:, filter(>(0), k), :]
        return out
    end
    In = Matrix{Float64}(I, n, n)
    K = zeros(n, n)
    K[:, states] = dr.ghx
    GAM0 = full_columns(g1, kcurr)[:, :, 1]
    GAM1 = -full_columns(g1, klead)[:, :, 1]
    GAM3 = -g1[:, end-nx+1:end]
    dGAM0 = reshape(full_columns(dg1, kcurr), n*n, np)
    dGAM1 = -reshape(full_columns(dg1, klead), n*n, np)
    dGAM2 = -reshape(full_columns(dg1, klag), n*n, np)
    dGAM3 = -reshape(dg1[:, end-nx+1:end, :], n*nx, np)
    dF_dK = kron(In, GAM0) - kron(K', GAM1) - kron(In, GAM1*K)
    Fp = kron(K', In)*dGAM0 - kron((K')^2, In)*dGAM1 - dGAM2
    dK = -(dF_dK\Fp)
    invM = inv(GAM0 - GAM1*K)
    dghu = -kron((invM*GAM3)', invM)*(dGAM0 - kron(K', In)*dGAM1 - kron(In, GAM1)*dK) + kron(Matrix{Float64}(I, nx, nx), invM)*dGAM3
    return reshape(dK, n, n, np)[:, states, :], reshape(dghu, n, nx, np)
end

include("params_derivs_order23.jl")
include("pruned_state_space_derivs.jl")
