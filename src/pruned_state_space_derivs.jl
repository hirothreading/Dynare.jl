# The derivatives of the pruned state space of orders 2 and 3, and of its moments, with respect to the parameters: the equations of pruned_state_space_system
# (stoch_simul_pruned.jl) with matrices that carry their derivatives (DerivedMatrix, params_derivs_order23.jl).
#
# Ported from MATLAB Dynare 7.2 (Dynare Team, GPL-3): the parts of matlab/+pruned_SS/pruned_state_space_system.m for compute_derivs = 1, and prodmom_deriv.m, by Isserlis'
# theorem (gaussian_product_moment).

# vectors are matrices of one column
Base.vec(a::DerivedMatrix) = reshape(a, length(a), 1)
Base.getindex(a::DerivedMatrix, i::AbstractVector) = a[i, :]
Base.:-(J::UniformScaling, a::DerivedMatrix) = DerivedMatrix(J - a.v, (-a).d)
function Base.:\(a::DerivedMatrix, b::DerivedMatrix)
    F = lu(a.v)
    x = F\b.v
    d = map(zip(a.d, b.d)) do (da, db)
        r = add_terms(db, da === nothing ? nothing : -da*x)
        r === nothing ? nothing : F\r
    end
    return DerivedMatrix(x, Vector{Union{Nothing, Matrix{Float64}}}(d))
end
pruned_col(a::DerivedMatrix) = a

function pruned_blocks(m::Int, n::Int, blocks::Pair{<:Tuple, DerivedMatrix}...)
    np = parameters_nbr(last(first(blocks)))
    v = zeros(m, n)
    foreach(((k, x),) -> v[k...] = x.v, blocks)
    d = Vector{Union{Nothing, Matrix{Float64}}}(nothing, np)
    for j in 1:np
        all(((_, x),) -> x.d[j] === nothing, blocks) && continue
        y = zeros(m, n)
        foreach(((k, x),) -> x.d[j] === nothing || (y[k...] = x.d[j]), blocks)
        d[j] = y
    end
    return DerivedMatrix(v, d)
end
pruned_column(n::Int, blocks::Pair{<:AbstractVector, DerivedMatrix}...) = pruned_blocks(n, 1, ((k, :) => x for (k, x) in blocks)...)

pruned_value(a::DerivedMatrix) = a.v
function pruned_zero!(X::DerivedMatrix, i, j)
    X.v[i, j] .= 0
    foreach(x -> x === nothing || (x[i, j] .= 0), X.d)
    return X
end
# the elements that MATLAB counts as zero, of the variance and of each derivative
function pruned_numerical_zeros!(X::DerivedMatrix)
    foreach(x -> x === nothing || (x[abs.(x) .< 1e-12] .= 0), (X.v, X.d...))
    return X
end
function pruned_standard_deviations(V::DerivedMatrix)
    σ = sqrt.(diag(V.v))
    return DerivedMatrix(reshape(σ, :, 1), Union{Nothing, Matrix{Float64}}[x === nothing ? nothing : reshape(diag(x) ./ (2 .* σ), :, 1) for x in V.d])
end
# element by element
pruned_quotient(a::DerivedMatrix, b::DerivedMatrix) =
    DerivedMatrix(a.v ./ b.v, Union{Nothing, Matrix{Float64}}[add_terms(x === nothing ? nothing : x ./ b.v, y === nothing ? nothing : -(a.v .* y) ./ b.v .^ 2) for (x, y) in zip(a.d, b.d)])
# the matrices of the lags; the derivatives: y x y x lags x parameters
function pruned_stack(x::Vector{DerivedMatrix}, n::Int)
    isempty(x) && return (v = zeros(n, n, 0), d = zeros(n, n, 0, 0))
    return (v = cat((a.v for a in x)...; dims = 3), d = permutedims(cat((derivatives_array(a) for a in x)...; dims = 4), (1, 2, 4, 3)))
end

# E[kron(u, ..., u)] and its derivatives with respect to the parameters of the covariance matrix
no_moment(s::DerivedNumber) = s.v == 0 && s.d == 0
function gaussian_moments_kron(S::DerivedMatrix, k::Int)
    column(x) = reshape(x, :, 1)
    d = map(x -> x === nothing ? nothing : column((z -> z.d).(gaussian_moments_kron(DerivedNumber.(S.v, x), k))), S.d)
    return DerivedMatrix(column(gaussian_moments_kron(S.v, k)), Vector{Union{Nothing, Matrix{Float64}}}(d))
end

# X = A X A' + Q and dX = A dX A' + dA X A' + A X dA' + dQ
function derived_lyapunov(solve, A::DerivedMatrix, Q::DerivedMatrix)
    X = solve(Q.v)
    AX = A.v*X
    d = map(zip(A.d, Q.d)) do (a, q)
        a === nothing && q === nothing && return nothing
        a === nothing && return solve(q)
        x = a*AX'
        return solve(add_terms(x + x', q))
    end
    return DerivedMatrix(X, Vector{Union{Nothing, Matrix{Float64}}}(d))
end
pruned_first_order_variance(A::DerivedMatrix, Q::DerivedMatrix) = derived_lyapunov(q -> lyapunov_symmetric(A.v, q), A, Q)

"""
    DoublingPowers(A)

The matrices `A^(2^k)` of the doubling algorithm ([`disclyap_doubling`](@ref)), computed once for the several right-hand sides of the derivatives.
"""
struct DoublingPowers
    powers::Vector{Matrix{Float64}}
end
DoublingPowers(A::Matrix{Float64}) = DoublingPowers([A])
function disclyap_doubling(G::DoublingPowers, V::Matrix{Float64}; tol::Float64 = 1e-16, max_iter::Int = 2000)
    P0, P1, T = copy(V), similar(V), similar(V)
    for k in 1:max_iter-1
        k > length(G.powers) && push!(G.powers, G.powers[end]*G.powers[end])
        A = G.powers[k]
        mul!(T, A, P0)
        mul!(P1, T, transpose(A))
        P1 .+= P0
        change = maximum(((a, b),) -> abs(a - b), zip(P1, P0); init = 0.0)
        P0, P1 = P1, P0
        isfinite(change) || return nothing
        change > tol || return (P0 + transpose(P0))/2
    end
    return nothing
end
function pruned_lyapunov(A::DerivedMatrix, Om::DerivedMatrix, order::Int)
    G = DoublingPowers(A.v)
    return derived_lyapunov(A, Om) do q
        x = disclyap_doubling(G, q)
        x === nothing || return x
        println("PRUNED_STATE_SPACE_SYSTEM: error flag in disclyap_fast at order=$order, use lyapunov_symm")
        return lyapunov_symmetric(A.v, q)
    end
end

"""
    pruned_state_space_derivatives(dr, Sigma_e, D, indy, nlags; qz_criterium = 1 + 1e-6) -> NamedTuple

The pruned state space of the decision rule `dr` of order 2 or 3 ([`pruned_state_space_system`](@ref), with the same fields) and its derivatives with respect to the parameters, given those of
the decision rule `D` ([`HigherOrderParamsDerivs`](@ref)): `dA`, `dB`, `dC`, `dD`, `dVarinov`, `dVar_y`, `dCorr_y` (the last dimension: the parameters), `dVar_yi`, `dCorr_yi`
(`y x y x lags x parameters`), `dc`, `dd`, `dE_y` (`rows x parameters`). `spectral`: the matrices `A`, `C`, `Varinov` of the form with white-noise innovations ([`pruned_spectral_form`](@ref)) and their
derivatives. Ported from matlab/+pruned_SS/pruned_state_space_system.m with `compute_derivs = 1` (Dynare 7.2).

Differences from MATLAB, faults at order 3 (pydynare's DYNARE_BUGS.md, #879): the derivative of the fourth moments of the shocks with respect to the last standard error or correlation is left out of that of `E[xrd xf']`
(`jp2 <` for `<=`), and the derivative of the autocovariances takes the variance of the next lag. MATLAB's `dCorr_y` has the derivatives of the variances on its diagonal, here zero.
"""
function pruned_state_space_derivatives(dr::StochSimulDecisionRule, Sigma_e::AbstractMatrix{Float64}, D::HigherOrderParamsDerivs, indy::Vector{Int}, nlags::Int;
                                        qz_criterium::Float64 = 1 + 1e-6)
    s = derived_pruned_state_space(dr, Sigma_e, D, indy, nlags, qz_criterium)
    A, C, Varinov = pruned_spectral_form(length(s.indx), s.A, s.B, s.C, s.D, s.Varinov, s.E_inovzlag1, DerivedMatrix(Matrix{Float64}(Sigma_e), D.first.dSigma_e))
    spectral = (A = A.v, C = C.v, Varinov = Varinov.v, dA = derivatives_array(A), dC = derivatives_array(C), dVarinov = derivatives_array(Varinov))
    matrices = (:A, :B, :C, :D, :Varinov, :Var_y, :Corr_y)
    vectors = (:c, :d, :E_y)
    stacks = (:Var_yi, :Corr_yi)
    derivative(q) = q in matrices ? derivatives_array(s[q]) : q in vectors ? dropdims(derivatives_array(s[q]); dims = 2) : s[q].d
    value(q) = q in matrices ? s[q].v : q in vectors ? vec(s[q].v) : s[q].v
    all_fields = (matrices..., vectors..., stacks...)
    return merge((indx = s.indx, indy = s.indy, spectral = spectral), NamedTuple(q => value(q) for q in all_fields), NamedTuple(Symbol(:d, q) => derivative(q) for q in all_fields))
end

"""
    pruned_moments_derivatives(dr, Sigma_e, D, indy, nlags; qz_criterium = 1 + 1e-6) -> (E_y, dE_y, dVar_y, dVar_yi)

The means, and the derivatives of the means, the covariance matrix and the autocovariances alone, as in [`pruned_state_space_derivatives`](@ref) (`dVar_yi`: `y x y x lags x parameters`), without the arrays
of the derivatives of the state space: for the moments of GMM.
"""
function pruned_moments_derivatives(dr::StochSimulDecisionRule, Sigma_e::AbstractMatrix{Float64}, D::HigherOrderParamsDerivs, indy::Vector{Int}, nlags::Int;
                                    qz_criterium::Float64 = 1 + 1e-6)
    s = derived_pruned_state_space(dr, Sigma_e, D, indy, nlags, qz_criterium)
    return vec(s.E_y.v), dropdims(derivatives_array(s.E_y); dims = 2), derivatives_array(s.Var_y), s.Var_yi.d
end

# the pruned state space with matrices that carry their derivatives
function derived_pruned_state_space(dr::StochSimulDecisionRule, Sigma_e::AbstractMatrix{Float64}, D::HigherOrderParamsDerivs, indy::Vector{Int}, nlags::Int, qz_criterium::Float64)
    order = dr.order
    order == D.order || error("pruned_state_space_derivatives: a decision rule of order $order and derivatives of order $(D.order)")
    np = size(D.first.dghx, 3)
    n = length(dr.ys)
    fields = order == 2 ? RULE_ORDER2 : (RULE_ORDER2..., RULE_ORDER3...)
    derived(q) = q == :ghs2 ? DerivedMatrix(reshape(dr.ghs2, :, 1), reshape(D.dghs2, n, 1, np)) :
                 DerivedMatrix(getfield(dr, q), q in (:ghx, :ghu) ? getfield(D.first, Symbol(:d, q)) : getfield(D, Symbol(:d, q)))
    rule = merge((order = order, nstatic = dr.nstatic, nspred = dr.nspred), NamedTuple(q => derived(q) for q in (:ghx, :ghu, fields...)))
    dYss = cat(zeros(n, 1, np - size(D.first.dYss, 2)), reshape(D.first.dYss, n, 1, :); dims = 3)
    return pruned_state_space_equations(rule, DerivedMatrix(Matrix{Float64}(Sigma_e), D.first.dSigma_e), DerivedMatrix(reshape(dr.ys[dr.order_var], :, 1), dYss), indy, nlags, qz_criterium)
end
