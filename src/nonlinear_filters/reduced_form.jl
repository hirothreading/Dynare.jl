# The decision rules of the nonlinear filters: the state and observed variables of the next period as polynomials in the states and the shocks.

"""
    PolynomialRule(C, n, order)

`y = C*m(z)` with `m(z)` the monomials of degree 0 to `order` (2 or 3) of the `n` variables `z`, each once: `1`, `z[i]`, then for each `i` `z[i]*z[j]`
(`j >= i`), then for each `i <= j` `z[i]*z[j]*z[k]` (`k >= j`). [`evaluate!`](@ref) computes it for many columns `z` at a time with one matrix
product.
"""
struct PolynomialRule
    C::Matrix{Float64}
    n::Int
    order::Int
end

monomial_count(n::Integer, order::Integer) = 1 + n + n*(n + 1) ÷ 2 + (order == 3 ? n*(n + 1)*(n + 2) ÷ 6 : 0)

"The columns evaluated in one matrix product by [`evaluate!`](@ref)."
const POLYNOMIAL_BLOCK = 64

# the monomials of z1 (degree 1) and z2 (degrees 2 and 3) in m; z2 is z1 but with pruning
@inline function monomials!(m, z1, z2, n::Int, order::Int)
    @inbounds begin
        m[1] = 1.0
        for i in 1:n
            m[1+i] = z1[i]
        end
        p = n + 1
        for i in 1:n
            a = z2[i]
            @simd for j in i:n
                m[p+j-i+1] = a*z2[j]
            end
            p += n - i + 1
        end
        if order == 3
            for i in 1:n, j in i:n
                a = z2[i]*z2[j]
                @simd for k in j:n
                    m[p+k-j+1] = a*z2[k]
                end
                p += n - j + 1
            end
        end
    end
    return m
end

"""
    ReducedForm

The approximated model at the current parameters, as the filters use it (MATLAB's `ReducedForm` of non_linear_dsge_likelihood.m, Dynare 7.2). The rows
are the state and observed variables (`restrict_var_list`, in the order of the decision rules).

- `transition`: the variables of the next period as polynomials in the states (deviations from the steady state) and the shocks; `measurement`: the observed
  ones without shocks;
- `mf0`, `mf1`: the rows of the states and of the observed variables; `steady_state` of the rows, `state_steady_state` of the states;
- `Q`, `H`: the covariance matrices of the shocks and of the measurement errors;
- `initial_mean`, `initial_variance`: the distribution of the states before the first period;
- for pruning: `ghx`, `ghu`; at order 3, `second`, `third` (polynomials in the first-order states and the shocks), `ghxx` and `ghxu`.
"""
Base.@kwdef struct ReducedForm
    order::Int
    transition::PolynomialRule
    measurement::PolynomialRule
    mf0::Vector{Int}
    mf1::Vector{Int}
    steady_state::Vector{Float64}
    state_steady_state::Vector{Float64}
    Q::Matrix{Float64}
    H::Matrix{Float64}
    initial_mean::Vector{Float64}
    initial_variance::Matrix{Float64}
    ghx::Matrix{Float64}
    ghu::Matrix{Float64}
    second::PolynomialRule = PolynomialRule(zeros(0, 0), 0, 2)
    third::PolynomialRule = PolynomialRule(zeros(0, 0), 0, 3)
    ghxx::Matrix{Float64} = zeros(0, 0)
    ghxu::Matrix{Float64} = zeros(0, 0)
end

state_nbr(rf::ReducedForm) = length(rf.mf0)
observed_nbr(rf::ReducedForm) = length(rf.mf1)
shock_nbr(rf::ReducedForm) = size(rf.Q, 1)

"""
    reduced_form_rules(G, rows, states, order, ys; pruning = false)

The rules of a [`ReducedForm`](@ref) from the derivatives `G` of the solution ([`korder_solution`](@ref): columns the Kronecker powers of `[states;
shocks; σ]`): `rows` are the variables (declaration order), `states` the positions of the states in `G`, in the order of the filters. The polynomial without pruning is

    y = ys + ghs2/2 + (ghx + ghxss/2) x + (ghu + ghuss/2) u + 1/2 ghxx (x⊗x) + ghxu (x⊗u) + 1/2 ghuu (u⊗u)
        + 1/6 ghxxx (x⊗x⊗x) + 1/2 ghxxu (x⊗x⊗u) + 1/2 ghxuu (x⊗u⊗u) + 1/6 ghuuu (u⊗u⊗u)

(the terms of the MEX files local_state_space_iteration_2 and local_state_space_iteration_3).
"""
function reduced_form_rules(G::Vector{Matrix{Float64}}, rows::Vector{Int}, states::Vector{Int}, order::Int, ys::Vector{Float64}, nx::Int;
                            pruning::Bool = false)
    ns = length(states)
    N = ns + nx + 1
    n = ns + nx
    pz = vcat(states, ns .+ (1:nx))
    m = length(rows)
    G1, G2 = G[1], G[2]
    c2(a, b) = (a - 1)*N + b
    c3(a, b, c) = ((a - 1)*N + b - 1)*N + c
    function polynomial(degrees)
        C = zeros(m, monomial_count(n, order == 3 && 3 in degrees ? 3 : 2))
        if 0 in degrees
            C[:, 1] .= G2[rows, c2(N, N)] ./ 2
        end
        if 1 in degrees
            C[:, 2:n+1] .= G1[rows, pz]
        end
        if order == 3 && :sigma in degrees
            for i in 1:n
                C[:, 1+i] .+= view(G[3], rows, c3(pz[i], N, N)) ./ 2
            end
        end
        p = n + 1
        for i in 1:n, j in i:n
            p += 1
            2 in degrees && (C[:, p] .= (i == j ? 0.5 : 1.0) .* view(G2, rows, c2(pz[i], pz[j])))
        end
        if order == 3 && 3 in degrees
            for i in 1:n, j in i:n, k in j:n
                p += 1
                permutations = i == j == k ? 1 : i == j || j == k ? 3 : 6
                C[:, p] .= (permutations/6) .* view(G[3], rows, c3(pz[i], pz[j], pz[k]))
            end
        end
        return C
    end
    full = polynomial(order == 3 ? (0, 1, 2, 3, :sigma) : (0, 1, 2))
    full[:, 1] .+= ys[rows]
    rules = (transition = PolynomialRule(full, n, order), ghx = G1[rows, states], ghu = G1[rows, ns .+ (1:nx)])
    pruning && order == 3 || return rules
    return merge(rules, (second = PolynomialRule(polynomial((0, 2)), n, 2), third = PolynomialRule(polynomial((3, :sigma)), n, 3),
                         ghxx = G2[rows, [c2(a, b) for a in states for b in states]],
                         ghxu = G2[rows, [c2(a, ns + j) for a in states for j in 1:nx]]))
end

# the rows `rows` of a rule at zero shocks (the last nx variables)
function without_shocks(rule::PolynomialRule, rows::Vector{Int}, nx::Int)
    n, order = rule.n, rule.order
    ns = n - nx
    keep = [1; 1 .+ (1:ns)]
    p = n + 1
    for i in 1:n, j in i:n
        p += 1
        j <= ns && push!(keep, p)
    end
    if order == 3
        for i in 1:n, j in i:n, k in j:n
            p += 1
            k <= ns && push!(keep, p)
        end
    end
    return PolynomialRule(rule.C[rows, keep], ns, order)
end

"The buffers of [`evaluate!`](@ref)."
struct PolynomialBuffer
    M::Matrix{Float64}
    z1::Vector{Float64}
    z2::Vector{Float64}
end
PolynomialBuffer(n::Integer, order::Integer) =
    PolynomialBuffer(zeros(monomial_count(n, order), POLYNOMIAL_BLOCK), zeros(n), zeros(n))

"""
    evaluate!(Y, rule, buffer, S, s0, E; S2 = S, add = false)

`Y[:, i]` = the polynomial `rule` at `[S[:, i] - s0; E[:, i]]`, for every column (matlab/nonlinear-filters/iterate_law_of_motion.m, Dynare 7.2). `E = nothing`: a
rule without shocks. `S` with one column: the same states for every column of `E`. `S2`: the states of the terms of degree 2 (order 2 with
pruning). `add`: adds to `Y`.
"""
function evaluate!(Y::AbstractMatrix{Float64}, rule::PolynomialRule, buffer::PolynomialBuffer, S::AbstractMatrix{Float64}, s0::AbstractVector{Float64},
                   E::Union{Nothing, AbstractMatrix{Float64}}; S2::AbstractMatrix{Float64} = S, add::Bool = false)
    n, order = rule.n, rule.order
    ns = length(s0)
    N = size(Y, 2)
    K = size(rule.C, 2)
    single = size(S, 2) == 1
    pruned = S2 !== S
    M, z1 = buffer.M, buffer.z1
    z2 = pruned ? buffer.z2 : z1
    first = 1
    while first <= N
        b = min(POLYNOMIAL_BLOCK, N - first + 1)
        for c in 1:b
            i = first + c - 1
            is = single ? 1 : i
            @inbounds for k in 1:ns
                z1[k] = S[k, is] - s0[k]
            end
            if E !== nothing
                @inbounds for k in ns+1:n
                    z1[k] = E[k-ns, i]
                end
            end
            if pruned
                @inbounds for k in 1:ns
                    z2[k] = S2[k, is] - s0[k]
                end
                @inbounds for k in ns+1:n
                    z2[k] = z1[k]
                end
            end
            monomials!(view(M, :, c), z1, z2, n, order)
        end
        mul!(view(Y, :, first:first+b-1), rule.C, view(M, 1:K, 1:b), 1.0, add ? 1.0 : 0.0)
        first += b
    end
    return Y
end

"""
    PrunedBuffer(rf)

The buffers of [`evaluate_pruned!`](@ref) for `N` particles.
"""
struct PrunedBuffer
    x::Matrix{Float64}
    cross::Matrix{Float64}
end
PrunedBuffer(rf::ReducedForm) = PrunedBuffer(zeros(state_nbr(rf), POLYNOMIAL_BLOCK),
                                             zeros(state_nbr(rf)*(state_nbr(rf) + shock_nbr(rf)), rf.order == 3 ? POLYNOMIAL_BLOCK : 0))

"""
    evaluate_pruned!(Y, Y_, rf, buffer, pruned, S, S_, E)

The next period with pruning: `Y`, the variables, and `Y_`, the components of the pruned state space, in levels, at the shocks `E`. At order 2 `S_` are the
first-order states: the linear terms are those of the states `S`, the terms of degree 2 those of `S_`, and `Y_ = ys + ghx x_ + ghu u`. At
order 3 `S_` stacks the components of order 1, 2 and 3 of the states, each plus the steady state (Andreasen, Fernández-Villaverde and Rubio-Ramírez), and so does
`Y_`; `S` is not used. (The MEX files local_state_space_iteration_2 and local_state_space_iteration_3 of Dynare 7.2.)
"""
function evaluate_pruned!(Y::Matrix{Float64}, Y_::Matrix{Float64}, rf::ReducedForm, buffer::PolynomialBuffer, pruned::PrunedBuffer, S::Matrix{Float64},
                          S_::Matrix{Float64}, E::Matrix{Float64})
    ns, m, N = state_nbr(rf), size(Y, 1), size(Y, 2)
    s0, ys = rf.state_steady_state, rf.steady_state
    x, cross = pruned.x, pruned.cross
    if rf.order == 2
        evaluate!(Y, rf.transition, buffer, S, s0, E; S2 = S_)
        first = 1
        while first <= N
            r = first:min(first + POLYNOMIAL_BLOCK - 1, N)
            vx = view(x, :, 1:length(r))
            vx .= view(S_, :, r) .- s0
            y = view(Y_, :, r)
            mul!(y, rf.ghx, vx)
            mul!(y, rf.ghu, view(E, :, r), 1.0, 1.0)
            y .+= ys
            first = last(r) + 1
        end
        return Y
    end
    nx = shock_nbr(rf)
    s1, s2, s3 = view(S_, 1:ns, :), view(S_, ns+1:2ns, :), view(S_, 2ns+1:3ns, :)
    y1, y2, y3 = view(Y_, 1:m, :), view(Y_, m+1:2m, :), view(Y_, 2m+1:3m, :)
    evaluate!(y2, rf.second, buffer, s1, s0, E)
    evaluate!(y3, rf.third, buffer, s1, s0, E)
    first = 1
    while first <= N
        r = first:min(first + POLYNOMIAL_BLOCK - 1, N)
        b = length(r)
        vx = view(x, :, 1:b)
        vx .= view(s1, :, r) .- s0
        mul!(view(y1, :, r), rf.ghx, vx)
        mul!(view(y1, :, r), rf.ghu, view(E, :, r), 1.0, 1.0)
        # x1⊗x2 and x2⊗u
        @inbounds for (c, i) in enumerate(r)
            q = 0
            for a in 1:ns
                x1 = s1[a, i] - s0[a]
                for k in 1:ns
                    q += 1
                    cross[q, c] = x1*(s2[k, i] - s0[k])
                end
            end
            for a in 1:ns
                x2 = s2[a, i] - s0[a]
                for k in 1:nx
                    q += 1
                    cross[q, c] = x2*E[k, i]
                end
            end
        end
        vx .= view(s2, :, r) .- s0
        mul!(view(y2, :, r), rf.ghx, vx, 1.0, 1.0)
        vx .= view(s3, :, r) .- s0
        mul!(view(y3, :, r), rf.ghx, vx, 1.0, 1.0)
        mul!(view(y3, :, r), rf.ghxx, view(cross, 1:ns*ns, 1:b), 1.0, 1.0)
        mul!(view(y3, :, r), rf.ghxu, view(cross, ns*ns+1:ns*(ns+nx), 1:b), 1.0, 1.0)
        @inbounds for i in r, k in 1:m
            Y[k, i] = ys[k] + y1[k, i] + y2[k, i] + y3[k, i]
            y1[k, i] += ys[k]
            y2[k, i] += ys[k]
            y3[k, i] += ys[k]
        end
        first = last(r) + 1
    end
    return Y
end
