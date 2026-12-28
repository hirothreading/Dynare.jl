# The `extended_path` command (deterministic and stochastic extended path). Ported from
# matlab/ep/extended_path.m, extended_path_core.m, extended_path_initialization.m,
# extended_path_shocks.m, extended_path_homotopy.m, setup_stochastic_perfect_foresight_model_solver.m,
# setup_integration_nodes.m, gauss_hermite_weights_and_nodes.m, cartesian_product_of_sets.m,
# cubature_with_gaussian_weight.m, get_block_world_nbr.m, solve_stochastic_perfect_foresight_model_0.m,
# solve_stochastic_perfect_foresight_model_1.m, ep_problem_0.m, ep_problem_1.m and
# matlab/optimization/trust_region.m (Dynare 7.2), Copyright (C) Dynare Team, GPL-3.

"""
    ExtendedPathResults

Results of `extended_path`: `status` (MATLAB's `oo_.extended_path.status`), `endo_simul`
(`endogenous_nbr × (periods + 1)`, the first column the initial condition; columns after a
failure are NaN), `exo_simul` (`(periods + 1) × exogenous_nbr`: the steady state, then the shocks).
"""
struct ExtendedPathResults
    status::Bool
    endo_simul::Matrix{Float64}
    exo_simul::Matrix{Float64}
end

"""
    ExtendedPathOptions

Options of `extended_path` (MATLAB's `options_.ep`, defaults of `default_option_values.m`):
`periods` (the simulation length), `solver_periods` (`ep.periods`, 200), `order`
(`ep.stochastic.order`, 0), `algo` (`ep.stochastic.algo`: 0 the full tree of future paths
(`tree=perfect`), 1 the sparse tree (`tree=sparse`)), `integration`
(`ep.stochastic.IntegrationAlgorithm`: `"Tensor-Gaussian-Quadrature"`, `"Stroud-Cubature-5"`,
`"Unscented"`), `nodes` (`ep.stochastic.quadrature.nodes`, 5), `hybrid_order`
(`ep.stochastic.hybrid_order`, 0), `lmmcp` (`lmmcp.status`), `use_first_order_solution`
(`ep.use_first_order_solution_as_initial_guess`), `maxit` (`ep.maxit`, 500), `tolf` and `tolx`
(`dynatol.f`, `dynatol.x`: 1e-5), `solve_algo` (`ep.solve_algo`, 9) and `stack_solve_algo`
(`ep.stack_solve_algo`, 7).
"""
Base.@kwdef mutable struct ExtendedPathOptions
    periods::Int = 0
    solver_periods::Int = 200
    order::Int = 0
    algo::Int = 0
    integration::String = "Tensor-Gaussian-Quadrature"
    nodes::Int = 5
    hybrid_order::Int = 0
    lmmcp::Bool = false
    use_first_order_solution::Bool = false
    maxit::Int = 500
    tolf::Float64 = 1e-5
    tolx::Float64 = 1e-5
    solve_algo::Int = 9
    stack_solve_algo::Int = 7
end

const EP_INTEGRATION_ALGORITHMS = ("Tensor-Gaussian-Quadrature", "Stroud-Cubature-5", "Unscented")

"""
    extended_path_options(options::Dict) -> ExtendedPathOptions

The options of the `extended_path` command as the preprocessor writes them in the JSON file
(`periods`, `ep.periods` for `solver_periods`, `ep.stochastic.order`, `ep.stochastic.algo` for
`tree`, `ep.stochastic.IntegrationAlgorithm` for `integration`, `ep.stochastic.quadrature.nodes`
for `number_of_quadrature_nodes`, `ep.stochastic.hybrid_order` for `hybrid`, `lmmcp.status` for
`lmmcp`, `ep.use_first_order_solution_as_initial_guess` for `use_first_order_solution`). Any
other key raises an error.
"""
function extended_path_options(options::AbstractDict)
    o = ExtendedPathOptions()
    for (k, v) in pairs(options)
        if k == "periods"
            o.periods = Int(v)
        elseif k == "ep.periods"
            o.solver_periods = Int(v)
        elseif k == "ep.stochastic.order"
            o.order = Int(v)
        elseif k == "ep.stochastic.algo"
            o.algo = Int(v)
        elseif k == "ep.stochastic.IntegrationAlgorithm"
            o.integration = String(v)
        elseif k == "ep.stochastic.quadrature.nodes"
            o.nodes = Int(v)
        elseif k == "ep.stochastic.hybrid_order"
            o.hybrid_order = Int(v)
        elseif k == "lmmcp.status"
            o.lmmcp = v == true
        elseif k == "ep.use_first_order_solution_as_initial_guess"
            o.use_first_order_solution = v == true
        else
            error("extended_path: option $k is not supported by Dynare.jl")
        end
    end
    return o
end

function extended_path!(context::Context, field::Dict{String,Any})
    o = extended_path_options(get(field, "options", Dict{String,Any}()))
    o.periods > 0 || error("extended_path: the periods option must be set")
    return extended_path_simulation!(context, o)
end

#
# Integration nodes (setup_integration_nodes.m and the routines it calls)
#

"""
    gauss_hermite_weights_and_nodes(n) -> (nodes, weights)

Gauss-Hermite nodes and weights for the standard normal distribution (the weights sum to 1),
from the eigenvalues of the Jacobi matrix (Golub-Welsch). Ported from
matlab/ep/gauss_hermite_weights_and_nodes.m (Dynare 7.2).
"""
function gauss_hermite_weights_and_nodes(n::Int)
    b = sqrt.((1:n-1) ./ 2)
    F = eigen(SymTridiagonal(zeros(n), collect(Float64, b)))
    idx = sortperm(F.values)
    nodes = sqrt(2) .* F.values[idx]
    weights = F.vectors[1, idx] .^ 2
    return nodes, weights
end

"""
    cartesian_product_of_sets(sets...) -> Matrix

Rows of all the combinations of the elements of the vectors `sets`, the first set varying
fastest (MATLAB's `ndgrid`). Ported from matlab/ep/cartesian_product_of_sets.m (Dynare 7.2).
"""
function cartesian_product_of_sets(sets::AbstractVector{Float64}...)
    dims = Tuple(length(s) for s in sets)
    C = CartesianIndices(dims)
    out = zeros(length(C), length(sets))
    for (r, I) in enumerate(C)
        for i in eachindex(sets)
            out[r, i] = sets[i][I[i]]
        end
    end
    return out
end

"""
    cubature_with_gaussian_weight(d, n) -> (nodes, weights)

Stroud's monomial rules of degree `n` = 3 or 5 for a `d`-dimensional standard normal
(`nodes` is `d × number of nodes`). Ported from matlab/ep/cubature_with_gaussian_weight.m
(Dynare 7.2), including its weights of the degree-5 rule, `A = 2/(n+2)`, `B = (4-d)/(2(n+2)^2)`,
`C = 1/(n+2)^2`, with `n` the degree (Stroud's formula has the dimension `d` there); MATLAB
normalizes them to sum to 1 afterwards.
"""
function cubature_with_gaussian_weight(d::Int, n::Int)
    if n == 3
        r = sqrt(d)
        nodes = r .* hcat(Matrix{Float64}(I, d, d), -Matrix{Float64}(I, d, d))
        weights = fill(1 / (2d), 2d)
        return nodes, weights
    elseif n == 5
        r = sqrt(d + 2)
        s = sqrt((d + 2) / 2)
        m = 2 * d^2 + 1
        A = 2 / (n + 2)
        B = (4 - d) / (2 * (n + 2)^2)
        C = 1 / (n + 2)^2
        nodes = zeros(d, m)
        weights = zeros(m)
        weights[1] = A
        skip = 1
        for i in 1:d
            nodes[i, skip+i] = r
            weights[skip+i] = B
        end
        skip += d
        for i in 1:d
            nodes[i, skip+i] = -r
            weights[skip+i] = B
        end
        skip += d
        for i in 1:d-1, j in i+1:d
            e1 = zeros(d)
            e1[i] = 1
            e2 = zeros(d)
            e2[j] = 1
            nodes[:, skip+1] .= s .* (e1 .+ e2)
            nodes[:, skip+2] .= s .* (e1 .- e2)
            nodes[:, skip+3] .= -s .* (e1 .- e2)
            nodes[:, skip+4] .= -s .* (e1 .+ e2)
            weights[skip+1:skip+4] .= C
            skip += 4
        end
        return nodes, weights
    end
    error("cubature_with_gaussian_weight:: Cubature (Stroud tables) is not yet implemented with n = $n!")
end

"""
    setup_integration_nodes(o, Omega) -> (nodes, weights)

Integration nodes (one row per node, one column per shock with a positive variance) and weights
of the stochastic extended path; `Omega` is the upper Cholesky factor of the covariance matrix of
these shocks. Ported from matlab/ep/setup_integration_nodes.m (Dynare 7.2): with
`Tensor-Gaussian-Quadrature`, the one-dimensional nodes of shock `i` are the Gauss-Hermite
nodes times the sum of column `i` of `Omega` (MATLAB's `repmat(nodes0, 1, n)*Omega`).
"""
function setup_integration_nodes(o::ExtendedPathOptions, Omega::AbstractMatrix{Float64})
    n = size(Omega, 1)
    if o.integration == "Tensor-Gaussian-Quadrature"
        nodes0, weights0 = gauss_hermite_weights_and_nodes(o.nodes)
        nodes0 = repeat(nodes0, 1, n) * Omega
        nodes = cartesian_product_of_sets((nodes0[:, i] for i in 1:n)...)
        weights = vec(prod(cartesian_product_of_sets((weights0 for _ in 1:n)...), dims = 2))
    elseif o.integration == "Stroud-Cubature-5"
        if n == 1
            @warn "Stroud-Cubature-5 is not defined for a single shock, falling back to Gaussian quadrature with 3 nodes."
            nodes, weights = gauss_hermite_weights_and_nodes(3)
            nodes = reshape(nodes, :, 1) * Omega
        else
            nodes, weights = cubature_with_gaussian_weight(n, 5)
            nodes = Matrix(transpose(transpose(Omega) * nodes))
            weights = weights ./ sum(weights)
        end
    elseif o.integration == "Unscented"
        k = 3
        C = sqrt(n + k) .* transpose(Omega)
        nodes = vcat(zeros(1, n), -C, C)
        weights = vcat(k / (n + k), fill(1 / (2 * (n + k)), 2n))
    else
        error("Stochastic extended path:: Unknown integration algorithm $(o.integration)!")
    end
    return nodes, weights
end

#
# The stochastic perfect foresight problem (solve_stochastic_perfect_foresight_model_0.m and _1.m,
# ep_problem_0.m and ep_problem_1.m)
#

# one equation block of the stacked problem: the model's equations in one period of one future
# path, averaged over its terms (one term per node of the next period inside the tree, one term
# otherwise). References to the variables are block numbers (positions in the unknown vector),
# EP_INITIAL (the initial condition) or EP_TERMINAL (the terminal condition).
const EP_INITIAL = 0
const EP_TERMINAL = -1

struct EPBlock
    lag::Int
    cur::Int
    lead::Vector{Int}
    weight::Vector{Float64}
    exo::Vector{Int}          # row of EPProblem.exo: 1 the shock of period 1, 2 the steady state, 2 + k node k
    hybrid::Vector{Bool}      # add the hybrid correction to the lead
end

mutable struct EPProblem
    sm::StackedModel
    blocks::Vector{EPBlock}
    exo::Matrix{Float64}      # rows: exogenous vectors used by the blocks
    y0::Vector{Float64}       # initial condition
    yT::Vector{Float64}       # terminal condition
    steadystate::Vector{Float64}
    h_correction::Vector{Float64}
    y3::Vector{Float64}
end

ep_value(p::EPProblem, y::AbstractVector{Float64}, ref::Int, n::Int) =
    ref == EP_INITIAL ? p.y0 : ref == EP_TERMINAL ? p.yT : view(y, (ref-1)*n+1:ref*n)

function ep_fill_y3!(p::EPProblem, y::AbstractVector{Float64}, b::EPBlock, k::Int)
    n = p.sm.n
    y3 = p.y3
    @views y3[1:n] .= ep_value(p, y, b.lag, n)
    @views y3[n+1:2n] .= ep_value(p, y, b.cur, n)
    @views y3[2n+1:3n] .= ep_value(p, y, b.lead[k], n)
    b.hybrid[k] && (@views y3[2n+1:3n] .+= p.h_correction)
    return y3
end

# the residuals of one term; with `fallback`, a term whose real evaluation raises a DomainError is
# evaluated in MATLAB's complex arithmetic, a complex value becoming NaN (see ep_safe_residuals!)
function ep_term_residuals!(sm, y3, x, steadystate, fallback::Bool)
    if fallback
        try
            DFunctions.dynamic!(sm.T, sm.r, y3, x, sm.params, steadystate)
        catch e
            e isa DomainError || rethrow()
            DFunctions.dynamic_resid_real_or_nan!(sm.T, sm.r, y3, x, sm.params, steadystate)
        end
    else
        DFunctions.dynamic!(sm.T, sm.r, y3, x, sm.params, steadystate)
    end
    return sm.r
end

function ep_term_derivatives!(sm, y3, x, steadystate, fallback::Bool)
    if fallback
        try
            DFunctions.dynamic_derivatives!(sm.T, sm.nzval, y3, x, sm.params, steadystate)
        catch e
            e isa DomainError || rethrow()
            DFunctions.dynamic_derivatives_real_or_nan!(sm.T, sm.nzval, y3, x, sm.params, steadystate)
        end
    else
        DFunctions.dynamic_derivatives!(sm.T, sm.nzval, y3, x, sm.params, steadystate)
    end
    return sm.nzval
end

function ep_residuals!(r::AbstractVector{Float64}, p::EPProblem, y::AbstractVector{Float64}; fallback::Bool = false)
    sm = p.sm
    n = sm.n
    fill!(r, 0.0)
    for (ib, b) in enumerate(p.blocks)
        rows = (ib-1)*n+1:ib*n
        for k in eachindex(b.lead)
            ep_fill_y3!(p, y, b, k)
            ep_term_residuals!(sm, p.y3, view(p.exo, b.exo[k], :), p.steadystate, fallback)
            @views r[rows] .+= b.weight[k] .* sm.r
        end
    end
    return r
end

function ep_jacobian(p::EPProblem, y::AbstractVector{Float64}; fallback::Bool = false)
    sm = p.sm
    n = sm.n
    colptr = sm.colptr
    rowval = sm.rowval
    nnz1 = colptr[3n+1] - 1
    nterms = sum(length(b.lead) for b in p.blocks)
    I = Vector{Int}(undef, 0)
    J = Vector{Int}(undef, 0)
    V = Vector{Float64}(undef, 0)
    sizehint!(I, nnz1 * nterms)
    sizehint!(J, nnz1 * nterms)
    sizehint!(V, nnz1 * nterms)
    for (ib, b) in enumerate(p.blocks)
        for k in eachindex(b.lead)
            ep_fill_y3!(p, y, b, k)
            ep_term_derivatives!(sm, p.y3, view(p.exo, b.exo[k], :), p.steadystate, fallback)
            w = b.weight[k]
            for c in 1:3n
                ref = c <= n ? b.lag : c <= 2n ? b.cur : b.lead[k]
                ref > 0 || continue
                v = (c - 1) % n + 1
                for q in colptr[c]:colptr[c+1]-1
                    push!(I, (ib - 1) * n + rowval[q])
                    push!(J, (ref - 1) * n + v)
                    push!(V, w * sm.nzval[q])
                end
            end
        end
    end
    N = n * length(p.blocks)
    return sparse(I, J, V, N, N)
end

"""
    ep_tree(order, algo, nnodes, periods, weights, hybrid) -> (blocks, block_nbr, world_nbr)

The equation blocks of the stochastic perfect foresight problem, in MATLAB's order of the
unknowns (period by period, then by node or path). `algo = 0` (`tree=perfect`,
`ep_problem_0.m`): the full tree, `nnodes^order` paths; in a period `i <= order` the equations of
node `j` average over its `nnodes` children `(j-1)*nnodes + k` of period `i+1`, its parent is node
`ceil(j/nnodes)` of period `i-1`, and its shock is node `mod(j-1, nnodes)+1` (period 1: the
current shock). `algo = 1` (`tree=sparse`, `ep_problem_1.m`): `1 + (nnodes-1)*order` paths; the
trunk (path 1) branches in every period `i <= order` into `nnodes-1` new deterministic paths
born in period `i+1`; the trunk's equations of period `i` average over the children `k`, each
term with node `k` as the shock of period `i` (period 1: the current shock), as MATLAB does.
After period `order+1` every path is deterministic.
"""
function ep_tree(order::Int, algo::Int, nnodes::Int, periods::Int, weights::Vector{Float64},
                 hybrid::Bool)
    nn = nnodes
    S = order
    if algo == 0
        W = nn^S
        nb = [nn^min(i - 1, S) for i in 1:periods]
    elseif algo == 1
        W = 1 + (nn - 1) * S
        nb = [1 + (nn - 1) * min(i - 1, S) for i in 1:periods]
    else
        error("extended_path: ep.stochastic.algo = $algo is not supported (0: tree=perfect, 1: tree=sparse)")
    end
    offset = cumsum(vcat(0, nb[1:end-1]))
    bid(i, j) = i > periods ? EP_TERMINAL : offset[i] + j
    nodeexo(k) = 2 + k
    blocks = EPBlock[]
    for i in 1:periods, j in 1:nb[i]
        if algo == 0
            parent = cld(j, nn)
            lag = i == 1 ? EP_INITIAL : bid(i - 1, i <= S + 1 ? parent : j)
            shock = i == 1 ? 1 : (i <= S + 1 ? nodeexo(mod(j - 1, nn) + 1) : 2)
            if i <= S
                leads = [bid(i + 1, (j - 1) * nn + k) for k in 1:nn]
                push!(blocks, EPBlock(lag, bid(i, j), leads, copy(weights), fill(shock, nn),
                                      fill(hybrid && i == S, nn)))
            else
                push!(blocks, EPBlock(lag, bid(i, j), [bid(i + 1, j)], [1.0], [shock], [false]))
            end
        else
            if i <= S && j == 1
                lag = i == 1 ? EP_INITIAL : bid(i - 1, 1)
                leads = [bid(i + 1, k == 1 ? 1 : (nn - 1) * (i - 1) + k) for k in 1:nn]
                exos = [i == 1 ? 1 : nodeexo(k) for k in 1:nn]
                push!(blocks, EPBlock(lag, bid(i, 1), leads, copy(weights), exos,
                                      [hybrid && (k > 1 || i == S) for k in 1:nn]))
            elseif i >= 2 && i <= S + 1 && j > 1 + (nn - 1) * (i - 2)
                k = j - (nn - 1) * (i - 2)
                push!(blocks, EPBlock(bid(i - 1, 1), bid(i, j), [bid(i + 1, j)], [1.0], [nodeexo(k)], [false]))
            else
                push!(blocks, EPBlock(bid(i - 1, j), bid(i, j), [bid(i + 1, j)], [1.0], [i == 1 ? 1 : 2], [false]))
            end
        end
    end
    return blocks, sum(nb), W
end

#
# trust_region.m with a sparse Jacobian (dynare_solve.m, solve_algo = 9)
#

function ep_dogleg(r::SparseMatrixCSC{Float64,Int}, b::Vector{Float64}, d::Vector{Float64}, delta::Float64)
    F = lu(r; check = false)
    x = issuccess(F) ? F \ b : fill(NaN, length(b))
    qnorm = norm(d .* x)
    qnorm <= delta && return x
    s = (transpose(r) * b) ./ d
    gnorm = norm(s)
    if gnorm > 0
        s = (s ./ gnorm) ./ d
        temp0 = norm(r * s)
        sgnorm = gnorm / (temp0 * temp0)
        if sgnorm < delta
            bnorm = norm(b)
            temp1 = delta / qnorm
            temp2 = sgnorm / delta
            temp0 = bnorm * bnorm * temp2 / (gnorm * qnorm)
            temp0 = temp0 - temp1 * temp2 * temp2 + sqrt((temp0 - temp1)^2 + (1.0 - temp1 * temp1) * (1.0 - temp2 * temp2))
            alpha = temp1 * (1.0 - temp2 * temp2) / temp0
        else
            alpha = 0.0
        end
    else
        alpha = delta / qnorm
        sgnorm = 0.0
    end
    if alpha > 0
        return alpha .* x .+ (1.0 - alpha) * min(sgnorm, delta) .* s
    else
        return min(sgnorm, delta) .* s
    end
end

# MATLAB's ep_problem_0.m/ep_problem_1.m evaluate the model functions in MATLAB's arithmetic, where
# the log or a non-integer power of a negative number is complex; trust_region.m then treats a
# complex residual or Jacobian as it treats NaN (lines 113, 167, 277), and a value whose imaginary
# part is zero (`0*h^(1-alpha)`) as real. When a real evaluation raises a DomainError, the system
# is evaluated again term by term with that fallback (a complex value becomes NaN).
function ep_safe_residuals!(r, p::EPProblem, x)
    try
        ep_residuals!(r, p, x)
    catch e
        e isa InterruptException && rethrow()
        if e isa DomainError
            try
                ep_residuals!(r, p, x; fallback = true)
                return all(isfinite, r)
            catch e2
                e2 isa InterruptException && rethrow()
            end
        end
        fill!(r, NaN)
        return false
    end
    return all(isfinite, r)
end

function ep_safe_jacobian(p::EPProblem, x)
    try
        return ep_jacobian(p, x)
    catch e
        e isa InterruptException && rethrow()
        if e isa DomainError
            try
                return ep_jacobian(p, x; fallback = true)
            catch e2
                e2 isa InterruptException && rethrow()
            end
        end
        return nothing
    end
end

ep_finite(J) = J !== nothing && all(isfinite, nonzeros(J))

"""
    ep_trust_region!(p, x; tolf, tolx, maxit, factor = 1.0) -> (x, errorflag, info)

Port of matlab/optimization/trust_region.m (Dynare 7.2) on the whole system, with the sparse
Jacobian of the stochastic perfect foresight problem (MATLAB's `ep_problem_*` return a sparse
matrix, and `dogleg` solves with a sparse LU).
"""
function ep_trust_region!(p::EPProblem, x::Vector{Float64}; tolf, tolx, maxit, factor = 1.0)
    radiusfactor = 0.5
    actualreductionthreshold = 0.001
    relativereductionthreshold = 0.1
    n = length(x)
    errorflag = true
    iter = 1
    info = 0
    delta = 0.0
    ncsucc = 0
    ncslow = 0
    xinit = copy(x)
    fval = zeros(n)
    fval1 = zeros(n)
    ep_safe_residuals!(fval, p, x) || return (x, errorflag, info)
    fjac = ep_safe_jacobian(p, x)
    ep_finite(fjac) || return (x, errorflag, info)
    fnorm = norm(fval)
    fnorm < tolf && return (x, false, -1)
    fjacnorm__ = ones(n)
    xnorm = 0.0
    while iter <= maxit && info == 0
        fjacnorm = [norm(view(nonzeros(fjac), nzrange(fjac, j))) for j in 1:n]
        if iter == 1
            fjacnorm__ = copy(fjacnorm)
            fjacnorm__[fjacnorm .< eps(1.0)] .= 1.0
            xnorm = norm(fjacnorm__ .* x)
            delta = xnorm > 0 ? xnorm * factor : factor
        else
            fjacnorm__ = max.(0.1 .* fjacnorm__, fjacnorm)
            xnorm = norm(fjacnorm__ .* x)
        end
        pstep = ep_dogleg(fjac, fval, fjacnorm__, delta)
        pnorm = norm(fjacnorm__ .* pstep)
        xx = x .- pstep
        x0 = copy(x)
        ww = fval .- fjac * pstep
        if !ep_safe_residuals!(fval1, p, xx)
            delta *= radiusfactor
            iter += 1
            continue
        end
        fnorm1 = norm(fval1)
        if fnorm1 < tolf
            x .= xx
            errorflag = false
            info = 1
            continue
        end
        actualreduction = fnorm1 < fnorm ? 1.0 - (fnorm1 / fnorm)^2 : -1.0
        tt = norm(ww)
        predictedreduction = tt < fnorm ? 1.0 - (tt / fnorm)^2 : 0.0
        ratio = predictedreduction > 0 ? actualreduction / predictedreduction : 0.0
        if iter == 1
            delta = min(delta, pnorm)
        end
        if ratio < relativereductionthreshold
            ncsucc = 0
            delta *= radiusfactor
        else
            ncsucc += 1
            if abs(ratio - 1.0) < relativereductionthreshold
                delta = pnorm / radiusfactor
            elseif ratio >= radiusfactor || ncsucc > 1
                delta = max(delta, pnorm / radiusfactor)
            end
        end
        if ratio > 1e-4
            x .= xx
            fval .= fval1
            xnorm = norm(fjacnorm__ .* x)
            fnorm = fnorm1
        end
        ncslow += 1
        if actualreduction >= actualreductionthreshold
            ncslow = 0
        end
        iter += 1
        if iter == maxit
            info = 2
            x .= xinit
            continue
        end
        if delta < tolx * xnorm
            info = 3
            x .= xinit
            errorflag = true
            continue
        end
        if tolx > 0 && max(0.1 * delta, pnorm) <= 10 * eps(xnorm) * xnorm
            info = 5
            x .= xinit
            errorflag = true
            continue
        end
        if ncslow == 15
            info = 4
            x .= xinit
            errorflag = true
            continue
        end
        fjac0 = fjac
        fjac = ep_safe_jacobian(p, x)
        if fjac === nothing
            x .= x0
            fjac = fjac0
            delta *= radiusfactor
            continue
        end
        if !ep_finite(fjac)
            x .= x0
            fjac = fjac0
            delta *= radiusfactor
        end
    end
    return (x, errorflag, info)
end

"""
    ep_dynare_solve!(p, y; maxit, tolf, tolx) -> (y, errorflag)

`dynare_solve.m` with `solve_algo = 9` on the stochastic perfect foresight problem: returns at
once when the largest residual of the guess is below `tolf`; a guess with non-finite residuals
or Jacobian is replaced by random draws (as `dynare_solve!`, with Julia's generator); then
`trust_region.m`.
"""
function ep_dynare_solve!(p::EPProblem, y::Vector{Float64}; maxit, tolf, tolx)
    N = length(y)
    fvec = zeros(N)
    okf = ep_safe_residuals!(fvec, p, y)
    okf && maximum(abs, fvec; init = 0.0) < tolf && return (y, false)
    if !(okf && ep_finite(ep_safe_jacobian(p, y)))
        y0 = copy(y)
        idx = any(!iszero, y) ? findall(!iszero, y) : collect(1:N)
        in0 = length(idx)
        rng = MersenneTwister(1)
        wrong = true
        for draw in (() -> rand(rng, in0) .* 10, () -> randn(rng, in0) .* 10, () -> -rand(rng, in0) .* 10)
            tentative = 0
            while wrong && tentative <= in0 * 10
                tentative += 1
                y[idx] .= draw()
                wrong = !(ep_safe_residuals!(fvec, p, y) && ep_finite(ep_safe_jacobian(p, y)))
            end
            wrong || break
        end
        wrong && (y .= y0; return (y, true))
    end
    y, errorflag, _ = ep_trust_region!(p, y, tolf = tolf, tolx = tolx, maxit = maxit)
    return (y, errorflag)
end

#
# extended_path_homotopy.m (order 0)
#

"""
    extended_path_homotopy!(context, endo_simul, exo_simul, ss, xss, periods, o) -> (success, endo_simul)

MATLAB's `extended_path_homotopy.m` with `method = 2` and `order = 0`, called when the perfect
foresight problem of a period fails. First loop: the share `weight` of the shocks and of the
initial condition's distance to the steady state starts at 0.1, is multiplied by 1.2 after a
success (the factor grows after five successes in a row), divided by 1.1 after a failure before
any success, and moved back towards the last successful weight otherwise; at most 100 steps.
If it fails, second loop: from the original guess, the shocks are scaled by `0:0.001:1` (initial
condition unscaled), stopping at the first failure. As in MATLAB, the matrix returned after
success is the solution of the last weight **before** 1 (MATLAB does not store the solution at
weight 1), so the path of that period is the solution of a problem with a share `< 1` of the shock.
"""
function extended_path_homotopy!(context::Context, endo_simul::Matrix{Float64}, exo_simul::Matrix{Float64},
                                 ss::Vector{Float64}, xss::Vector{Float64}, periods::Int,
                                 o::PerfectForesightSolverOptions72)
    endo_simul0 = copy(endo_simul)
    noconvergence = true
    iteration = 0
    weight = 0.1
    maxiter = 100
    increase_flag = false
    increase_factor = 1.2
    decrease_factor = 1.1
    state = falses(5)
    oldweight = weight
    while noconvergence
        iteration += 1
        endo = copy(endo_simul)
        endo[:, 1] .= ss .+ weight .* (endo_simul0[:, 1] .- ss)
        exo = weight .* exo_simul .+ (1 - weight) .* transpose(xss)
        flag, _, _ = pf_solver_core!(context, endo, exo, ss, xss, periods, o)
        state[2:end] .= state[1:end-1]
        state[1] = flag
        if flag
            if weight == 1
                noconvergence = false
                break
            end
            if all(state)
                increase_factor = 1 + (increase_factor - 1) * 1.1
                fill!(state, false)
            end
            oldweight = weight
            weight = min(weight * increase_factor, 1.0)
            increase_flag = true
            endo_simul = endo
        else
            if increase_flag
                weight = oldweight + (weight - oldweight) / 100
            else
                weight = min(weight / decrease_factor, 1.0)
            end
        end
        iteration > maxiter && break
        weight < 1e-9 && break
    end
    if noconvergence
        endo_simul = endo_simul0
        weights = 0:(1/1000):1
        index = 1
        while noconvergence
            weight = weights[index]
            endo = copy(endo_simul)
            exo = weight .* exo_simul .+ (1 - weight) .* transpose(xss)
            flag, _, _ = pf_solver_core!(context, endo, exo, ss, xss, periods, o)
            if flag
                if weight == 1
                    noconvergence = false
                    continue
                end
                index += 1
                endo_simul = endo
            else
                break
            end
        end
    end
    return !noconvergence, endo_simul
end

#
# Decision rules used by the options hybrid and use_first_order_solution
#

# MATLAB's resol(0, M_, options, ...) at `order`: the decision rule in MATLAB's layout. The
# perturbation code resets the steady state of the exogenous variables to zero and recomputes
# the steady state; the trends are restored afterwards.
function ep_decision_rule(context::Context, order::Int)
    model = context.models[1]
    results = context.results.model_results[1]
    trends = results.trends
    saved = (copy(trends.endogenous_steady_state), copy(trends.exogenous_steady_state))
    try
        ws = DynamicWs(context, order = order)
        compute_stoch_simul!(context, ws, ComputeStochSimulWs(context), context.work.params,
                             StochSimulOptions(Dict{String,Any}("order" => order)); variance_decomposition = false)
        G = order == 1 || length(results.solution_derivatives) < 2 ? [results.linearrationalexpectations.g1] :
            results.solution_derivatives
        return StochSimulDecisionRule(model, G, length(G), copy(trends.endogenous_steady_state))
    finally
        trends.endogenous_steady_state = saved[1]
        trends.exogenous_steady_state = saved[2]
    end
end

# initial condition: M_.endo_histval (histval values, 0 for the variables histval doesn't set)
# or the steady state
function ep_initial_conditions(context::Context, ss::Vector{Float64})
    hv = endo_histval(context)
    return isempty(hv) ? copy(ss) : hv[:, end]
end

"""
    extended_path_simulation!(context = context; periods, solver_periods = 200, order = 0,
                              shocks = nothing, kwargs...)
    extended_path_simulation!(context, o::ExtendedPathOptions; shocks = nothing)

Extended path (MATLAB's `extended_path`, Dynare 7.2). In each period `t` a perfect foresight
problem of `solver_periods` periods is solved, from the previous period's values, with the
shocks of period `t` known in its first period; the first period of the solution is kept.

* `order = 0`: the exogenous variables are at their steady state after the first period (MATLAB
  sets the first period of every exogenous variable to the shock, so a variable with zero variance
  and a non-zero steady state is 0 in that period, as here). Solved as MATLAB does
  (`stack_solve_algo = 7`, `solve_algo = 9`; with `lmmcp`, `solve_algo = 10`). When a period fails,
  MATLAB's `extended_path_homotopy` (see [`extended_path_homotopy!`](@ref)).
* `order >= 1` (stochastic extended path): the expectations of the next `order` periods are
  integrated over the shocks with the nodes and weights of `integration` (see
  [`setup_integration_nodes`](@ref)) on the full (`algo = 0`) or sparse (`algo = 1`) tree of
  future paths (see [`ep_tree`](@ref)); the stacked problem is solved with `dynare_solve`
  (`solve_algo = 9`, trust region, `maxit = 500`, `tolf = tolx = 1e-5`) starting from the solution
  of the previous period's problem (as MATLAB does, not shifted). No homotopy (MATLAB sets
  `no_homotopy`). `hybrid_order = 2` adds half of `ghs2` (the constant of the second-order
  decision rule) to the expected values of the last period of the tree.

`shocks` (`periods × exogenous_nbr`) replays given innovations; otherwise they are drawn from
`N(0, Sigma_e)` with Julia's generator (MATLAB's draws can't be reproduced). If a period fails,
the simulation stops with `status = false`, the later columns staying NaN.
"""
function extended_path_simulation!(context::Context = context; periods::Int, solver_periods::Int = 200,
                                   order::Int = 0, shocks = nothing, maxit::Int = 500, kwargs...)
    o = ExtendedPathOptions(; periods = periods, solver_periods = solver_periods, order = order,
                            maxit = maxit, kwargs...)
    return extended_path_simulation!(context, o; shocks = shocks)
end

function extended_path_simulation!(context::Context, o::ExtendedPathOptions; shocks = nothing)
    ensure_model_functions!(context)
    m = context.models[1]
    n = m.endogenous_nbr
    nx = m.exogenous_nbr
    periods = o.periods
    isempty(controlled_path_list(context)) ||
        error("extended_path: command is not compatible with perfect_foresight_controlled_paths block.")
    m.exogenous_deterministic_nbr == 0 || error("Extended path does not support varexo_det.")
    m.maximum_lag == 0 && error("(Stochastic) Extended path is not supported for purely forward-looking models.")
    if m.maximum_lead == 0
        o.order > 0 && error("Stochastic extended path does not support purely backward-looking models.")
        error("extended_path: Dynare.jl does not support purely backward-looking models yet (MATLAB solves them with solver_periods = 1)")
    end
    m.maximum_lag == 1 && m.maximum_lead == 1 ||
        error("extended_path: Dynare.jl supports only models with one lag and one lead")
    o.order >= 0 || error("extended_path: order must be a non-negative integer")
    o.order > 0 && o.solver_periods <= o.order &&
        error("extended_path: solver_periods ($(o.solver_periods)) must be larger than order ($(o.order))")
    o.integration in EP_INTEGRATION_ALGORITHMS ||
        error("Stochastic extended path:: Unknown integration algorithm $(o.integration)!")
    o.algo in (0, 1) || error("extended_path: ep.stochastic.algo = $(o.algo) is not supported (0: tree=perfect, 1: tree=sparse)")
    ss, xss = current_steady_state(context)
    Sigma = m.Sigma_e
    pos = findall(i -> Sigma[i, i] > 0, 1:nx)
    Omega = isempty(pos) ? zeros(0, 0) : Matrix(cholesky(Symmetric(Sigma[pos, pos])).U)
    # extended_path_initialization.m
    if o.hybrid_order == 1
        @warn "extended_path:: hybrid=1 is equivalent to hybrid=0 (option value must be an integer greater than 1 to be effective)."
    end
    o.hybrid_order > 2 &&
        error("extended_path: hybrid = $(o.hybrid_order) is not supported by Dynare.jl (only hybrid = 2, the constant of the second-order decision rule)")
    h_correction = zeros(n)
    if o.hybrid_order == 2
        dr2 = ep_decision_rule(context, 2)
        isempty(dr2.ghs2) || (h_correction = 0.5 .* dr2.ghs2[dr2.inv_order_var])
    end
    dr1 = o.use_first_order_solution ? ep_decision_rule(context, 1) : nothing
    # MATLAB 7.2 reads lmmcp only at order 0 (perfect_foresight_solver_core); at order > 0 it would
    # need ep.solve_algo = 10, which the extended_path command can't set: the option is ignored
    # (test/parity/perfect_foresight x30: same paths as without it)
    if o.lmmcp && o.order > 0
        @warn "extended_path: option lmmcp is ignored when order > 0 (as in MATLAB Dynare 7.2)"
    end
    # extended_path_initialization.m (Dynare 7.2, lines 97-100): the global random stream is reset
    # to the default seed at every extended_path command (ep.set_dynare_seed_to_default = 1, which
    # no option of the command changes; the recorded streams of set_dynare_seed are kept, as MATLAB
    # discards the function's return value). So the shocks are those of seed 0, whatever
    # set_dynare_seed or earlier draws did, and later draws of the run continue from them.
    Random.seed!(0)
    # extended_path_shocks.m
    if shocks === nothing
        shocks = zeros(periods, nx)
        if !isempty(pos)
            shocks[:, pos] .= transpose(transpose(Omega) * randn(length(pos), periods))
        end
    end
    size(shocks) == (periods, nx) || error("extended_path: shocks must be a $periods × $nx matrix")
    P = o.solver_periods
    paths = fill(NaN, n, periods + 1)
    paths[:, 1] .= ep_initial_conditions(context, ss)
    spfm_exo = repeat(transpose(xss), P + 2, 1)
    pfo = PerfectForesightSolverOptions72(stack_solve_algo = o.stack_solve_algo, solve_algo = o.solve_algo,
                                          maxit = o.maxit, tolf = o.tolf, tolx = o.tolx, display = false,
                                          lmmcp = o.lmmcp && o.order == 0)
    # stochastic extended path: the tree, the exogenous vectors of the blocks
    prob = nothing
    y = Float64[]
    if o.order > 0
        isempty(pos) && error("extended_path: order > 0 needs at least one shock with a positive variance")
        nodes, weights = setup_integration_nodes(o, Omega)
        # solve_stochastic_perfect_foresight_model_0.m/_1.m: the node equal to zero comes first
        kz = findfirst(r -> sum(abs, view(nodes, r, :)) < 1e-12, axes(nodes, 1))
        kz === nothing && error(o.algo == 0 ? "solve_stochastic_perfect_foresight_model_0: there is no node equal to zero" :
                                "there is no nodes equal to zero")
        perm = vcat(kz, setdiff(axes(nodes, 1), kz))
        nodes = nodes[perm, :]
        weights = weights[perm]
        nnodes = length(weights)
        blocks, block_nbr, _ = ep_tree(o.order, o.algo, nnodes, P, weights, o.hybrid_order > 0)
        exo = repeat(transpose(xss), 2 + nnodes, 1)
        for k in 1:nnodes
            exo[2+k, pos] .= nodes[k, :]
        end
        prob = EPProblem(StackedModel(context), blocks, exo, zeros(n), copy(ss), ss, h_correction, zeros(3n))
        y = repeat(ss, block_nbr)
    end
    status = true
    previous = Matrix{Float64}(undef, 0, 0)
    for t in 2:periods+1
        spfm_exo[2, :] .= shocks[t-1, :]
        y0 = paths[:, t-1]
        if o.use_first_order_solution
            endo = zeros(n, P + 2)
            simult_!(endo, y0, dr1, spfm_exo[2:end, :], 1, false)
        elseif t > 2
            endo = hcat(previous[:, 2:end], ss)
        else
            endo = hcat(y0, repeat(ss, 1, P + 1))
        end
        if o.order == 0
            success, _, _ = pf_solver_core!(context, endo, spfm_exo, ss, xss, P, pfo)
            if !success
                success, endo = extended_path_homotopy!(context, endo, spfm_exo, ss, xss, P, pfo)
                success && @warn "extended_path: period $t solved by extended_path_homotopy (as in MATLAB, the solution of its last step before the full shock is kept)"
            end
        else
            # the initial condition and the terminal condition of every path come from endo
            prob.y0 .= endo[:, 1]
            o.algo == 0 && (prob.yT .= endo[:, end])
            prob.exo[1, :] .= spfm_exo[2, :]
            y, errorflag = ep_dynare_solve!(prob, y, maxit = o.maxit, tolf = o.tolf, tolx = o.tolx)
            success = !errorflag
            endo[:, 2] .= y[1:n]
        end
        if !success
            @warn "extended_path: No convergence of the (stochastic) perfect foresight solver (in period $t)!"
            status = false
            break
        end
        paths[:, t] .= endo[:, 2]
        previous = endo
    end
    exo_simul = vcat(transpose(xss), shocks)
    res = ExtendedPathResults(status, paths, exo_simul)
    context.workspaces[:extended_path] = res
    store_simulation!(context, paths, exo_simul, periods, 1, name = "extended_path")
    return res
end
