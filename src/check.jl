# The `check` command. Ported from matlab/check.m and the part of
# matlab/stochastic_solver/dyn_first_order_solver.m that computes dr.eigval, dr.edim and
# dr.full_rank (Dynare 7.2), Copyright (C) Dynare Team, GPL-3. The generalized Schur
# decomposition is LinearRationalExpectations' (first_order_solver!).

"""
    CheckResults

Results of the `check` command: `eigenvalues` (MATLAB's `oo_.dr.eigval`, the generalized
eigenvalues of the first-order problem, infinite ones included, in the order of the
decomposition), `n_forward` (`M_.nsfwrd`, forward-looking variables), `n_explosive` (`dr.edim`,
eigenvalues larger than `qz_criterium` in modulus), `full_rank` (`dr.full_rank`, the rank
condition), `result` (order and rank conditions verified), `qz_criterium`.
"""
struct CheckResults
    eigenvalues::Vector{ComplexF64}
    n_forward::Int
    n_explosive::Int
    full_rank::Bool
    result::Bool
    qz_criterium::Float64
end

"""
    check_results(context = context)

The results of the last `check` command (`CheckResults`), or `nothing`.
"""
check_results(context::Context = context) = get(context.workspaces, :check, nothing)

"""
    dynare_check!(context, field)

`check` command: computes the steady state again (`resol.m`: the block, or the solver started
from the current steady state; `steady(nocheck)` stays in force), then the eigenvalues of the
first-order problem at that point, and checks the Blanchard-Kahn order condition (number of
eigenvalues larger than 1 + 1e-6 in modulus equal to the number of forward-looking variables)
and the rank condition. Prints as MATLAB and stores a `CheckResults` in
`context.workspaces[:check]` (MATLAB stores only `oo_.dr.eigval`). A generalized eigenvalue close
to 0/0 (MATLAB's error code 7, threshold 1e-6) raises LinearRationalExpectations'
`QZZeroEigenvalueException`. Options: `solve_algo`
(steady-state solver); `qz_zero_threshold` raises an error.
"""
function dynare_check!(context::Context, field::Dict{String,Any} = Dict{String,Any}())
    solve_algo = 4
    display = true
    for (k, v) in pairs(persistent_noprint!(context, get(field, "options", Dict{String,Any}())))
        if k == "solve_algo"
            solve_algo = Int(v)
            check_solve_algo(solve_algo, "CHECK")
        elseif k == "noprint"
            display = !(v == true)
        elseif k == "qz_zero_threshold"
            error("check: option qz_zero_threshold is not supported by Dynare.jl")
        else
            error("check: option $k is not supported by Dynare.jl")
        end
    end
    steady_options = get(context.workspaces, :steady_options, nothing)
    nocheck = isnothing(steady_options) ? false : steady_options.nocheck
    tolf = current_solve_tolf(context)
    m = context.models[1]
    ys, xs = current_steady_state(context)
    if m.exogenous_deterministic_nbr > 0
        context.modfileinfo.has_endval &&
            error("check: varexo_det with an endval block is not supported by Dynare.jl yet")
        # the model's functions take the deterministic exogenous variables after the others
        xs = exogenous_with_det(context, xs)
    end
    ys = evaluate_steady_state!(context, ys, xs, context.work.params, check_flag = !nocheck,
                                tolf = tolf, solve_algo = solve_algo)
    res = check_eigenvalues(context, ys, xs)
    context.workspaces[:check] = res
    display && display_check(res)
    return res
end

"""
    dynamic_jacobian_dense(context, ys, xs)

Dense Jacobian of the dynamic model (`endogenous_nbr × (3 endogenous_nbr + exogenous_nbr)`, plus
the columns of the deterministic exogenous variables with `varexo_det`, whose steady state `xs`
then includes) at the steady state `ys`, `xs`.
"""
function dynamic_jacobian_dense(context::Context, ys::Vector{Float64}, xs::Vector{Float64})
    ensure_model_functions!(context)
    m = context.models[1]
    n = m.endogenous_nbr
    nx = m.exogenous_nbr + m.exogenous_deterministic_nbr
    colptr = m.dynamic_g1_sparse_colptr
    rowval = m.dynamic_g1_sparse_rowval
    T = zeros(sum(m.dynamic_tmp_nbr[1:2]))
    nzval = zeros(length(rowval))
    y3 = repeat(ys, 3)
    try
        DFunctions.dynamic_derivatives!(T, nzval, y3, xs, context.work.params, ys)
    catch e
        e isa DomainError || rethrow()
        # MATLAB's complex arithmetic and the test of stochastic_solvers.m (error 6)
        matlab_complex_jacobian!(T, zeros(n), nzval, y3, xs, context.work.params, ys)
    end
    g1 = zeros(n, 3n + nx)
    for c in 1:3n+nx, k in colptr[c]:colptr[c+1]-1
        g1[rowval[k], c] = nzval[k]
    end
    return g1
end

function check_eigenvalues(context::Context, ys::Vector{Float64}, xs::Vector{Float64})
    m = context.models[1]
    n = m.endogenous_nbr
    nx = m.exogenous_nbr
    lli = m.lead_lag_incidence
    g1 = dynamic_jacobian_dense(context, ys, xs)
    if m.maximum_endo_lead == 0
        # purely backward and static models: stochastic_solvers.m takes the eigenvalues of the transition matrix of
        # the states, and the rank condition holds
        results = LRE.LinearRationalExpectationsResults(n, nx, m.n_states)
        qz_criterium = LRE.GeneralizedSchurOptions().criterium
        try
            backward_first_order!(results, g1, m, qz_criterium)
        catch e
            e isa UnstableSystemException || rethrow()
        end
        n_explosive = count(>(qz_criterium), abs.(results.eigenvalues))
        return CheckResults(results.eigenvalues, 0, n_explosive, true, n_explosive == 0, qz_criterium)
    end
    # the Jacobian restricted to the variables present at each lag (as Dynare.jl's stoch_simul)
    cols = Int[]
    for i in axes(lli, 1), j in 1:n
        lli[i, j] > 0 && push!(cols, (i - m.maximum_endo_lag) * n + j)
    end
    append!(cols, 3n .+ (1:nx))
    compressed = g1[:, cols]
    n_forward = m.n_fwrd + m.n_both
    # the whole pencil: the rank condition reads its Schur vectors
    options = LRE.LinearRationalExpectationsOptions(generalized_schur = LRE.GeneralizedSchurOptions(deflation = false))
    qz_criterium = options.generalized_schur.criterium
    lre_ws = workspace(LRE.LinearRationalExpectationsWs, context, algo = "GS")
    lre_results = LRE.LinearRationalExpectationsResults(n, nx, m.n_states)
    # whether the solver went past the decomposition and the count of the eigenvalues: it has then factorized Z22 in place
    factorized = true
    try
        LRE.first_order_solver!(lre_results, compressed, options, lre_ws)
    catch e
        # Blanchard-Kahn failures: LinearRationalExpectations stores the eigenvalues first; an
        # eigenvalue close to 0/0 is an error, as in MATLAB (check.m: print_info for info 7)
        e isa InterruptException && rethrow()
        e isa LRE.QZZeroEigenvalueException && rethrow()
        isempty(lre_results.eigenvalues) && rethrow()
        factorized = !(e isa Union{UnstableSystemException, UndeterminateSystemException, LinearAlgebra.LAPACKException})
    end
    eigenvalues = ComplexF64.(lre_results.eigenvalues)
    n_explosive = count(λ -> !(abs(λ) < qz_criterium), eigenvalues)
    full_rank = true
    solver_ws = lre_ws.solver_ws
    if solver_ws isa LRE.LinearGsSolverWs
        vsr = solver_ws.solver_ws.schurws.vsr
        n1 = LRE.n_backward(lre_ws.ids)
        if size(vsr, 1) > n1
            rc = factorized ? schur_rcond(lre_ws) : 1 / cond(vsr[n1+1:end, n1+1:end], 1)
            full_rank = !(rc < 1e-9)
        end
    end
    result = (n_explosive == n_forward) && full_rank
    return CheckResults(eigenvalues, n_forward, n_explosive, full_rank, result, qz_criterium)
end

function display_check(res::CheckResults)
    eigenvalues = res.eigenvalues
    p = sortperm(abs.(eigenvalues))
    println()
    println("EIGENVALUES:")
    @printf("%16s %16s %16s\n", "Modulus", "Real", "Imaginary")
    for i in p
        λ = eigenvalues[i]
        @printf("%16.4g %16.4g %16.4g\n", abs(λ), real(λ), imag(λ))
    end
    @printf("\nThere are %d eigenvalue(s) larger than 1 in modulus ", res.n_explosive)
    @printf("for %d forward-looking variable(s).\n", res.n_forward)
    println()
    if res.result
        println("The order and rank conditions are verified.")
    elseif res.n_forward != res.n_explosive
        println("The order condition is NOT verified.")
    else
        println("The rank condition is NOT verified.")
    end
    println()
end
