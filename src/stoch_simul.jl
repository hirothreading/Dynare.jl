# stoch_simul at order 1, 2 and 3: the decision rule in MATLAB Dynare's layout, simulations,
# impulse response functions and moments.
#
# Ported from MATLAB Dynare 7.2 (Dynare Team, GPL-3): matlab/stochastic_solver/stoch_simul.m,
# matlab/stochastic_solver/stochastic_solvers.m (layout of oo_.dr), matlab/stochastic_solver/simult_.m,
# matlab/stochastic_solver/simult.m, matlab/stochastic_solver/irf.m, matlab/get_lower_cholesky_covariance.m,
# matlab/moments/th_autocovariances.m, matlab/moments/disp_th_moments.m,
# matlab/moments/conditional_variance_decomposition.m, matlab/moments/disp_moments.m,
# matlab/+pruned_SS/pruned_state_space_system.m, matlab/moments/disp_th_moments_pruned_state_space.m.
# The higher-order derivatives of the solution come from KOrderPerturbations.jl.

#############################################################################################
# Decision-rule ordering (MATLAB: set_state_space.m, manual "Typology and ordering of variables")
#############################################################################################

"""
    dr_ordering(model::Model) -> (order_var, nstatic, npred, nboth, nfwrd)

MATLAB's decision-rule order of the endogenous variables: static variables, then purely
backward ("predetermined"), then variables with both a lag and a lead, then purely forward
variables, each group in declaration order (`oo_.dr.order_var`).
"""
function dr_ordering(model::Model)
    i_static = sort(model.i_static)
    i_pred = sort(model.i_bkwrd)
    i_both = sort(model.i_both)
    i_fwrd = sort(model.i_fwrd)
    order_var = vcat(i_static, i_pred, i_both, i_fwrd)
    @assert sort(order_var) == 1:model.endogenous_nbr
    return order_var, length(i_static), length(i_pred), length(i_both), length(i_fwrd)
end

#############################################################################################
# Derivatives of the dynamic model in the layout of KOrderPerturbations
#############################################################################################

# columns of the compact derivatives used by KOrderPerturbations: states (model.i_bkwrd_b) at t-1,
# the variables present at t, forward variables at t+1, shocks
function korder_columns(model::Model)
    n = model.endogenous_nbr
    return vcat(model.i_bkwrd_b,
                n .+ model.i_current,
                2*n .+ model.i_fwrd_b,
                3*n .+ collect(1:model.exogenous_nbr))
end

# largest dense third-derivative array of the model that korder_model_derivatives allocates (GB)
const KORDER_DENSE_F3_MAX_GB = 2.0
# KOrderPerturbations (fork, branch sweep-fixes) takes the third derivatives of the model in a sparse
# matrix: no dense n x nc^3 array
const KORDER_SPARSE_F3 = isdefined(KOrderPerturbations, :f3_mul_kron3!)

function read_dynamic_g3_sparse_indices(context::Context)
    file = joinpath(context.modfileinfo.modfilepath, "model", "json", "modfile.json")
    isfile(file) || error("stoch_simul(order = 3): $file, written by the preprocessor, is missing")
    j = read_preprocessor_json(file)
    haskey(j, "dynamic_g3_sparse_indices") ||
        error("stoch_simul(order = 3): the preprocessor did not write the third-order derivatives")
    return [Vector{Int}(v) for v in j["dynamic_g3_sparse_indices"]]
end

"""
    korder_model_derivatives(context, jacobian, order) -> F

The derivatives of the dynamic model at the deterministic steady state up to `order`, restricted to
the columns that KOrderPerturbations uses (`korder_columns`), unfolded: `F[k]` is
`n x nc^k`. `jacobian` is the full sparse Jacobian (`n x (3n + nx)`) already evaluated by the
first-order solution. The second and third derivatives are evaluated here from the preprocessor's
functions (`SparseDynamicG2!`, `SparseDynamicG3!`).
"""
function korder_model_derivatives(context::Context, jacobian::AbstractMatrix{Float64}, order::Int)
    ensure_model_functions!(context)
    model = context.models[1]
    results = context.results.model_results[1]
    params = context.work.params
    n = model.endogenous_nbr
    k = korder_columns(model)
    nc = length(k)
    # with varexo_det the derivatives have the columns of the deterministic exogenous variables
    # last and are evaluated at their steady state (stochastic_solvers.m); they don't enter the
    # solution of KOrderPerturbations (dyn_second_order_solver.m: zero rows in zx and zu), so the
    # entries with these columns are left out below (pos = 0)
    nxd = model.exogenous_deterministic_nbr
    pos = zeros(Int, 3*n + model.exogenous_nbr + nxd)
    pos[k] .= 1:nc
    steadystate = results.trends.endogenous_steady_state
    endogenous3 = repeat(steadystate, 3)
    exogenous = exogenous_with_det(context, results.trends.exogenous_steady_state)
    is_det(i) = i > 3*n + model.exogenous_nbr
    F = Vector{AbstractMatrix{Float64}}(undef, order)
    F[1] = Matrix(jacobian)[:, k]
    T = zeros(sum(model.dynamic_tmp_nbr[1:min(order + 1, length(model.dynamic_tmp_nbr))]))
    if order >= 2
        for k in 2:order
            isfile(joinpath(context.modfileinfo.modfilepath, "model", "julia", "SparseDynamicG$(k)!.jl")) ||
                error("stoch_simul: order = $order needs the derivatives of order $k of the model, which " *
                      "the preprocessor didn't write (it writes them up to the largest order of the .mod file's commands)")
        end
        indices2 = model.dynamic_g2_sparse_indices
        values2 = zeros(length(indices2))
        DFunctions.dynamic_derivatives2!(T, values2, endogenous3, exogenous, params, steadystate)
        F2 = zeros(n, nc*nc)
        for (v, (eq, i1, i2)) in zip(values2, indices2)
            p1 = pos[i1]
            p2 = pos[i2]
            (is_det(i1) || is_det(i2)) && continue
            (p1 == 0 || p2 == 0) && (iszero(v) ? continue :
                error("stoch_simul: a second derivative with respect to a variable absent from the first-order structure"))
            F2[eq, (p1 - 1)*nc + p2] = v
            F2[eq, (p2 - 1)*nc + p1] = v
        end
        F[2] = F2
    end
    if order >= 3
        if !KORDER_SPARSE_F3
            # dense third derivatives: n x nc^3 Float64 (Andreasen (2012) of DSGE_mod: 134 x 224^3, 12 GB)
            gb = 8.0*n*float(nc)^3/2^30
            gb <= KORDER_DENSE_F3_MAX_GB ||
                error(@sprintf("stoch_simul(order = 3): the third derivatives of the model, stored dense (%d x %d^3), would need %.1f GB (limit %.1f GB): models of this size are not supported at order 3 yet",
                               n, nc, gb, KORDER_DENSE_F3_MAX_GB))
        end
        indices3 = read_dynamic_g3_sparse_indices(context)
        values3 = zeros(length(indices3))
        DFunctions.dynamic_derivatives3!(T, values3, endogenous3, exogenous, params, steadystate)
        # every permutation of each nonzero, once (the preprocessor lists each derivative once, with
        # sorted indices; a permutation can repeat when two indices are equal)
        entries = Dict{Tuple{Int, Int}, Float64}()
        for (v, (eq, i1, i2, i3)) in zip(values3, indices3)
            p = (pos[i1], pos[i2], pos[i3])
            (is_det(i1) || is_det(i2) || is_det(i3)) && continue
            any(iszero, p) && (iszero(v) ? continue :
                error("stoch_simul: a third derivative with respect to a variable absent from the first-order structure"))
            for (a, b, c) in ((p[1], p[2], p[3]), (p[1], p[3], p[2]), (p[2], p[1], p[3]),
                              (p[2], p[3], p[1]), (p[3], p[1], p[2]), (p[3], p[2], p[1]))
                entries[(eq, ((a - 1)*nc + b - 1)*nc + c)] = v
            end
        end
        if KORDER_SPARSE_F3
            F[3] = sparse([e[1] for e in keys(entries)], [e[2] for e in keys(entries)], collect(values(entries)), n, nc^3)
        else
            F3 = zeros(n, nc^3)
            for ((eq, col), v) in entries
                F3[eq, col] = v
            end
            F[3] = F3
        end
    end
    return F
end

"""
    hessian_eq_zero(model) -> Bool

MATLAB's `M_.hessian_eq_zero` (Dynare 7.2): whether the second derivatives of the dynamic model
are structurally zero, as the preprocessor decides it (`M_.nonzero_hessian_eqs` empty): the
sparsity pattern of the second derivatives in the preprocessor's JSON
(`dynamic_g2_sparse_indices`) is empty. Only meaningful when the preprocessor wrote the second
derivatives (a command of order 2 or more in the `.mod` file; [`korder_model_derivatives`](@ref)
checks it).
"""
hessian_eq_zero(model) = isempty(model.dynamic_g2_sparse_indices)

"""
    korder_solution(context, jacobian, order) -> G

Solves for the derivatives of the decision rule up to `order` with KOrderPerturbations, given the
first-order solution in `results.linearrationalexpectations`. `G[k]` is `n x N^k`, unfolded, with
rows in declaration order and columns the Kronecker powers of `[states (model.i_bkwrd_b); shocks;
σ]`, `N = n_states + nx + 1`. Order 3 needs a KOrderPerturbations with the third-order solution
(`k_order_solution_3!`, the `order3` branch of the user's fork); KOrderPerturbations 0.1.2 stops at
order 2 (see `korder_check_order`).
"""
function korder_solution(context::Context, jacobian::AbstractMatrix{Float64}, order::Int)
    model = context.models[1]
    results = context.results.model_results[1]
    F = korder_model_derivatives(context, jacobian, order)
    N = model.n_states + model.exogenous_nbr + 1
    G = Vector{Matrix{Float64}}(undef, 0)
    push!(G, copy(results.linearrationalexpectations.g1))
    # a structurally zero Hessian (MATLAB: M_.hessian_eq_zero, decided by the preprocessor: no
    # equation has a symbolically nonzero second derivative, `M_.nonzero_hessian_eqs` is empty;
    # here: the sparsity pattern of the second derivatives is empty): stoch_simul goes back to
    # order 1 (stoch_simul.m:57-60, stochastic_solvers.m:52-55). A Hessian that is zero only at the
    # steady state is not: MATLAB then solves at order 2 or 3 (PYDYNARE_TRIAGE.md #960)
    hessian_eq_zero(model) && return G
    # stochastic_solvers.m:232-237 (Dynare 7.2)
    if model.maximum_endo_lead == 0
        println("\nSTOCHASTIC_SOLVER: Dynare does not solve purely backward models at higher order.")
        println("STOCHASTIC_SOLVER: To circumvent this restriction, you can add a forward-looking dummy equation of the form:")
        println("STOCHASTIC_SOLVER: junk=0.9*junk(+1);")
        error("2nd and 3rd order approximation not implemented for purely backward models")
    end
    for i in 2:order
        push!(G, zeros(model.endogenous_nbr, N^i))
    end
    korderws = KOrderPerturbations.KOrderWs(model.endogenous_nbr,
                                            model.n_fwrd + model.n_both,
                                            model.n_states,
                                            model.n_current,
                                            model.exogenous_nbr,
                                            model.i_fwrd_b,
                                            model.i_bkwrd_b,
                                            model.i_current,
                                            1:model.n_states,
                                            order)
    moments = [zeros(1), vec(model.Sigma_e)]
    try
        for i in 2:order
            # the second-order code of KOrderPerturbations takes dense matrices only
            Fi = i == 2 ? Matrix{Float64}[F[1], F[2]] : F
            KOrderPerturbations.k_order_solution!(G, Fi, moments, i, korderws)
        end
    catch e
        if e isa UndefVarError && e.var in (:ldiv!, :mul!, :rdiv!)
            # GeneralizedSylvesterSolver 0.2.1 does `using LinearAlgebra, QuasiTriangular`, and
            # QuasiTriangular 0.2.1 exports its own ldiv!, mul! and rdiv! (new functions, not methods
            # of LinearAlgebra's): the names are ambiguous in GeneralizedSylvesterSolver
            error("stoch_simul: order = $order can't be solved: KOrderPerturbations' generalized " *
                  "Sylvester solver fails in the installed GeneralizedSylvesterSolver.jl " *
                  "(`$(e.var)` is ambiguous between LinearAlgebra and QuasiTriangular, both used by " *
                  "GeneralizedSylvesterSolver): a bug in that package, to be fixed there")
        end
        rethrow()
    end
    return G
end

# KOrderPerturbations 0.1.2 computes the second-order terms only (k_order_solution! at order 3
# stores the shock derivatives with the second-order layout and computes no g_yσσ, g_uσσ, so there
# is no ghxss, ghuss); the third-order solution (g[3] with its σ-terms) comes with
# k_order_solution_3! (branch order3 of the user's fork of KOrderPerturbations.jl)
const KORDER_MAX_ORDER = isdefined(KOrderPerturbations, :k_order_solution_3!) ? 3 : 2

function korder_check_order(order::Int)
    if order > KORDER_MAX_ORDER
        error("stoch_simul: order = $order is not supported yet: KOrderPerturbations.jl " *
              "(v$(pkgversion(KOrderPerturbations))) computes the decision rule up to order " *
              "$(KORDER_MAX_ORDER) only" *
              (KORDER_MAX_ORDER < 3 ? " (no third-order derivatives of the solution, no ghxss/ghuss)" : ""))
    end
end

#############################################################################################
# Decision rule in MATLAB's layout
#############################################################################################

"""
    StochSimulDecisionRule(model, G, order, ys) -> dr

Builds MATLAB's `oo_.dr` arrays from the derivatives `G` of the decision rule computed by
KOrderPerturbations (or the first-order solution alone, `G = [g1]`).

Index mappings (`ov = order_var`, `p[s]` = position in `model.i_bkwrd_b` of the `s`-th state in
decision-rule order, `N = n_states + nx + 1`, `col(a, b) = (a - 1)*N + b`,
`col(a, b, c) = ((a - 1)*N + b - 1)*N + c`, `σ = N`):
- `ghx[r, s] = G[1][ov[r], p[s]]`, `ghu[r, j] = G[1][ov[r], n_states + j]`
- `ghxx[r, (s1 - 1)*ns + s2] = G[2][ov[r], col(p[s1], p[s2])]`,
  `ghxu[r, (s - 1)*nx + j] = G[2][ov[r], col(p[s], ns + j)]`,
  `ghuu[r, (j1 - 1)*nx + j2] = G[2][ov[r], col(ns + j1, ns + j2)]`, `ghs2[r] = G[2][ov[r], col(σ, σ)]`
- order 3, same pattern: `ghxxx`, `ghxxu`, `ghxuu`, `ghuuu` from `G[3]` with three indices,
  `ghxss[r, s] = G[3][ov[r], col(p[s], σ, σ)]`, `ghuss[r, j] = G[3][ov[r], col(ns + j, σ, σ)]`.
"""
function StochSimulDecisionRule(model::Model, G::Vector{Matrix{Float64}}, order::Int, ys::Vector{Float64})
    order_var, nstatic, npred, nboth, nfwrd = dr_ordering(model)
    ns = model.n_states
    nx = model.exogenous_nbr
    n = model.endogenous_nbr
    N = ns + nx + 1
    state_var = order_var[nstatic .+ (1:(npred + nboth))]
    p = [findfirst(==(v), model.i_bkwrd_b) for v in state_var]
    @assert length(p) == ns
    # z = [states in DR order; shocks] -> position in KOrderPerturbations' [states; shocks; σ]
    pz = vcat(p, ns .+ (1:nx))
    nz = ns + nx
    dr = StochSimulDecisionRule()
    dr.order = order
    dr.order_var = order_var
    dr.inv_order_var = invperm(order_var)
    dr.state_var = state_var
    dr.nstatic = nstatic
    dr.npred = npred
    dr.nboth = nboth
    dr.nfwrd = nfwrd
    dr.nspred = npred + nboth
    dr.ys = copy(ys)
    G1 = G[1]
    dr.ghx = G1[order_var, p]
    dr.ghu = G1[order_var, ns .+ (1:nx)]
    if order >= 2
        G2 = G[2]
        c2(a, b) = (a - 1)*N + b
        dr.ghxx = reshape_cols(G2, order_var, [c2(p[s1], p[s2]) for s1 in 1:ns for s2 in 1:ns])
        dr.ghxu = reshape_cols(G2, order_var, [c2(p[s], ns + j) for s in 1:ns for j in 1:nx])
        dr.ghuu = reshape_cols(G2, order_var, [c2(ns + j1, ns + j2) for j1 in 1:nx for j2 in 1:nx])
        dr.ghs2 = G2[order_var, c2(N, N)]
    end
    if order >= 3
        G3 = G[3]
        c3(a, b, c) = ((a - 1)*N + b - 1)*N + c
        dr.ghxxx = reshape_cols(G3, order_var, [c3(p[s1], p[s2], p[s3]) for s1 in 1:ns for s2 in 1:ns for s3 in 1:ns])
        dr.ghxxu = reshape_cols(G3, order_var, [c3(p[s1], p[s2], ns + j) for s1 in 1:ns for s2 in 1:ns for j in 1:nx])
        dr.ghxuu = reshape_cols(G3, order_var, [c3(p[s], ns + j1, ns + j2) for s in 1:ns for j1 in 1:nx for j2 in 1:nx])
        dr.ghuuu = reshape_cols(G3, order_var, [c3(ns + j1, ns + j2, ns + j3) for j1 in 1:nx for j2 in 1:nx for j3 in 1:nx])
        dr.ghxss = reshape_cols(G3, order_var, [c3(p[s], N, N) for s in 1:ns])
        dr.ghuss = reshape_cols(G3, order_var, [c3(ns + j, N, N) for j in 1:nx])
    end
    set_g_arrays!(dr, nx)
    return dr
end

reshape_cols(G::Matrix{Float64}, rows::Vector{Int}, cols::Vector{Int}) = G[rows, cols]

"""
    exo_det_length(context) -> Int

MATLAB's `oo_.dr.exo_det_length` (stochastic_solvers.m, Dynare 7.2): the last period of the
deterministic shocks of the `shocks` blocks (`M_.det_shocks`). As in MATLAB, every deterministic
shock counts, including those on stochastic exogenous variables (the test there is
`M_.det_shocks(i).exo_id`, which is never zero). Periods given as dates raise an error.
"""
function exo_det_length(context::Context)
    L = 0
    for s in deterministic_shocks(context)
        s.learnt_in == 1 || continue   # shocks(learnt_in = ...) are not in M_.det_shocks
        for p in s.periods
            p isa Integer || error("varexo_det: deterministic shocks given with dates are not supported")
            L = max(L, p)
        end
    end
    return L
end

"""
    set_ghud!(dr, jacobian, context)

The first-order derivatives of the decision rule with respect to the deterministic exogenous
variables (`varexo_det`): `dr.ghud[k]` (MATLAB's `oo_.dr.ghud{k}`, rows in decision-rule order) is
the effect on `y_t` of the deterministic exogenous variables of period `t + k - 1`, and
`dr.exo_det_length` (see [`exo_det_length`](@ref)). Ported from
matlab/stochastic_solver/stochastic_solvers.m (Dynare 7.2, "exogenous deterministic variables",
algorithm of the Dynare wiki page "varexo_det: Implementation"): with `f0`, `f1`, `fud` the
derivatives of the model with respect to the current variables, the leads of the forward-looking
variables and the deterministic exogenous variables, `gx` the rows of `ghx` of the forward-looking
variables and `M = f0 + [0 f1*gx 0]` (the columns of the state variables),
`ghud[1] = -M \\ fud` and `ghud[k] = -(M \\ f1) * ghud[k-1][forward rows, :]`. There are
`max(1, exo_det_length)` matrices (MATLAB grows the empty cell to one element).
`jacobian` is the Jacobian of the dynamic model at the steady state, `n x (3n + nx + nxd)`.
"""
function set_ghud!(dr::StochSimulDecisionRule, jacobian::AbstractMatrix{Float64}, context::Context)
    model = context.models[1]
    n = model.endogenous_nbr
    nx = model.exogenous_nbr
    nxd = model.exogenous_deterministic_nbr
    size(jacobian, 2) == 3n + nx + nxd ||
        error("set_ghud!: the Jacobian has $(size(jacobian, 2)) columns, $(3n + nx + nxd) expected")
    ov = dr.order_var
    nstatic, npred, nboth, nfwrd = dr.nstatic, dr.npred, dr.nboth, dr.nfwrd
    nsfwrd = nboth + nfwrd
    # MATLAB takes f0 for the variables present at t only (icurr_dr); M is then not square, and
    # MATLAB fails, unless every variable is present at t
    all(>(0), view(model.lead_lag_incidence, model.maximum_endo_lag + 1, :)) ||
        error("varexo_det: every endogenous variable must appear at the current period " *
              "(MATLAB's stochastic_solvers.m fails otherwise)")
    J = Matrix{Float64}(jacobian)
    f1 = J[:, 2n .+ ov[nstatic + npred .+ (1:nsfwrd)]]
    f0 = J[:, n .+ ov]
    fud = J[:, 3n + nx .+ (1:nxd)]
    gx = dr.ghx[nstatic + npred .+ (1:nsfwrd), :]
    M = copy(f0)
    M[:, nstatic .+ (1:dr.nspred)] .+= f1*gx
    F = lu(M)
    M2 = F \ f1
    L = exo_det_length(context)
    ghud = Vector{Matrix{Float64}}(undef, max(1, L))
    ghud[1] = -(F \ fud)
    for k in 2:L
        ghud[k] = -M2*ghud[k - 1][(n - nsfwrd + 1):n, :]
    end
    dr.ghud = ghud
    dr.exo_det_length = L
    return dr
end

"""
    set_g_arrays!(dr, nx)

MATLAB's `oo_.dr.g_0` to `g_3` (manual, "Third-order approximation"): `g_0 = ghs2/2`,
`g_1 = [ghx ghu]` (+ `[ghxss ghuss]/2` at order 3), `g_2` and `g_3` the unfolded derivatives with
respect to `z = [states; shocks]` divided by 2 and 6, stored once per non-decreasing tuple, in
lexicographic order.
"""
function set_g_arrays!(dr::StochSimulDecisionRule, nx::Int)
    order = dr.order
    ns = dr.nspred
    nz = ns + nx
    n = size(dr.ghx, 1)
    dr.g_1 = hcat(dr.ghx, dr.ghu)
    order < 2 && return dr
    dr.g_0 = dr.ghs2 / 2
    # unfolded second derivative in z
    gzz = zeros(n, nz, nz)
    for s1 in 1:ns, s2 in 1:ns
        gzz[:, s1, s2] .= view(dr.ghxx, :, (s1 - 1)*ns + s2)
    end
    for s in 1:ns, j in 1:nx
        gzz[:, s, ns + j] .= view(dr.ghxu, :, (s - 1)*nx + j)
        gzz[:, ns + j, s] .= view(dr.ghxu, :, (s - 1)*nx + j)
    end
    for j1 in 1:nx, j2 in 1:nx
        gzz[:, ns + j1, ns + j2] .= view(dr.ghuu, :, (j1 - 1)*nx + j2)
    end
    dr.g_2 = reduce(hcat, [gzz[:, i1, i2] / 2 for i1 in 1:nz for i2 in i1:nz])
    order < 3 && return dr
    dr.g_1 .+= hcat(dr.ghxss, dr.ghuss) ./ 2
    gzzz = zeros(n, nz, nz, nz)
    # z index of the k-th element of each Kronecker product
    for s1 in 1:ns, s2 in 1:ns, s3 in 1:ns
        gzzz[:, s1, s2, s3] .= view(dr.ghxxx, :, ((s1 - 1)*ns + s2 - 1)*ns + s3)
    end
    for s1 in 1:ns, s2 in 1:ns, j in 1:nx
        v = view(dr.ghxxu, :, ((s1 - 1)*ns + s2 - 1)*nx + j)
        for (a, b, c) in ((s1, s2, ns + j), (s1, ns + j, s2), (ns + j, s1, s2))
            gzzz[:, a, b, c] .= v
        end
    end
    for s in 1:ns, j1 in 1:nx, j2 in 1:nx
        v = view(dr.ghxuu, :, ((s - 1)*nx + j1 - 1)*nx + j2)
        for (a, b, c) in ((s, ns + j1, ns + j2), (ns + j1, s, ns + j2), (ns + j1, ns + j2, s))
            gzzz[:, a, b, c] .= v
        end
    end
    for j1 in 1:nx, j2 in 1:nx, j3 in 1:nx
        gzzz[:, ns + j1, ns + j2, ns + j3] .= view(dr.ghuuu, :, ((j1 - 1)*nx + j2 - 1)*nx + j3)
    end
    dr.g_3 = reduce(hcat, [gzzz[:, i1, i2, i3] / 6 for i1 in 1:nz for i2 in i1:nz for i3 in i2:nz])
    return dr
end

#############################################################################################
# Options and variables
#############################################################################################

# a copy of options with some fields changed
function stoch_simul_options(options::StochSimulOptions; kw...)
    d = Dict{Symbol, Any}(f => getfield(options, f) for f in fieldnames(StochSimulOptions))
    for (k, v) in kw
        d[k] = v
    end
    return StochSimulOptions(; d...)
end

# options parsed by StochSimulOptions whose computation is not ported yet
function check_stoch_simul_options(options::StochSimulOptions)
    options.order < 1 && error("stoch_simul: the order of the Taylor approximation cannot be 0")
    options.order > 3 && error("stoch_simul: order = $(options.order) is not supported yet (orders 1, 2 and 3 only)")
    # k_order_pert.m (Dynare 7.2): MATLAB solves order 3, and order 2 with k_order_solver, with the
    # k-order solver, which rejects dr = cycle_reduction
    options.dr_algo == "CR" && (options.k_order_solver || options.order >= 3) &&
        error("Option dr=cycle_reduction is not compatible with k_order_solver")
    (options.hp_filter > 0) + (options.one_sided_hp_filter > 0) + options.bandpass_filter > 1 &&
        error("stoch_simul: you cannot use more than one filter at the same time")
    any(<=(0), options.conditional_variance_decomposition) &&
        error("stoch_simul: conditional variance decomposition: all periods must be strictly positive")
    return nothing
end

"""
    stoch_simul_var_list(context, options) -> (ivar, names)

The variables of the results (MATLAB's `var_list`): those after the command, or all non-auxiliary
endogenous variables, in declaration order; duplicates removed (MATLAB's `varlist_indices`).
"""
function stoch_simul_var_list(context::Context, options::StochSimulOptions)
    endogenous = get_endogenous(context.symboltable)
    model = context.models[1]
    if isempty(options.var_list)
        ivar = collect(1:model.original_endogenous_nbr)
    else
        ivar = Int[]
        for v in options.var_list
            i = findfirst(==(v), endogenous)
            i === nothing && error("stoch_simul: $v is not an endogenous variable")
            i in ivar || push!(ivar, i)
        end
    end
    return ivar, String.(endogenous[ivar])
end

"""
    lower_cholesky_covariance(Σ) -> cs

Lower Cholesky factor of the covariance matrix of the shocks; shocks with zero variance get a zero
row and column (MATLAB's get_lower_cholesky_covariance.m, with 1e-14 added to the diagonal only
when the factorization fails).
"""
function lower_cholesky_covariance(Σ::AbstractMatrix{Float64}; add_tiny_number = 1e-14)
    nx = size(Σ, 1)
    cs = zeros(nx, nx)
    nz = findall(!iszero, sqrt.(diag(Σ)))
    S = Symmetric(Σ[nz, nz])
    F = cholesky(S; check = false)
    if !issuccess(F)
        @info "Non-positive definite covariance matrix encountered. Using add_tiny_number_to_cholesky one the diagonal."
        F = cholesky(Symmetric(Σ[nz, nz] + add_tiny_number*I))
    end
    cs[nz, nz] .= F.L
    return cs
end

#############################################################################################
# Simulation of the decision rule (simult_.m)
#############################################################################################

"""
    simult_!(Y, y0, dr, ex, order, pruning) -> Y

Simulates the decision rule `dr` (MATLAB's `simult_.m`): `Y` (endogenous variables in declaration
order x `size(ex, 1) + 1` periods) gets `y0` in its first column and the simulated values after it;
`ex` holds the shocks, one row per period (after the Cholesky factor, as MATLAB's `oo_.exo_simul`).
Order 1; order 2 with and without pruning; order 3 with pruning (the recursion of `simult_.m`,
Andreasen et al.) and without pruning (the full third-order polynomial, as MATLAB's
`k_order_simul`: `y = ys + g_0 + g_1 z + g_2 (z⊗z) + g_3 (z⊗z⊗z)`, `z = [y_{t-1} - ys (states); u_t]`).
"""
function simult_!(Y::AbstractMatrix{Float64}, y0::AbstractVector{Float64},
                  dr::StochSimulDecisionRule, ex::AbstractMatrix{Float64}, order::Int, pruning::Bool)
    T = size(ex, 1)
    nx = size(ex, 2)
    n = length(y0)
    @assert size(Y) == (n, T + 1)
    order > dr.order && error("simult_: order $order is larger than the order of the decision rule ($(dr.order))")
    ov = dr.order_var
    sv = dr.state_var
    ns = dr.nspred
    srows = dr.nstatic .+ (1:ns)
    ys = dr.ys
    ysv = ys[ov]
    yss = ys[sv]
    Y[:, 1] .= y0
    u = zeros(nx)
    yhat = zeros(ns)
    out = zeros(n)
    if order == 1
        for t in 1:T
            @inbounds for i in 1:ns
                yhat[i] = Y[sv[i], t] - yss[i]
            end
            @inbounds for j in 1:nx
                u[j] = ex[t, j]
            end
            mul!(out, dr.ghx, yhat)
            mul!(out, dr.ghu, u, 1.0, 1.0)
            @inbounds for i in 1:n
                Y[ov[i], t + 1] = ysv[i] + out[i]
            end
        end
    elseif order == 2 || (order == 3 && !pruning)
        xx = zeros(ns*ns)
        uu = zeros(nx*nx)
        xu = zeros(ns*nx)
        if order == 3
            xxx = zeros(ns^3)
            xxu = zeros(ns*ns*nx)
            xuu = zeros(ns*nx*nx)
            uuu = zeros(nx^3)
            ghx = dr.ghx .+ dr.ghxss ./ 2
            ghu = dr.ghu .+ dr.ghuss ./ 2
        else
            ghx = dr.ghx
            ghu = dr.ghu
        end
        # order 3: in deviations from the steady state, so that the rounding of the levels doesn't enter the states (the results of MATLAB's MEX file k_order_simul are met to 1e-16 in this way);
        # order 2: in levels, as simult_.m
        constant = order == 3 ? dr.ghs2 ./ 2 : ysv .+ dr.ghs2 ./ 2
        yhat1 = zeros(ns)   # first-order part of the states (pruning)
        y1 = zeros(n)
        @inbounds for i in 1:ns
            yhat1[i] = y0[sv[i]] - yss[i]
        end
        for t in 1:T
            @inbounds for i in 1:ns
                yhat[i] = order == 3 && t > 1 ? out[srows[i]] : Y[sv[i], t] - yss[i]
            end
            @inbounds for j in 1:nx
                u[j] = ex[t, j]
            end
            x2 = (pruning && order == 2) ? yhat1 : yhat
            kron!(xx, x2, x2)
            kron!(uu, u, u)
            kron!(xu, x2, u)
            copyto!(out, constant)
            mul!(out, ghx, yhat, 1.0, 1.0)
            mul!(out, ghu, u, 1.0, 1.0)
            mul!(out, dr.ghxx, xx, 0.5, 1.0)
            mul!(out, dr.ghuu, uu, 0.5, 1.0)
            mul!(out, dr.ghxu, xu, 1.0, 1.0)
            if order == 3
                kron!(xxx, xx, yhat)
                kron!(xxu, xx, u)
                kron!(xuu, xu, u)
                kron!(uuu, uu, u)
                mul!(out, dr.ghxxx, xxx, 1/6, 1.0)
                mul!(out, dr.ghxxu, xxu, 0.5, 1.0)
                mul!(out, dr.ghxuu, xuu, 0.5, 1.0)
                mul!(out, dr.ghuuu, uuu, 1/6, 1.0)
            end
            @inbounds for i in 1:n
                Y[ov[i], t + 1] = order == 3 ? ysv[i] + out[i] : out[i]
            end
            if pruning && order == 2
                mul!(y1, dr.ghx, yhat1)
                mul!(y1, dr.ghu, u, 1.0, 1.0)
                @inbounds for i in 1:ns
                    yhat1[i] = y1[srows[i]]
                end
            end
        end
    else # order 3 with pruning
        yhat1 = zeros(ns)
        yhat2 = zeros(ns)
        yhat3 = zeros(ns)
        y1 = zeros(n)
        y2 = zeros(n)
        y3 = zeros(n)
        @inbounds for i in 1:ns
            yhat1[i] = y0[sv[i]] - yss[i]
        end
        xx = zeros(ns*ns)
        x12 = zeros(ns*ns)
        uu = zeros(nx*nx)
        xu = zeros(ns*nx)
        x2u = zeros(ns*nx)
        xxx = zeros(ns^3)
        xxu = zeros(ns*ns*nx)
        xuu = zeros(ns*nx*nx)
        uuu = zeros(nx^3)
        for t in 1:T
            @inbounds for j in 1:nx
                u[j] = ex[t, j]
            end
            kron!(xx, yhat1, yhat1)
            kron!(uu, u, u)
            kron!(xu, yhat1, u)
            kron!(x12, yhat1, yhat2)
            kron!(x2u, yhat2, u)
            kron!(xxx, xx, yhat1)
            kron!(uuu, uu, u)
            kron!(xxu, yhat1, xu)
            kron!(xuu, xu, u)
            # yhat3 = ghx*yhat3 + gyy12 + gy2u + 1/6*(gyyy + guuu + 3*(gyyu + gyuu + ghxss*yhat1 + ghuss*u))
            mul!(y3, dr.ghx, yhat3)
            mul!(y3, dr.ghxx, x12, 1.0, 1.0)
            mul!(y3, dr.ghxu, x2u, 1.0, 1.0)
            mul!(y3, dr.ghxxx, xxx, 1/6, 1.0)
            mul!(y3, dr.ghuuu, uuu, 1/6, 1.0)
            mul!(y3, dr.ghxxu, xxu, 0.5, 1.0)
            mul!(y3, dr.ghxuu, xuu, 0.5, 1.0)
            mul!(y3, dr.ghxss, yhat1, 0.5, 1.0)
            mul!(y3, dr.ghuss, u, 0.5, 1.0)
            # yhat2 = ghx*yhat2 + 1/2*(gyy + guu + 2*gyu + ghs2)
            mul!(y2, dr.ghx, yhat2)
            mul!(y2, dr.ghxx, xx, 0.5, 1.0)
            mul!(y2, dr.ghuu, uu, 0.5, 1.0)
            mul!(y2, dr.ghxu, xu, 1.0, 1.0)
            y2 .+= dr.ghs2 ./ 2
            # yhat1 = ghx*yhat1 + ghu*u
            mul!(y1, dr.ghx, yhat1)
            mul!(y1, dr.ghu, u, 1.0, 1.0)
            @inbounds for i in 1:n
                Y[ov[i], t + 1] = ysv[i] + y1[i] + y2[i] + y3[i]
            end
            @inbounds for i in 1:ns
                yhat1[i] = y1[srows[i]]
                yhat2[i] = y2[srows[i]]
                yhat3[i] = y3[srows[i]]
            end
        end
    end
    return Y
end

simult_(y0::AbstractVector{Float64}, dr::StochSimulDecisionRule, ex::AbstractMatrix{Float64};
        order::Int = dr.order, pruning::Bool = false) =
    simult_!(Matrix{Float64}(undef, length(y0), size(ex, 1) + 1), y0, dr, ex, order, pruning)

"""
    draw_shocks(Σ, periods; rng = Random.default_rng()) -> ex

`periods x nx` normal shocks with covariance `Σ`, formed as MATLAB's simult.m:
`randn(periods, nxs)*chol(Σ[i, i])` for the shocks `i` with a non-zero variance, zero otherwise.
"""
function draw_shocks(Σ::AbstractMatrix{Float64}, periods::Int; rng = Random.default_rng())
    nx = size(Σ, 1)
    ex = zeros(periods, nx)
    i_exo_var = findall(!iszero, diag(Σ))
    isempty(i_exo_var) && return ex
    chol_S = cholesky(Symmetric(Σ[i_exo_var, i_exo_var])).U
    ex[:, i_exo_var] .= randn(rng, periods, length(i_exo_var)) * chol_S
    return ex
end

#############################################################################################
# stoch_simul
#############################################################################################

"""
    stoch_simul_core!(context, ws, options; exo_simul = nothing, irf_draws = nothing)

The `stoch_simul` command (ported from matlab/stochastic_solver/stoch_simul.m, Dynare 7.2).
Keywords, to replay MATLAB's random numbers:
- `exo_simul`: the shocks of the simulation (`periods x nx`, after the Cholesky factor, as
  MATLAB's `oo_.exo_simul`), instead of Dynare.jl's own draws;
- `irf_draws`: a function `(shock index, replication) -> (irf + drop) x nx` matrix of shocks
  (after the Cholesky factor, as the argument `ex1` of MATLAB's irf.m) for the IRFs at order >= 2;
- `decision_rule`: a `StochSimulDecisionRule` to use instead of solving the model (the steady state
  and the first-order solution are still computed); its order must be `options.order`.
"""
function stoch_simul_core!(context::Context, ws::DynamicWs, options::StochSimulOptions;
                           exo_simul = nothing, irf_draws = nothing, decision_rule = nothing)
    ensure_model_functions!(context)
    model = context.models[1]
    results = context.results.model_results[1]
    work = context.work
    check_stoch_simul_options(options)
    model.exogenous_nbr == 0 &&
        error("stoch_simul: does not support having no varexo in the model. As a workaround you could define a dummy exogenous variable.")
    # MATLAB's check_model.m (stoch_simul.m, before the solution): the covariance matrices of the shocks
    # and of the measurement errors (test/parity/covariance_checks)
    check_model(context)
    if model.exogenous_deterministic_nbr > 0
        # order 3, and order 2 with k_order_solver: MATLAB Dynare 7.2's k_order_perturbation MEX fails
        # on models with varexo_det ("Index exceeds the number of array elements", then print_info's
        # error 9; test/parity/varexo_det_order2, pydynare's DYNARE_BUGS.md #959)
        (options.order >= 3 || options.k_order_solver) &&
            error("k_order_pert was unable to compute the solution (MATLAB Dynare 7.2's k_order_perturbation " *
                  "fails on models with varexo_det at order $(options.order)" *
                  (options.k_order_solver && options.order < 3 ? " with k_order_solver" : "") * ")")
        # stochastic_solvers.m (Dynare 7.2)
        model.maximum_endo_lag == 0 && error("var_exo_det not implemented for purely forward models")
        model.maximum_endo_lead == 0 && error("var_exo_det not implemented for purely backwards models")
    end
    css_ws = ComputeStochSimulWs(context)
    if is_discretionary_policy(context)
        # stoch_simul.m, options_.discretionary_policy (src/discretionary_policy.jl)
        decision_rule === nothing || error("stoch_simul: the keyword decision_rule can't be used with discretionary_policy")
        options_order = options.order
        if options.order > 1
            # MATLAB's own test of the order there can't fail: it goes on and stops later without ghxx
            hessian_eq_zero(model) || error("discretionary_policy: only linear-quadratic problems can be solved")
            @warn "stoch_simul: using order = 1 because Hessian is equal to zero"
            options = stoch_simul_options(options; order = 1)
        end
        dr = discretionary_policy_solution!(context, ws, options)
        order = 1
    elseif decision_rule === nothing
        korder_check_order(options.order)
        compute_stoch_simul!(context, ws, css_ws, work.params, options; variance_decomposition = true)
        order = options.order
        options_order = options.order
        if order > 1 && length(results.solution_derivatives) < 2
            # MATLAB: options_.order = 1 when M_.hessian_eq_zero
            @warn "stoch_simul: using order = 1 because Hessian is equal to zero"
            order = 1
            options = stoch_simul_options(options; order = 1)
        end
        G = order == 1 ? [results.linearrationalexpectations.g1] : results.solution_derivatives
        dr = StochSimulDecisionRule(model, G, order, copy(results.trends.endogenous_steady_state))
    else
        # a given decision rule (in MATLAB's layout) instead of the solver's: steady state and
        # first-order solution only (used by the parity tests to test the code downstream of the
        # solver at the orders the solver can't reach yet)
        compute_stoch_simul!(context, ws, css_ws, work.params, stoch_simul_options(options; order = 1);
                             variance_decomposition = true)
        dr = decision_rule
        order = options_order = dr.order
        options.order == order || error("stoch_simul: the decision rule is of order $order, the options ask for order $(options.order)")
    end
    # the derivatives with respect to the deterministic exogenous variables (MATLAB computes them
    # before its loglinear transformation, which leaves them in levels: loglinear isn't ported here)
    if model.exogenous_deterministic_nbr > 0
        options.loglinear && error("stoch_simul: loglinear with varexo_det is not supported by Dynare.jl yet")
        set_ghud!(dr, ws.derivatives[1], context)
        # order 2: ghxud, ghuud, ghudud (none after the zero-Hessian fallback to order 1, as MATLAB)
        order == 2 && set_ghud_order2!(dr, ws.derivatives[1], context)
    end
    options.loglinear && loglinear_decision_rule!(dr, model)
    # for evaluate_planner_objective (src/optimal_policy.jl)
    context.workspaces[:stoch_simul_state] = StochSimulState(options, copy(results.trends.exogenous_steady_state))
    ss = results.stoch_simul
    ss.order = order
    ss.options_order = options_order
    ss.pruning = options.pruning
    ss.dr = dr
    ss.spectral_density_freqs = Float64[]
    ss.spectral_density = zeros(0, 0)
    ss.theoretical_moments = StochSimulMoments()
    ss.simulated_moments = StochSimulMoments()
    ss.exo_simul = zeros(0, 0)
    ss.endo_simul = zeros(0, 0)
    ivar, var_names = stoch_simul_var_list(context, options)
    if options.display
        options.nomodelsummary || display_model_summary(context, dr)
        if !options.nofunctions
            if order == 1
                display_solution_function(results.linearrationalexpectations.g1,
                                          get_endogenous_longname(context.symboltable),
                                          get_exogenous_longname(context.symboltable), model)
            elseif order == 2
                display_decision_rule2(context, dr)
            end
        end
    end
    # periods <= drop: MATLAB (stoch_simul.m) prints this message and leaves stoch_simul (no
    # simulation, no moments, no IRFs). Deliberate difference: Dynare.jl prints the message, keeps the
    # simulation and the IRFs and computes no simulated moments (Dynare.jl models use the simulation
    # afterwards, e.g. test/models/example3report: periods = 100 with the default drop = 100)
    too_short = options.periods > 0 && options.periods <= options.drop
    if too_short
        println("\nSTOCH_SIMUL error: The horizon of simulation is shorter than the number of observations to be dropped.")
        println("STOCH_SIMUL error: Either increase options_.periods or decrease options_.drop.")
        println("(Dynare.jl keeps the simulation but computes no simulated moments)")
    end
    if options.periods > 0
        stoch_simul_simulation!(context, options, dr, exo_simul)
    end
    if !options.nomoments
        if options.periods == 0
            options.one_sided_hp_filter > 0 &&
                error("stoch_simul: theoretical moments incompatible with one-sided HP filter. Use simulated moments instead")
            order > 1 && (options.hp_filter > 0 || options.bandpass_filter) &&
                error("stoch_simul: theoretical filtered moments are not implemented above 1st order (as MATLAB Dynare): use simulated moments")
            if order == 1 || (order == 2 && !options.pruning)
                ss.theoretical_moments = theoretical_moments(context, dr, ivar, var_names, options)
                options.display && display_moments(ss.theoretical_moments, context, options, false)
            elseif options.pruning
                ss.theoretical_moments = pruned_theoretical_moments(context, dr, ivar, var_names, options)
                options.display && display_moments(ss.theoretical_moments, context, options, false)
            elseif options.display
                println("\nstoch_simul: order = 3 without pruning: no theoretical moments (as MATLAB Dynare)")
            end
        elseif !too_short
            ss.simulated_moments = simulated_moments(context, dr, ivar, var_names, options)
            options.display && display_moments(ss.simulated_moments, context, options, true)
        end
    end
    if options.irf > 0
        compute_irfs!(context, dr, ivar, options; irf_draws = irf_draws)
        if !options.nograph
            path = "$(context.modfileinfo.modfilepath)/graphs/"
            mkpath(path)
            plot_irfs(results.irfs, model, context.symboltable, "$(path)/irfs";
                      shocks = irf_shock_keys(context, options), threshold = options.irf_plot_threshold,
                      formats = options.graph_format, nodisplay = options.nodisplay)
        end
    end
    if options.spectral_density
        if order > 1
            println("UnivariateSpectralDensity :: I Cannot compute the theoretical spectral density with " *
                    "a second order approximation of the DSGE model! Please set order = 1. I abort")
        else
            ss.spectral_density_freqs, ss.spectral_density = spectral_density(dr, model.Sigma_e, ivar, options)
        end
    end
    return nothing
end

function stoch_simul_simulation!(context::Context, options::StochSimulOptions,
                                 dr::StochSimulDecisionRule, exo_simul)
    model = context.models[1]
    results = context.results.model_results[1]
    work = context.work
    modfileinfo = context.modfileinfo
    periods = options.periods
    steadystate = results.trends.endogenous_steady_state
    linear_trend = results.trends.endogenous_linear_trend
    y0 = copy(steadystate)
    if modfileinfo.has_histval
        # the endogenous columns of the last row (the exogenous ones follow them)
        for i in 1:model.endogenous_nbr
            ismissing(work.histval[end, i]) || (y0[i] = work.histval[end, i])
        end
        options.loglinear && (y0 = log.(y0))
    elseif work.model_has_trend[1]
        y0 = steadystate - linear_trend
    elseif options.loglinear
        y0 = copy(dr.ys)   # log(ys)
    end
    if exo_simul === nothing
        ex = draw_shocks(model.Sigma_e, periods)
    else
        size(exo_simul) == (periods, model.exogenous_nbr) ||
            error("stoch_simul: exo_simul must be periods x exogenous_nbr = ($periods, $(model.exogenous_nbr))")
        ex = Matrix{Float64}(exo_simul)
    end
    Y = simult_(y0, dr, ex; order = dr.order, pruning = options.pruning)
    ss = results.stoch_simul
    ss.exo_simul = ex
    ss.endo_simul = Y[:, 2:end]
    simulresults = copy(transpose(Y))
    if work.model_has_trend[1]
        simulresults .+= collect(0:periods) * transpose(linear_trend)
    end
    first_period = ExtendedDates.Undated(options.first_period)
    endogenous_names = [Symbol(n) for n in get_endogenous_longname(context.symboltable)]
    tdf = AxisArrayTable(simulresults, first_period .+ (0:periods), endogenous_names)
    push!(results.simulations, Simulation(first_period, first_period + periods - 1, "", "stoch_simul", tdf))
    return Y
end

#############################################################################################
# Impulse response functions (stoch_simul.m, irf.m)
#############################################################################################

# the keys of results.irfs: the long names, or the names when the long names are not unique
function irf_names(context::Context)
    model = context.models[1]
    endogenous_names = [Symbol(n) for n in get_endogenous_longname(context.symboltable)]
    exogenous_names = [Symbol(n) for n in get_exogenous_longname(context.symboltable)]
    # long names need not be unique (Smets-Wouters 2007: pinf and pinfobs are both "Inflation"),
    # but the columns of a table and the keys of results.irfs must be: then use the variables' names
    oen = model.original_endogenous_nbr
    allunique(view(endogenous_names, 1:oen)) ||
        (endogenous_names = [Symbol(n) for n in get_endogenous(context.symboltable)])
    allunique(exogenous_names) ||
        (exogenous_names = [Symbol(n) for n in get_exogenous(context.symboltable)])
    return endogenous_names, exogenous_names
end

# the shocks of the IRFs (MATLAB's getIrfShocksIndx.m: unique, sorted)
function irf_shock_indices(context::Context, options::StochSimulOptions)
    exogenous = get_exogenous(context.symboltable)
    isempty(options.irf_shocks) && return collect(1:length(exogenous))
    idx = Int[]
    for s in options.irf_shocks
        i = findfirst(==(s), exogenous)
        i === nothing && error("stoch_simul: irf_shocks: $s is not an exogenous variable")
        push!(idx, i)
    end
    return sort(unique(idx))
end

function irf_shock_keys(context::Context, options::StochSimulOptions)
    cs = lower_cholesky_covariance(context.models[1].Sigma_e)
    _, exogenous_names = irf_names(context)
    return [exogenous_names[i] for i in irf_shock_indices(context, options) if cs[i, i] > 5e-7]
end

"""
    irf(dr, e1, long, drop, replic, order, pruning; draws = nothing, Σ) -> y

MATLAB's irf.m: the response (endogenous variables in declaration order x `long` periods) to the
shock vector `e1`. Order 1: `simult_` from the steady state with `e1` in the first period, minus
the steady state. Order >= 2 (generalised IRF): the mean over `replic` replications of the
difference between two simulations from the deterministic steady state, with the same random
shocks (`(long + drop) x nx`, `draws(j)` for replication `j`, or drawn as MATLAB with covariance
`Σ`) and `e1` added in period `drop + 1`; periods `drop + 1` to `drop + long` are kept.
"""
function irf(dr::StochSimulDecisionRule, e1::AbstractVector{Float64}, long::Int, drop::Int,
             replic::Int, order::Int, pruning::Bool; draws = nothing, Σ = nothing)
    n = length(dr.ys)
    nx = length(e1)
    if order == 1
        ex2 = zeros(long, nx)
        ex2[1, :] .= e1
        Y = simult_(dr.ys, dr, ex2; order = 1)
        return Y[:, 2:end] .- dr.ys
    end
    y = zeros(n, long)
    T = long + drop
    Y1 = Matrix{Float64}(undef, n, T + 1)
    Y2 = similar(Y1)
    ex2 = zeros(T, nx)
    for j in 1:replic
        ex1 = draws === nothing ? draw_shocks(Σ, T) : draws(j)
        size(ex1) == (T, nx) || error("irf: the draws of replication $j must be $(T) x $(nx)")
        copyto!(ex2, ex1)
        @views ex2[drop + 1, :] .+= e1
        simult_!(Y1, dr.ys, dr, ex1, order, pruning)
        simult_!(Y2, dr.ys, dr, ex2, order, pruning)
        @views y .+= Y2[:, drop + 2:end] .- Y1[:, drop + 2:end]
    end
    y ./= replic
    return y
end

"""
    compute_irfs!(context, dr, ivar, options; irf_draws = nothing)

The IRFs of `stoch_simul` (stoch_simul.m): for each shock `i` of `irf_shocks` with
`cs[i, i] > 5e-7` (`cs`: lower Cholesky factor of `Sigma_e`), the response to column `i` of `cs`
(order 1, multiplied by `100/cs[i, i]` with `relative_irf`) or to `cs[:, i]/cs[i, i]/100`
(order >= 2 with `relative_irf`). Stored in `results.irfs[shock]`: a table of `irf` periods x the
variables of `var_list`.
"""
function compute_irfs!(context::Context, dr::StochSimulDecisionRule, ivar::Vector{Int},
                       options::StochSimulOptions; irf_draws = nothing)
    model = context.models[1]
    results = context.results.model_results[1]
    Σ = model.Sigma_e
    cs = lower_cholesky_covariance(Σ)
    endogenous_names, exogenous_names = irf_names(context)
    order = dr.order
    for i in irf_shock_indices(context, options)
        cs[i, i] > 5e-7 || continue
        e1 = (order > 1 && options.relative_irf) ? cs[:, i] ./ cs[i, i] ./ 100 : cs[:, i]
        draws = irf_draws === nothing ? nothing : (j -> irf_draws(i, j))
        y = irf(dr, e1, options.irf, options.drop, order == 1 ? 1 : options.replic, order,
                options.pruning; draws = draws, Σ = Σ)
        if options.relative_irf && order == 1
            y .*= 100/cs[i, i]
        end
        if options.display && order > 1 && !options.pruning && any(isnan, y)
            println("\nstoch_simul:: The simulations conducted for generating IRFs to $(get_exogenous(context.symboltable)[i]) were explosive.")
        end
        tdf = AxisArrayTable(copy(transpose(y[ivar, :])), Undated(1):Undated(options.irf), endogenous_names[ivar])
        results.irfs[exogenous_names[i]] = tdf
    end
    return results.irfs
end

#############################################################################################
# Theoretical moments at order 1 and at order 2 without pruning (th_autocovariances.m,
# disp_th_moments.m, compute_variance_decomposition.m, conditional_variance_decomposition.m)
#############################################################################################

# MATLAB's options_.schur_vec_tol (default_option_values.m; not an option of stoch_simul)
const SCHUR_VEC_TOL = 1e-11

"""
    lyapunov_symmetric_unit_roots(A, B; qz_criterium = 1 + 1e-6) -> (X, u)

MATLAB Dynare 7.2's `[x, u] = lyapunov_symm(A, B, ..., qz_criterium, lyapunov_complex_threshold, [])`
(matlab/matrix_solver/lyapunov_symm.m, Bartels-Stewart): `X = A X A' + B` solved on the stationary part
of `A` (the eigenvalues of modulus above `2 - qz_criterium` are unit roots and are dropped) and `u`,
the Schur vectors of the unit roots (`n x 0` when there are none; MATLAB's scalar case `B/(1 - A^2)`
has no unit-root test). Through LinearRationalExpectations' `lyapunov_symm!`.
"""
function lyapunov_symmetric_unit_roots(A::AbstractMatrix{Float64}, B::AbstractMatrix{Float64};
                                       qz_criterium::Float64 = 1 + 1e-6)
    n = size(A, 1)
    n == 0 && return zeros(0, 0), zeros(0, 0)
    X = zeros(n, n)
    ws = LRE.LyapdWs(n)
    k = LRE.lyapunov_symm!(X, Matrix(A), Matrix(B), ws; unit_root_threshold = 2 - qz_criterium,
                           complex_threshold = 1e-15)   # options_.lyapunov_complex_threshold
    return (X + X') / 2, Matrix(LRE.unit_root_schur_vectors(ws, k))
end

"""
    matlab_mldivide(M, b)

`M \\ b`, and for an exactly singular `M` what MATLAB's backslash returns instead of an error: a
triangular solve (MATLAB tests for a triangular `M` first) or an LU solve without the singularity check,
which give `Inf` or `NaN` (MATLAB also warns "Matrix is singular to working precision"). Reached by the
order-2 mean of th_autocovariances.m for a model with a unit root, `(I - ghx(states, :)) \\ Ex`.
"""
function matlab_mldivide(M::AbstractMatrix{Float64}, b::AbstractVector{Float64})
    try
        return M \ b
    catch e
        # a singular triangular matrix raises LAPACKException (trtrs, info > 0) under Julia 1.10 and
        # SingularException from Julia 1.11 on
        (e isa LinearAlgebra.SingularException ||
         (e isa LinearAlgebra.LAPACKException && e.info > 0)) || rethrow()
        @warn "Matrix is singular to working precision."
        x = Vector{Float64}(copy(b))
        F = Matrix{Float64}(M)
        if istriu(F)
            return LinearAlgebra.BLAS.trsv!('U', 'N', 'N', F, x)
        elseif istril(F)
            return LinearAlgebra.BLAS.trsv!('L', 'N', 'N', F, x)
        end
        L = lu!(F; check = false)
        return LinearAlgebra.LAPACK.getrs!('N', L.factors, L.ipiv, x)
    end
end

# solves X = A X A' + B on the stationary part of A (MATLAB's lyapunov_symm, first output)
lyapunov_symmetric(A::AbstractMatrix{Float64}, B::AbstractMatrix{Float64}; qz_criterium::Float64 = 1 + 1e-6) =
    first(lyapunov_symmetric_unit_roots(A, B; qz_criterium = qz_criterium))

function theoretical_moments(context::Context, dr::StochSimulDecisionRule, ivar::Vector{Int},
                             var_names::Vector{String}, options::StochSimulOptions)
    model = context.models[1]
    results = context.results.model_results[1]
    L = results.linearrationalexpectations
    Σ = model.Sigma_e
    nx = model.exogenous_nbr
    nvar = length(ivar)
    nar = options.nar
    order = dr.order
    mom = StochSimulMoments(var_list = var_names)
    ns = dr.nspred
    srows = dr.nstatic .+ (1:ns)
    A = dr.ghx[srows, :]
    ghu_s = dr.ghu[srows, :]
    qz_criterium = options.LRE_options.generalized_schur.criterium
    filtered = options.hp_filter > 0 || options.bandpass_filter
    # filtered moments: every variable is treated as stationary (th_autocovariances.m)
    stationary = fill(true, nvar)
    Vs = zeros(ns, ns)
    if !filtered
        # th_autocovariances.m: a variable is nonstationary when it loads on a Schur vector of a unit
        # root of the states' transition matrix (abs(ghx*u) >= options_.schur_vec_tol)
        Vs, U1 = lyapunov_symmetric_unit_roots(A, ghu_s*Σ*ghu_s'; qz_criterium = qz_criterium)
        if size(U1, 2) > 0
            x = abs.(dr.ghx*U1)
            stationary = [all(x[dr.inv_order_var[i], :] .< SCHUR_VEC_TOL) for i in ivar]
        end
    end
    sidx = findall(stationary)
    isv = dr.inv_order_var[ivar[sidx]]
    aa = dr.ghx[isv, :]
    bb = dr.ghu[isv, :]
    # variance
    v = fill(NaN, nvar, nvar)
    if filtered
        filtered_theoretical_moments!(mom, dr, Σ, ivar, options)
        v = mom.var
    else
        v[sidx, sidx] .= aa*Vs*aa' + bb*Σ*bb'
        v[abs.(v) .< 1e-12] .= 0
    end
    # mean
    m = dr.ys[ivar]
    m[setdiff(1:nvar, sidx)] .= NaN
    if order == 2
        gamma = fill(NaN, nvar)
        if ns > 0
            Ex = (dr.ghs2[srows] + dr.ghxx[srows, :]*vec(Vs) + dr.ghuu[srows, :]*vec(Σ))/2
            Ex = matlab_mldivide(I - dr.ghx[srows, :], Ex)
            gamma[sidx] .= dr.ghx[isv, :]*Ex + (dr.ghs2[isv] + dr.ghxx[isv, :]*vec(Vs) + dr.ghuu[isv, :]*vec(Σ))/2
        else
            gamma[sidx] .= (dr.ghs2[isv] + dr.ghuu[isv, :]*vec(Σ))/2
        end
        mom.mean_correction = gamma
        m .+= gamma
    end
    mom.mean = m
    mom.var = v
    # variance decomposition (disp_th_moments.m: only when a requested variable is stationary)
    if filtered || isempty(sidx)
        # computed by filtered_theoretical_moments!
    elseif !options.nodecomposition && nx > 0
        if nx == 1
            # compute_variance_decomposition.m: ones(size(ghu, 1), 1), one row per endogenous
            # variable whatever the variable list, and 1 for the nonstationary variables too
            vd = ones(size(dr.ghu, 1), 1)
        else
            vd = fill(NaN, nvar, nx)
            cs = lower_cholesky_covariance(Σ)
            b1 = ghu_s*cs
            b2 = dr.ghu[isv, :]*cs
            total = zeros(length(sidx))
            for i in 1:nx
                Vi = lyapunov_symmetric(A, b1[:, i]*b1[:, i]'; qz_criterium = qz_criterium)
                vx2 = diag(aa*Vi*aa' + b2[:, i]*b2[:, i]')
                vd[sidx, i] .= vx2
                total .+= vx2
            end
            vd[sidx, :] ./= total
        end
        mom.variance_decomposition = 100*vd
    end
    # conditional variance decomposition
    if !isempty(options.conditional_variance_decomposition)
        steps = options.conditional_variance_decomposition
        mom.conditional_variance_decomposition = conditional_variance_decomposition(dr, Σ, steps, ivar)
        mom.conditional_variance_decomposition_horizons = copy(steps)
    end
    sd = sqrt.(diag(v))
    i1 = findall(x -> abs(x) > 1e-12, diag(v))
    isempty(i1) && return mom
    isempty(sidx) && return mom
    # correlation
    if !options.nocorr && options.contemporaneous_correlation
        corr = fill(NaN, nvar, nvar)
        corr[i1, i1] .= v[i1, i1] ./ (sd[i1]*sd[i1]')
        mom.contemporaneous_correlation = corr
    end
    # autocorrelation (oo_.autocorr{k}[i, j] = corr(y_i(t), y_j(t-k)))
    if nar > 0 && !filtered
        vxy = A*Vs*aa' + ghu_s*Σ*bb'
        sy = sd[sidx]
        sy = sy*sy'
        mom.autocorr = Matrix{Float64}[]
        for k in 1:nar
            k > 1 && (vxy = A*vxy)
            g = fill(NaN, nvar, nvar)
            g[sidx, sidx] .= (aa*vxy) ./ sy
            push!(mom.autocorr, g)
        end
    end
    return mom
end

"""
    conditional_variance_decomposition(dr, Σ, steps, ivar) -> array (variables x steps x shocks)

MATLAB's conditional_variance_decomposition.m: the share of each (orthogonalised, lower Cholesky)
shock in the variance of the `h`-step ahead forecast error of the first-order solution.
"""
function conditional_variance_decomposition(dr::StochSimulDecisionRule, Σ::AbstractMatrix{Float64},
                                            steps::Vector{Int}, ivar::Vector{Int})
    n = length(dr.ys)
    nx = size(Σ, 1)
    ns = dr.nspred
    srows = dr.nstatic .+ (1:ns)
    nsteps = length(steps)
    B = isdiag(Σ) ? dr.ghu .* sqrt.(diag(Σ))' : dr.ghu*cholesky(Symmetric(Σ)).U'
    CV = zeros(n, nsteps, nx)
    for i in 1:nx
        BB = B[:, i]*B[:, i]'
        V = zeros(n, n)
        m = 1
        for h in 1:maximum(steps)
            V = dr.ghx*V[srows, srows]*dr.ghx' + BB
            if m <= nsteps && h == steps[m]
                CV[dr.order_var, m, i] .= diag(V)
                m += 1
            end
        end
    end
    CV = CV[ivar, :, :]
    S = sum(CV, dims = 3)
    return CV ./ S
end

#############################################################################################
# Moments of the simulated variables (disp_moments.m)
#############################################################################################

function simulated_moments(context::Context, dr::StochSimulDecisionRule, ivar::Vector{Int},
                           var_names::Vector{String}, options::StochSimulOptions)
    model = context.models[1]
    results = context.results.model_results[1]
    ss = results.stoch_simul
    zero_moments_tolerance = 1e-10
    nvar = length(ivar)
    nx = model.exogenous_nbr
    drop = options.drop
    y = copy(transpose(ss.endo_simul[ivar, drop + 1:end]))
    m = vec(mean(y, dims = 1))
    y = filtered_time_series(y, m, options)
    T = size(y, 1)
    s2 = vec(mean(y .* y, dims = 1))
    s = sqrt.(s2)
    mom = StochSimulMoments(var_list = var_names)
    mom.mean = m
    V = y'*y/T
    skew = vec(mean(y .^ 3, dims = 1)) ./ s2 .^ 1.5
    kurt = vec(mean(y .^ 4, dims = 1)) ./ (s2 .* s2) .- 3
    zv = findall(x -> abs(x) < zero_moments_tolerance, s)
    skew[zv] .= NaN
    kurt[zv] .= NaN
    s[zv] .= 0
    s2[zv] .= 0
    V[zv, :] .= 0
    V[:, zv] .= 0
    mom.var = V
    mom.skewness = skew
    mom.kurtosis = kurt
    if !options.nocorr && options.contemporaneous_correlation
        corr = (y'*y/T) ./ (s*s')
        corr[zv, :] .= NaN
        corr[:, zv] .= NaN
        mom.contemporaneous_correlation = corr
    end
    ar = options.nar
    if ar > 0
        mom.autocorr = Matrix{Float64}[]
        sd0 = vec(std(y[ar + 1:end, :], dims = 1))
        for i in 1:ar
            yl = y[ar + 1 - i:end - i, :]
            c = (y[ar + 1:end, :]'*yl) ./ ((T - ar)*sd0*vec(std(yl, dims = 1))')
            c[zv, :] .= NaN
            c[:, zv] .= NaN
            push!(mom.autocorr, c)
        end
    end
    if !options.nodecomposition
        if nx == 1
            mom.variance_decomposition = 100*ones(nvar, 1)
        else
            vd = zeros(nvar, nx)
            y0 = context.modfileinfo.has_histval ?
                (options.loglinear ? log.(ss_histval(context)) : ss_histval(context)) : dr.ys
            i_exo_var = findall(!iszero, diag(model.Sigma_e))
            chol_S = cholesky(Symmetric(model.Sigma_e[i_exo_var, i_exo_var])).U
            shock_mat = zeros(size(ss.exo_simul))
            shock_mat[:, i_exo_var] .= ss.exo_simul[:, i_exo_var] / chol_S
            for k in i_exo_var
                tmp = zeros(size(shock_mat))
                tmp[:, k] .= shock_mat[:, k]
                tmp[:, i_exo_var] .= tmp[:, i_exo_var]*chol_S
                Y1 = simult_(y0, dr, tmp; order = dr.order, pruning = options.pruning)
                y1 = copy(transpose(Y1[ivar, 1 + drop + 1:end]))
                y1 = filtered_time_series(y1, vec(mean(y1, dims = 1)), options)
                vd[:, k] .= vec(var(y1, dims = 1)) ./ s2 .* 100
            end
            vd[zv, :] .= NaN
            mom.variance_decomposition = vd
        end
    end
    return mom
end

function ss_histval(context::Context)
    model = context.models[1]
    y0 = copy(context.results.model_results[1].trends.endogenous_steady_state)
    for i in 1:model.endogenous_nbr
        ismissing(context.work.histval[end, i]) || (y0[i] = context.work.histval[end, i])
    end
    return y0
end

#############################################################################################
# Display
#############################################################################################

function display_model_summary(context::Context, dr::StochSimulDecisionRule)
    model = context.models[1]
    println("\nMODEL SUMMARY\n")
    println("  Number of variables:         $(model.endogenous_nbr)")
    println("  Number of stochastic shocks: $(model.exogenous_nbr)")
    println("  Number of state variables:   $(dr.nspred)")
    println("  Number of jumpers:           $(dr.nboth + dr.nfwrd)")
    println("  Number of static variables:  $(dr.nstatic)")
    exo = get_exogenous(context.symboltable)
    data = Matrix{Any}(undef, length(exo) + 1, length(exo) + 1)
    data[1, 1] = "Variables"
    for i in eachindex(exo)
        data[1, i + 1] = exo[i]
        data[i + 1, 1] = exo[i]
        for j in eachindex(exo)
            data[i + 1, j + 1] = model.Sigma_e[i, j]
        end
    end
    println()
    dynare_table(data, "MATRIX OF COVARIANCE OF EXOGENOUS SHOCKS")
end

function moments_table(title, rowlabels, collabels, values; corner = "VARIABLE")
    data = Matrix{Any}(undef, length(rowlabels) + 1, length(collabels) + 1)
    data[1, 1] = corner
    for (j, c) in enumerate(collabels)
        data[1, j + 1] = c
    end
    for (i, r) in enumerate(rowlabels)
        data[i + 1, 1] = r
        for j in eachindex(collabels)
            data[i + 1, j + 1] = values[i, j]
        end
    end
    println("\n")
    dynare_table(data, title)
end

function display_moments(mom::StochSimulMoments, context::Context, options::StochSimulOptions, simulated::Bool)
    isempty(mom.mean) && return nothing
    names = mom.var_list
    exo = get_exogenous(context.symboltable)
    sd = sqrt.(diag(mom.var))
    approx = options.order == 1 ? "" : (options.pruning ? " (ORDER $(options.order), PRUNING)" : " (ORDER $(options.order))")
    if simulated
        moments_table("MOMENTS OF SIMULATED VARIABLES", names,
                      ["MEAN", "STD. DEV.", "VARIANCE", "SKEWNESS", "KURTOSIS"],
                      hcat(mom.mean, sd, diag(mom.var), mom.skewness, mom.kurtosis))
    else
        moments_table("THEORETICAL MOMENTS$approx", names, ["MEAN", "STD. DEV.", "VARIANCE"],
                      hcat(mom.mean, sd, diag(mom.var)))
    end
    if !isempty(mom.variance_decomposition) && length(exo) > 1
        title = simulated ? "VARIANCE DECOMPOSITION SIMULATING ONE SHOCK AT A TIME (in percent)" :
                            "VARIANCE DECOMPOSITION (in percent)"
        moments_table(title, names, exo, mom.variance_decomposition)
    end
    for (k, h) in enumerate(mom.conditional_variance_decomposition_horizons)
        moments_table("CONDITIONAL VARIANCE DECOMPOSITION (in percent), period $h", names, exo,
                      100*mom.conditional_variance_decomposition[:, k, :])
    end
    if !options.nocorr
        corr = isempty(mom.contemporaneous_correlation) ? mom.var ./ (sd*sd') : mom.contemporaneous_correlation
        moments_table("MATRIX OF CORRELATIONS", names, names, corr; corner = "Variables")
    end
    if !isempty(mom.autocorr)
        moments_table("COEFFICIENTS OF AUTOCORRELATION", names, collect(1:length(mom.autocorr)),
                      reduce(hcat, [diag(a) for a in mom.autocorr]); corner = "Order")
    end
    return nothing
end

#############################################################################################
# Filters of the simulated series (get_filtered_time_series.m, sample_hp_filter.m,
# one_sided_hp_filter.m, dseries' baxter_king_filter_.m)
#############################################################################################

const BANDPASS_K = 12   # MATLAB's options_.bandpass.K (not an option of stoch_simul)

"""
    hp_filter_cycle(y, λ) -> cycle

The cyclical component of the columns of `y` (two-sided Hodrick-Prescott filter, MATLAB's
sample_hp_filter.m).
"""
function hp_filter_cycle(y::AbstractMatrix{Float64}, s::Float64)
    T = size(y, 1)
    D = spdiagm(-2 => fill(s, T - 2), -1 => fill(-4.0*s, T - 1), 0 => fill(1.0 + 6.0*s, T),
                1 => fill(-4.0*s, T - 1), 2 => fill(s, T - 2))
    D[1, 1] = 1.0 + s
    D[T, T] = D[1, 1]
    D[1, 2] = -2.0*s
    D[2, 1] = D[1, 2]
    D[T - 1, T] = D[1, 2]
    D[T, T - 1] = D[1, 2]
    D[2, 2] = 1.0 + 5.0*s
    D[T - 1, T - 1] = D[2, 2]
    return y - D \ Matrix(y)
end

"""
    one_sided_hp_filter_cycle(y, λ) -> cycle

The cyclical component of the columns of `y` from the one-sided HP filter (Kalman filter of the
local linear trend model, MATLAB's one_sided_hp_filter.m with its default initialisation).
"""
function one_sided_hp_filter_cycle(y::AbstractMatrix{Float64}, lambda::Float64)
    T, n = size(y)
    q = 1/lambda
    F = [2.0 -1.0; 1.0 0.0]
    H = [1.0 0.0]
    Q = [q 0.0; 0.0 0.0]
    R = 1.0
    trend = fill(NaN, T, n)
    for k in 1:n
        x = [2*y[1, k] - y[2, k], 3*y[1, k] - 2*y[2, k]]
        P = [1e5 0.0; 0.0 1e5]
        for j in 1:T
            S = (H*P*H')[1] + R
            K = F*P*H' ./ S
            x = F*x + vec(K)*(y[j, k] - (H*x)[1])
            Temp = F - K*H
            P = Temp*P*Temp'
            P = P + Q + K*R*K'
            trend[j, k] = x[2]
        end
    end
    return y - trend
end

"""
    baxter_king_filter(y, high, low, K) -> filtered (T - 2K rows)

Baxter-King band-pass filter of the columns of `y` (dseries' baxter_king_filter_.m).
"""
function baxter_king_filter(y::AbstractMatrix{Float64}, high_frequency, low_frequency, K::Int)
    hf = 2.0*pi/high_frequency
    lf = 2.0*pi/low_frequency
    weights = zeros(K + 1)
    l = collect(1:K)
    weights[2:K + 1] .= (sin.(l*hf) .- sin.(l*lf)) ./ (l*pi)
    weights[1] = (hf - lf)/pi
    sum_of_weights_constraint = low_frequency > 1000 ? 1.0 : 0.0
    sum_of_weights = weights[1] + 2*sum(weights[2:K + 1])
    weights .+= (sum_of_weights_constraint - sum_of_weights)/(2*K + 1)
    w = vcat(reverse(weights[2:K + 1]), weights)
    T = size(y, 1)
    out = zeros(T - 2*K, size(y, 2))
    for t in K + 1:T - K
        out[t - K, :] .= vec(w'*y[t - K:t + K, :])
    end
    return out
end

# MATLAB's get_filtered_time_series.m followed by the removal of the rows that the band-pass filter
# can't compute (disp_moments.m)
function filtered_time_series(y::AbstractMatrix{Float64}, m::AbstractVector{Float64}, options::StochSimulOptions)
    nf = (options.hp_filter > 0) + (options.one_sided_hp_filter > 0) + options.bandpass_filter
    nf > 1 && error("stoch_simul: you cannot use more than one filter at the same time")
    options.hp_filter > 0 && return hp_filter_cycle(y, options.hp_filter)
    options.one_sided_hp_filter > 0 && return one_sided_hp_filter_cycle(y, options.one_sided_hp_filter)
    options.bandpass_filter &&
        return baxter_king_filter(y, options.bandpass_passband[1], options.bandpass_passband[2], BANDPASS_K)
    return y .- m'
end

#############################################################################################
# Theoretical moments of filtered series at order 1 (th_autocovariances.m, Uhlig 2001) and the
# spectral density (UnivariateSpectralDensity.m)
#############################################################################################

function theoretical_filter_gain(freqs::AbstractVector{Float64}, options::StochSimulOptions)
    if options.bandpass_filter
        gain = zeros(length(freqs))
        lowest = options.bandpass_passband[2]
        highest = max(2.0, options.bandpass_passband[1])
        gain[(freqs .>= 2*pi/lowest) .& (freqs .<= 2*pi/highest)] .= 1
        gain[(freqs .<= -2*pi/lowest + 2*pi) .& (freqs .>= -2*pi/highest + 2*pi)] .= 1
        return gain
    elseif options.hp_filter > 0
        λ = options.hp_filter
        return 4*λ*(1 .- cos.(freqs)).^2 ./ (1 .+ 4*λ*(1 .- cos.(freqs)).^2)
    end
    return ones(length(freqs))
end

# the spectral density of the selected variables at frequency ω, times the squared filter gain
function filtered_spectrum(A, ghu_s, aa, bb, S, ω, gain)
    nvar = size(aa, 1)
    gain == 0 && return zeros(ComplexF64, nvar, nvar)
    tneg = exp(-im*ω)
    tpos = exp(im*ω)
    IA = Matrix{Float64}(I, size(A, 1), size(A, 1))
    IE = Matrix{Float64}(I, size(S, 1), size(S, 1))
    f_omega = (1/(2*pi))*(vcat((IA - A*tneg) \ ghu_s, IE)*S*hcat(ghu_s'/(IA - A'*tpos), IE))
    g_omega = hcat(aa*tneg, bb)*f_omega*vcat(aa'*tpos, bb')
    return gain^2*g_omega
end

# real(ifft(X))*(2π) along the first dimension, rows 1:nrows only (MATLAB's imathp_col)
function inverse_dft_rows(X::AbstractMatrix{ComplexF64}, nrows::Int)
    N = size(X, 1)
    out = zeros(nrows, size(X, 2))
    for k in 1:nrows
        w = [exp(2*pi*im*(j - 1)*(k - 1)/N) for j in 1:N]
        out[k, :] .= real.(vec(transpose(w)*X)) ./ N .* (2*pi)
    end
    return out
end

"""
    filtered_theoretical_moments!(mom, dr, Σ, ivar, options)

Variance, autocorrelations and variance decomposition of HP- or band-pass-filtered series at order 1
(MATLAB's th_autocovariances.m, branch "Theoretical filters": inverse Fourier transform of the
filtered spectral density on a grid of `filtered_theoretical_moments_grid` points).
"""
function filtered_theoretical_moments!(mom::StochSimulMoments, dr::StochSimulDecisionRule,
                                       Σ::AbstractMatrix{Float64}, ivar::Vector{Int},
                                       options::StochSimulOptions)
    nvar = length(ivar)
    nx = size(Σ, 1)
    nar = options.nar
    ns = dr.nspred
    srows = dr.nstatic .+ (1:ns)
    A = dr.ghx[srows, :]
    ghu_s = dr.ghu[srows, :]
    isv = dr.inv_order_var[ivar]
    aa = dr.ghx[isv, :]
    bb = dr.ghu[isv, :]
    ngrid = options.filtered_theoretical_moments_grid
    freqs = collect(0:ngrid - 1) .* (2*pi/ngrid)
    gain = theoretical_filter_gain(freqs, options)
    spectra(S) = reduce(vcat, [permutedims(vec(filtered_spectrum(A, ghu_s, aa, bb, S, freqs[ig], gain[ig])))
                               for ig in 1:ngrid])
    imathp = inverse_dft_rows(spectra(Σ), nar + 1)
    v = reshape(imathp[1, :], nvar, nvar)
    mom.var = v
    sy = sqrt.(diag(v))
    sy = sy*sy'
    mom.autocorr = [reshape(imathp[i + 1, :], nvar, nvar) ./ sy for i in 1:nar]
    if !options.nodecomposition && nx > 0
        if nx == 1
            mom.variance_decomposition = 100*ones(nvar, 1)
        else
            cs = lower_cholesky_covariance(Σ)
            vv = diag(reshape(inverse_dft_rows(spectra(cs*cs'), 1)[1, :], nvar, nvar))
            vd = zeros(nvar, nx)
            for i in 1:nx
                Si = cs[:, i]*cs[:, i]'
                vd[:, i] .= abs.(diag(reshape(inverse_dft_rows(spectra(Si), 1)[1, :], nvar, nvar))) ./ vv
            end
            mom.variance_decomposition = 100*vd
        end
    end
    return mom
end

"""
    spectral_density(dr, Σ, ivar, options) -> (freqs, density)

The theoretical spectral density of the variables `ivar` at order 1 (MATLAB's
UnivariateSpectralDensity.m): `filtered_theoretical_moments_grid` frequencies on `[0, π]`, density
variables x frequencies, filtered by `hp_filter` or `bandpass_filter` if given.
"""
function spectral_density(dr::StochSimulDecisionRule, Σ::AbstractMatrix{Float64}, ivar::Vector{Int},
                          options::StochSimulOptions)
    options.one_sided_hp_filter > 0 &&
        error("stoch_simul: spectral density estimate not available with one-sided HP filter")
    ns = dr.nspred
    srows = dr.nstatic .+ (1:ns)
    A = dr.ghx[srows, :]
    ghu_s = dr.ghu[srows, :]
    isv = dr.inv_order_var[ivar]
    aa = dr.ghx[isv, :]
    bb = dr.ghu[isv, :]
    ngrid = options.filtered_theoretical_moments_grid
    freqs = collect(0:ngrid - 1) .* (pi/(ngrid - 1))
    gain = theoretical_filter_gain(freqs, options)
    density = zeros(length(ivar), ngrid)
    for ig in 1:ngrid
        f = filtered_spectrum(A, ghu_s, aa, bb, Σ, freqs[ig], gain[ig])
        density[:, ig] .= real.(diag(f))
    end
    return freqs, density
end

#############################################################################################
# loglinear (stochastic_solvers.m, stoch_simul.m)
#############################################################################################

"""
    loglinear_decision_rule!(dr, model)

The first-order decision rule of the logarithms of the endogenous variables (MATLAB's
stochastic_solvers.m with `loglinear`): `ghx[i, j]*ys[state j]/ys[i]`, `ghu[i, :]/ys[i]`, and
`ys` replaced by `log(ys)` (stoch_simul.m). Only order 1, as MATLAB; auxiliary variables for lagged
exogenous variables (not logged by MATLAB) are not supported.
"""
function loglinear_decision_rule!(dr::StochSimulDecisionRule, model::Model)
    dr.order == 1 || error("stoch_simul: the loglinear option currently only works at order 1 (as MATLAB Dynare)")
    for a in model.auxiliary_variables
        get(a, "type", -1) in (2, 3) &&
            error("stoch_simul: loglinear with auxiliary variables for lagged exogenous variables is not supported yet")
    end
    any(<=(0), dr.ys) &&
        error("stoch_simul: the loglinearization of the model cannot be performed, because the steady state is not strictly positive")
    ys_dr = dr.ys[dr.order_var]
    ys_states = dr.ys[dr.state_var]
    dr.ghx = dr.ghx .* ys_states' ./ ys_dr
    dr.ghu = dr.ghu ./ ys_dr
    dr.ys = log.(dr.ys)
    set_g_arrays!(dr, size(dr.ghu, 2))
    return dr
end

include("stoch_simul_pruned.jl")

"""
    display_decision_rule2(context, dr)

The second-order decision rule (MATLAB's disp_dr.m at order 2): for each non-auxiliary endogenous
variable, the constant correction `ghs2/2`, the coefficients of the states (deviation from the
steady state at t-1) and shocks, and of their products (`ghxx/2`, `ghxu`, `ghuu/2`, each product
once).
"""
function display_decision_rule2(context::Context, dr::StochSimulDecisionRule)
    model = context.models[1]
    endo = get_endogenous(context.symboltable)
    exo = get_exogenous(context.symboltable)
    ns = dr.nspred
    nx = length(exo)
    sn = endo[dr.state_var]
    labels = Any["constant"]
    coefs = Vector{Vector{Float64}}([dr.ghs2 ./ 2])
    for s in 1:ns
        push!(labels, "$(sn[s])(-1)"); push!(coefs, dr.ghx[:, s])
    end
    for j in 1:nx
        push!(labels, "$(exo[j])"); push!(coefs, dr.ghu[:, j])
    end
    for s1 in 1:ns, s2 in s1:ns
        c = dr.ghxx[:, (s1 - 1)*ns + s2]
        push!(labels, "$(sn[s1])(-1),$(sn[s2])(-1)"); push!(coefs, s1 == s2 ? c ./ 2 : c)
    end
    for s in 1:ns, j in 1:nx
        push!(labels, "$(sn[s])(-1),$(exo[j])"); push!(coefs, dr.ghxu[:, (s - 1)*nx + j])
    end
    for j1 in 1:nx, j2 in j1:nx
        c = dr.ghuu[:, (j1 - 1)*nx + j2]
        push!(labels, "$(exo[j1]),$(exo[j2])"); push!(coefs, j1 == j2 ? c ./ 2 : c)
    end
    vars = 1:model.original_endogenous_nbr
    values = [coefs[k][dr.inv_order_var[v]] for k in eachindex(coefs), v in vars]
    moments_table("POLICY AND TRANSITION FUNCTIONS (order 2)", labels, endo[vars], values; corner = "")
end
