# Deterministic exogenous variables (varexo_det) at order 2: the second-order terms of the decision
# rule (ghxud, ghuud, ghudud) and the forecast with them.
#
# Ported from MATLAB Dynare 7.2 (Dynare Team, GPL-3): matlab/stochastic_solver/stochastic_solvers.m
# (block "exogenous deterministic variables", `local_order > 1`) and
# matlab/stochastic_solver/simult_varexo_det.m (local function simulate_varexo_det_order_2). These
# two files are the only ones of Dynare 7.2's matlab/ folder that read ghxud, ghuud and ghudud:
# moments, IRFs and simulations of stoch_simul ignore the deterministic exogenous variables at
# order 2 as at order 1.

"""
    varexo_det_hessian_dr_order(context, dr) -> (g2r, nkk)

The second derivatives of the dynamic model at the steady state (`[ys; ys; ys]`, exogenous
variables `[exo_steady_state; exo_det_steady_state]`) restricted and reordered as MATLAB's
`g2_reordered = g2(:, kk2(kk1, kk1))` of stochastic_solvers.m (Dynare 7.2): the columns are the
pairs of `kk1 = [lagged state variables (DR order); current variables (DR order); leads of the
forward-looking variables (DR order); exogenous; deterministic exogenous]`, `nkk = length(kk1)`;
`g2r` is sparse, `n x nkk^2`, both orders of each pair filled. The current variables are all the
variables (`set_ghud!` checks that each one appears at the current period).
"""
function varexo_det_hessian_dr_order(context::Context, dr::StochSimulDecisionRule)
    ensure_model_functions!(context)
    model = context.models[1]
    results = context.results.model_results[1]
    n = model.endogenous_nbr
    nx = model.exogenous_nbr
    nxd = model.exogenous_deterministic_nbr
    ov = dr.order_var
    nstatic, npred, nspred = dr.nstatic, dr.npred, dr.nspred
    nsfwrd = dr.nboth + dr.nfwrd
    kk1 = vcat(ov[nstatic .+ (1:nspred)], n .+ ov, 2n .+ ov[nstatic + npred .+ (1:nsfwrd)],
               3n .+ (1:(nx + nxd)))
    nkk = length(kk1)
    pos = zeros(Int, 3n + nx + nxd)
    pos[kk1] .= 1:nkk
    isfile(joinpath(context.modfileinfo.modfilepath, "model", "julia", "SparseDynamicG2!.jl")) ||
        error("stoch_simul: order = 2 needs the second derivatives of the model, which the preprocessor didn't write")
    steadystate = results.trends.endogenous_steady_state
    endogenous3 = repeat(steadystate, 3)
    exogenous = exogenous_with_det(context, results.trends.exogenous_steady_state)
    indices2 = model.dynamic_g2_sparse_indices
    values2 = zeros(length(indices2))
    T = zeros(sum(model.dynamic_tmp_nbr[1:min(3, length(model.dynamic_tmp_nbr))]))
    DFunctions.dynamic_derivatives2!(T, values2, endogenous3, exogenous, context.work.params, steadystate)
    rows = Int[]; cols = Int[]; vals = Float64[]
    for (v, (eq, i1, i2)) in zip(values2, indices2)
        p1 = pos[i1]
        p2 = pos[i2]
        # columns outside kk1 (lags of non-state variables, leads of non-forward variables) are
        # structurally zero; MATLAB's selection drops them
        (p1 == 0 || p2 == 0) && continue
        push!(rows, eq); push!(cols, (p2 - 1)*nkk + p1); push!(vals, v)
        if p1 != p2
            push!(rows, eq); push!(cols, (p1 - 1)*nkk + p2); push!(vals, v)
        end
    end
    g2r = sparse(rows, cols, vals, n, nkk^2, (a, b) -> b)
    return g2r, nkk
end

"""
    set_ghud_order2!(dr, jacobian, context)

The second-order derivatives of the decision rule with respect to the deterministic exogenous
variables (`varexo_det`), after [`set_ghud!`](@ref) and the second-order solution (`ghxx`):
`dr.ghxud[k]` (states × varexo_det of period `t + k - 1`), `dr.ghuud[k]` (shocks × varexo_det of
period `t + k - 1`) and `dr.ghudud[j, i]` (varexo_det of periods `t + j - 1` and `t + i - 1`,
`j <= i`; the cells with `j > i` are empty, `0 x 0`, as MATLAB's), `k, i, j = 1, ...,
max(1, exo_det_length)`. Rows in decision-rule order; Kronecker products unfolded (`ghxud` column
`(s - 1) nxd + d` is state `s` times varexo_det `d`).

Ported line by line from matlab/stochastic_solver/stochastic_solvers.m (Dynare 7.2, the block
"exogenous deterministic variables", `local_order > 1`), including what looks like slips in
MATLAB's recursion, kept so that the results are MATLAB's:
- the rows of the stochastic shocks in `zu` are zero (`dyn_second_order_solver.m` has an identity
  there), so the second derivative of the model with respect to a shock and a varexo_det does not
  enter `ghuud`;
- in the `ghudud` loop the leads of the forward-looking variables of `zudi` add
  `ghud[i-1][forward rows, :]`; the `zudi` of the `ghxud` and `ghuud` loops and the `zudj` of the
  `ghudud` loop don't.
"""
function set_ghud_order2!(dr::StochSimulDecisionRule, jacobian::AbstractMatrix{Float64}, context::Context)
    model = context.models[1]
    n = model.endogenous_nbr
    nx = model.exogenous_nbr
    nxd = model.exogenous_deterministic_nbr
    ov = dr.order_var
    nstatic, npred, nboth, nfwrd, nspred = dr.nstatic, dr.npred, dr.nboth, dr.nfwrd, dr.nspred
    nsfwrd = nboth + nfwrd
    isempty(dr.ghxx) && error("set_ghud_order2!: the decision rule has no second-order terms")
    Jac = Matrix{Float64}(jacobian)
    f1 = Jac[:, 2n .+ ov[nstatic + npred .+ (1:nsfwrd)]]
    f0 = Jac[:, n .+ ov]
    gx = dr.ghx[nstatic + npred .+ (1:nsfwrd), :]
    Mm = copy(f0)
    Mm[:, nstatic .+ (1:nspred)] .+= f1*gx
    F = lu(Mm)
    M2 = F \ f1                       # MATLAB's M2 = M1*f1, M1 = inv(f0 + [0 f1*gx 0])
    M1(A) = F \ A
    g2r, nkk = varexo_det_hessian_dr_order(context, dr)
    ghud = dr.ghud
    L = dr.exo_det_length
    kp = nstatic .+ (1:nspred)
    kf = (n - nfwrd - nboth + 1):n
    Gy = dr.ghx[kp, :]
    hu = dr.ghu[kp, :]
    hud = ghud[1][kp, :]
    ghxx_f = dr.ghxx[kf, :]
    Eud = Matrix{Float64}(I, nxd, nxd)
    zx = vcat(Matrix{Float64}(I, nspred, nspred), dr.ghx, gx*Gy, zeros(nx + nxd, nspred))
    zu = vcat(zeros(nspred, nx), dr.ghu, gx*hu, zeros(nx + nxd, nx))
    zud = vcat(zeros(nspred, nxd), ghud[1], gx*hud, zeros(nx, nxd), Eud)
    @assert size(zx, 1) == nkk
    # z of the varexo_det of period t + i - 1 (MATLAB's zudi/zudj), with or without the leads of
    # ghud[i-1] (see the docstring)
    zudk(i, lead) = vcat(zeros(nspred, nxd), ghud[i],
                         gx*ghud[i][kp, :] .+ (lead ? ghud[i - 1][kf, :] : 0.0),
                         zeros(nx + nxd, nxd))
    Lc = max(1, L)
    ghxud = Vector{Matrix{Float64}}(undef, Lc)
    R1 = g2r*kron(zx, zud)
    ghxud[1] = -M1(R1 + f1*ghxx_f*kron(dr.ghx[kp, :], ghud[1][kp, :]))
    for i in 2:L
        R2 = g2r*kron(zx, zudk(i, false))
        ghxud[i] = -M2*(ghxud[i - 1][kf, :]*kron(Gy, Eud) + ghxx_f*kron(dr.ghx[kp, :], ghud[i][kp, :])) - M1(R2)
    end
    ghuud = Vector{Matrix{Float64}}(undef, Lc)
    R1 = g2r*kron(zu, zud)
    ghuud[1] = -M1(R1 + f1*ghxx_f*kron(dr.ghu[kp, :], ghud[1][kp, :]))
    for i in 2:L
        R2 = g2r*kron(zu, zudk(i, false))
        ghuud[i] = -M2*ghxud[i - 1][kf, :]*kron(hu, Eud) - M1(R2)
    end
    ghudud = Matrix{Matrix{Float64}}(undef, Lc, Lc)
    for i in 1:Lc, j in 1:Lc
        ghudud[j, i] = zeros(0, 0)
    end
    R1 = g2r*kron(zud, zud)
    ghudud[1, 1] = -M1(R1) - M2*ghxx_f*kron(hud, hud)
    for i in 2:L
        hudi = ghud[i][kp, :]
        zudi = zudk(i, true)
        R2 = g2r*kron(zudi, zudi)
        ghudud[i, i] = -M2*(ghudud[i - 1, i - 1][kf, :] + 2*ghxud[i - 1][kf, :]*kron(hudi, Eud) +
                            ghxx_f*kron(hudi, hudi)) - M1(R2)
        R2 = g2r*kron(zud, zudi)
        ghudud[1, i] = -M2*(ghxud[i - 1][kf, :]*kron(hud, Eud) + ghxx_f*kron(hud, hudi)) - M1(R2)
        for j in 2:(i - 1)
            hudj = ghud[j][kp, :]
            R2 = g2r*kron(zudk(j, false), zudi)
            ghudud[j, i] = -M2*(ghudud[j - 1, i - 1][kf, :] + ghxud[j - 1][kf, :]*kron(hudi, Eud) +
                                ghxud[i - 1][kf, :]*kron(hudj, Eud) + ghxx_f*kron(hudj, hudi)) - M1(R2)
        end
    end
    dr.ghxud = ghxud
    dr.ghuud = ghuud
    dr.ghudud = ghudud
    return dr
end

"""
    simult_varexo_det_order2(context, y0, dr, exo, exo_det_simul) -> Y

The order-2 simulation with deterministic exogenous variables (ported from the local function
simulate_varexo_det_order_2 of matlab/stochastic_solver/simult_varexo_det.m, Dynare 7.2):
`Y[:, 1] = y0`, then for `t = 1, ..., size(exo, 1)`, with `x` the states and `u = exo[t, :]`,
`y_t = ys + ghs2/2 + ghx x + ghu u + (ghxx x⊗x + ghuu u⊗u)/2 + ghxu x⊗u` plus, for
`j = 1` to `min(L + 1 - t, L)` (`L = dr.exo_det_length`) and `d_j` the deviation from its steady
state of the deterministic exogenous variables of period `t + j - 1` (row `t + j - 1 +
maximum_lag` of `exo_det_simul`),
`ghud[j] d_j + ghxud[j] x⊗d_j + ghuud[j] u⊗d_j + ghudud[j, j] d_j⊗d_j / 2 +
Σ_{k<j} ghudud[k, j] d_k⊗d_j`. No pruning. Rows of `Y` are the endogenous variables
(declaration order), columns the periods.
"""
function simult_varexo_det_order2(context::Context, y0::Vector{Float64}, dr::StochSimulDecisionRule,
                                  exo::AbstractMatrix{Float64}, exo_det_simul::AbstractMatrix{Float64})
    model = context.models[1]
    ml = model.maximum_lag
    ml == 1 || error("forecast: varexo_det with maximum_lag = $ml is not supported by Dynare.jl yet")
    xds = context.results.model_results[1].trends.exogenous_det_steady_state
    xds = isempty(xds) ? zeros(model.exogenous_deterministic_nbr) : Vector{Float64}(xds)
    T = size(exo, 1)
    size(exo_det_simul, 1) == T + ml ||
        error("simult_varexo_det: Size mismatch: number of forecasting periods for stochastic exogenous and deterministic exogenous don't match")
    L = dr.exo_det_length
    ov = dr.order_var
    ys = dr.ys[ov]
    states = dr.nstatic .+ (1:dr.nspred)
    Y = zeros(model.endogenous_nbr, T + 1)
    Y[:, 1] .= y0
    for i in (ml + 1):(T + ml)
        x = Y[ov, i - 1][states] .- ys[states]
        u = Vector{Float64}(exo[i - ml, :])
        y = ys .+ dr.ghs2 ./ 2 .+ dr.ghx*x .+ dr.ghu*u .+
            0.5 .* (dr.ghxx*kron(x, x) .+ dr.ghuu*kron(u, u)) .+ dr.ghxu*kron(x, u)
        for j in 1:min(ml + L + 1 - i, L)
            d = exo_det_simul[i + j - 1, :] .- xds
            y .+= dr.ghud[j]*d .+ dr.ghxud[j]*kron(x, d) .+ dr.ghuud[j]*kron(u, d) .+
                  0.5 .* (dr.ghudud[j, j]*kron(d, d))
            for k in 1:(j - 1)
                dk = exo_det_simul[i + k - 1, :] .- xds
                y .+= dr.ghudud[k, j]*kron(dk, d)
            end
        end
        Y[ov, i] .= y
    end
    return Y
end
