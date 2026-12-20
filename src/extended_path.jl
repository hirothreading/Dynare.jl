# The `extended_path` command, order 0. Ported from matlab/ep/extended_path.m,
# extended_path_core.m and extended_path_shocks.m (Dynare 7.2), Copyright (C) Dynare Team, GPL-3.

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

function extended_path!(context::Context, field::Dict{String,Any})
    periods = 0
    solver_periods = 200
    order = 0
    for (k, v) in pairs(get(field, "options", Dict{String,Any}()))
        if k == "periods"
            periods = Int(v)
        elseif k == "ep.periods"
            solver_periods = Int(v)
        elseif k == "ep.stochastic.order"
            order = Int(v)
        else
            error("extended_path: option $k is not supported by Dynare.jl")
        end
    end
    order == 0 || error("extended_path: order = $order is not supported by Dynare.jl (only order = 0)")
    periods > 0 || error("extended_path: the periods option must be set")
    return extended_path_simulation!(context, periods = periods, solver_periods = solver_periods)
end

"""
    extended_path_simulation!(context = context; periods, solver_periods = 200, shocks = nothing,
                              maxit = 500)

Extended path at order 0 (MATLAB's `extended_path` with `ep.stochastic.order = 0`): in each period
`t`, a perfect foresight problem of `solver_periods` periods with the shocks of period `t` known in
its first period and the exogenous variables at their steady state afterwards (MATLAB sets the
first period of every exogenous variable to the shock, so a variable with zero variance and a
non-zero steady state is 0 in that period, as here), from the previous period's values; the first
period of the solution is kept. Solved as MATLAB does (`stack_solve_algo = 7`, `solve_algo = 9`).
`shocks` (`periods × exogenous_nbr`) replays given innovations; otherwise they are drawn from
`N(0, Sigma_e)` with Julia's generator (MATLAB's draws can't be reproduced). When a period fails,
MATLAB's fallback `extended_path_homotopy` is replaced by the homotopy of
`perfect_foresight_solver`; if that fails too, the simulation stops with `status = false`, the
later columns staying NaN.
"""
function extended_path_simulation!(context::Context = context; periods::Int, solver_periods::Int = 200,
                                   shocks = nothing, maxit::Int = 500)
    m = context.models[1]
    n = m.endogenous_nbr
    nx = m.exogenous_nbr
    (m.maximum_lag == 1 && m.maximum_lead == 1) ||
        error("extended_path: Dynare.jl supports only models with one lag and one lead")
    ss, xss = current_steady_state(context)
    if shocks === nothing
        Sigma = m.Sigma_e
        pos = findall(i -> Sigma[i, i] > 0, 1:nx)
        shocks = zeros(periods, nx)
        if !isempty(pos)
            Omega = cholesky(Symmetric(Sigma[pos, pos])).U
            shocks[:, pos] .= transpose(transpose(Omega) * randn(length(pos), periods))
        end
    end
    size(shocks) == (periods, nx) || error("extended_path: shocks must be a $periods × $nx matrix")
    paths = fill(NaN, n, periods + 1)
    paths[:, 1] .= ss
    spfm_exo = repeat(transpose(xss), solver_periods + 2, 1)
    o = PerfectForesightSolverOptions72(stack_solve_algo = 7, solve_algo = 9, maxit = maxit, display = false)
    status = true
    previous = Matrix{Float64}(undef, 0, 0)
    for t in 2:periods+1
        spfm_exo[2, :] .= shocks[t-1, :]
        if t > 2
            endo = hcat(previous[:, 2:end], ss)
        else
            endo = hcat(paths[:, 1], repeat(ss, 1, solver_periods + 1))
        end
        guess = copy(endo)
        success, _, _ = pf_solver_core!(context, endo, spfm_exo, ss, xss, solver_periods, o)
        if !success
            # MATLAB falls back on extended_path_homotopy.m; Dynare.jl uses the homotopy of
            # perfect_foresight_solver (the share of the shock increased step by step)
            setup = PerfectForesightSetup72(solver_periods, nothing, guess, copy(spfm_exo), ss, xss,
                                            Float64[], Float64[], false, false)
            res = perfect_foresight_solver_72!(context, setup, o, store = false)
            success = res.status && res.homotopy_completion_share == 1
            success && (endo = res.endo_simul)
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
