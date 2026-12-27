# LMMCP, a solver for mixed complementarity problems, and its use for perfect foresight problems.
#
# `lmmcp` is ported from matlab/lmmcp/lmmcp.m (Dynare 7.2):
#   Copyright (C) 2005 Christian Kanzow and Stefania Petra
#   Copyright (C) 2013 Christophe Gouel
#   Copyright (C) 2014-2022 Dynare Team
#   "Unlimited permission is granted to everyone to use, copy, modify or distribute this software."
# References: C. Kanzow and S. Petra, "On a semismooth least squares formulation of complementarity problems with gap
# reduction", Optimization Methods and Software 19, 2004, 507-525, and "Projected filter trust region methods for a
# semismooth least squares formulation of mixed complementarity problems", ibid. 22, 2007, 713-735 (the preprocessor).
#
# The rest: matlab/perfect-foresight-models/solve_stacked_problem.m, perfect_foresight_mcp_problem.m and the branch
# solve_algo = 10 of matlab/optimization/dynare_solve.m (Dynare 7.2), Copyright (C) Dynare Team, GPL-3.

# MATLAB's max and min: a NaN loses against a number
nanlow_max(a, b) = isnan(a) ? b : isnan(b) ? a : max(a, b)
nanlow_min(a, b) = isnan(a) ? b : isnan(b) ? a : min(a, b)

# which bounds a variable has: 0 none, 1 lower, 2 upper, 3 both (a NaN bound doesn't count, as in lmmcp.m)
const LMMCP_BIG = 1e10
function lmmcp_indexset(lb, ub)
    return map(lb, ub) do l, u
        l > -LMMCP_BIG && u > LMMCP_BIG ? 1 : l < -LMMCP_BIG && u < LMMCP_BIG ? 2 : l > -LMMCP_BIG && u < LMMCP_BIG ? 3 : 0
    end
end

const LMMCP_LAMBDA1 = 0.1
const LMMCP_LAMBDA2 = 1 - LMMCP_LAMBDA1

# the operator Phi of lmmcp.m: 2n values, 0 at a solution of the complementarity problem
function lmmcp_phi(x, F, lb, ub, indexset)
    n = length(x)
    y = zeros(2n)
    pos(a) = nanlow_max(0.0, a)
    for i in 1:n
        s = indexset[i]
        if s == 0
            y[i] = -LMMCP_LAMBDA1*F[i]
            y[n+i] = -LMMCP_LAMBDA2*F[i]
        elseif s == 1
            y[i] = LMMCP_LAMBDA1*(-x[i] + lb[i] - F[i] + sqrt((x[i] - lb[i])^2 + F[i]^2))
            y[n+i] = LMMCP_LAMBDA2*pos(x[i] - lb[i])*pos(F[i])
        else
            phi_u = sqrt((ub[i] - x[i])^2 + F[i]^2) - ub[i] + x[i] + F[i]
            if s == 2
                y[i] = -LMMCP_LAMBDA1*phi_u
                y[n+i] = LMMCP_LAMBDA2*pos(ub[i] - x[i])*pos(-F[i])
            else
                y[i] = LMMCP_LAMBDA1*(sqrt((x[i] - lb[i])^2 + phi_u^2) - x[i] + lb[i] - phi_u)
                y[n+i] = LMMCP_LAMBDA2*(pos(x[i] - lb[i])*pos(F[i]) + pos(ub[i] - x[i])*pos(-F[i]))
            end
        end
    end
    return y
end

# an element of the C-subdifferential of Phi (DPhi of lmmcp.m): [lambda1*(diag(Db)*DF + diag(Da)); lambda2*(diag(s)*DF + diag(e))]
function lmmcp_dphi(x, F, DF::SparseMatrixCSC{Float64, Int}, lb, ub, indexset)
    null = 1e-8
    n = length(x)
    beta_l = [abs(x[i] - lb[i]) <= null && abs(F[i]) <= null for i in 1:n]
    beta_u = [abs(ub[i] - x[i]) <= null && abs(F[i]) <= null for i in 1:n]
    z = Float64.(beta_l .| beta_u)
    DFz = DF*z
    Da = zeros(n)
    Db = zeros(n)
    s = zeros(n)
    e = zeros(n)
    for i in 1:n
        set = indexset[i]
        low = x[i] - lb[i] >= -null && F[i] >= -null
        high = ub[i] - x[i] >= -null && F[i] <= null
        if set == 0
            Db[i] = -1.0
            s[i] = -1.0
        elseif set == 1
            if beta_l[i]
                denom = nanlow_max(null, sqrt(z[i]^2 + DFz[i]^2))
                Da[i] = z[i]/denom - 1
                Db[i] = DFz[i]/denom - 1
            else
                denom = nanlow_max(null, sqrt((x[i] - lb[i])^2 + F[i]^2))
                Da[i] = (x[i] - lb[i])/denom - 1
                Db[i] = F[i]/denom - 1
            end
            low && (s[i] = x[i] - lb[i]; e[i] = F[i])
        elseif set == 2
            if beta_u[i]
                denom = nanlow_max(null, sqrt(z[i]^2 + DFz[i]^2))
                Da[i] = -z[i]/denom - 1
                Db[i] = -DFz[i]/denom - 1
            else
                denom = nanlow_max(null, sqrt((ub[i] - x[i])^2 + F[i]^2))
                Da[i] = (ub[i] - x[i])/denom - 1
                Db[i] = -F[i]/denom - 1
            end
            high && (s[i] = x[i] - ub[i]; e[i] = F[i])
        else
            phi = -ub[i] + x[i] + F[i] + sqrt((ub[i] - x[i])^2 + F[i]^2)
            if beta_u[i]
                denom = nanlow_max(null, sqrt(z[i]^2 + DFz[i]^2))
                c = 1 + z[i]/denom
                d = 1 + DFz[i]/denom
            else
                denom = nanlow_max(null, sqrt((ub[i] - x[i])^2 + F[i]^2))
                c = (x[i] - ub[i])/denom + 1
                d = F[i]/denom + 1
            end
            if beta_l[i]
                denom = nanlow_max(null, sqrt(z[i]^2))
                a = z[i]/denom - 1
                b = (c*z[i] + d*DFz[i])/denom - 1
            else
                denom = nanlow_max(null, sqrt((x[i] - lb[i])^2 + phi^2))
                a = (x[i] - lb[i])/denom - 1
                b = phi/denom - 1
            end
            Da[i] = a + b*c
            Db[i] = b*d
            if low && high
                s[i] = -lb[i] - ub[i] + 2*x[i]
                e[i] = 2*F[i]
            elseif low
                s[i] = x[i] - lb[i]
                e[i] = F[i]
            elseif high
                s[i] = x[i] - ub[i]
                e[i] = F[i]
            end
        end
    end
    H = [LMMCP_LAMBDA1*(Diagonal(Db)*DF + spdiagm(0 => Da)); LMMCP_LAMBDA2*(Diagonal(s)*DF + spdiagm(0 => e))]
    return dropzeros!(H)
end

# the Levenberg-Marquardt step: below 100 unknowns, with a parameter mu that grows when the normal equations are close to
# singular (condest in MATLAB, the condition number in the 1-norm here); without mu from 100 on. MATLAB's backslash solves
# a sparse least-squares problem with SuiteSparseQR, as Julia's does.
function lmmcp_step(H, y, singular_mu)
    n = size(H, 2)
    rhs = -y
    all(isfinite, nonzeros(H)) && all(isfinite, rhs) || return fill(NaN, n)
    if n < 100
        mu = lmmcp_condition(H'*H) > 1e25 ? singular_mu : 1e-16
        H = [H; sparse(sqrt(mu)*I, n, n)]
        rhs = [rhs; zeros(n)]
    end
    return qr(H)\rhs
end

function lmmcp_condition(A)
    F = lu(Matrix(A); check = false)
    issuccess(F) || return Inf
    return opnorm(A, 1)*opnorm(inv(F), 1)
end

"""
    lmmcp(f, x, lb, ub) -> (; x, F, converged, iterations, merit)

Solves the mixed complementarity problem: `lb <= x <= ub` and, for every `i`, `F[i] = 0` where `x[i]` is between its bounds,
`F[i] >= 0` where `x[i] = lb[i]`, `F[i] <= 0` where `x[i] = ub[i]`. `f(x, jacobian::Bool)` returns `(F, DF)`, `DF` a sparse
matrix (ignored when `jacobian` is false). Bounds beyond 1e10 in absolute value and `NaN` count as no bound.

Semismooth least squares: a preprocessor of at most 20 projected Levenberg-Marquardt steps; if it doesn't converge, the
main algorithm starts again from the initial point (nonmonotone line search, watchdog), for at most 500 iterations in all.
It converges when half the squared norm of the operator Phi is at most `0.5*eps()` (`TolFun = sqrt(eps)`): Dynare passes
no option of its commands to it (`maxit`, `tolf` and `tolx` have no effect). `F` is the last value computed, as in MATLAB
(after the watchdog went back to an earlier point, not the value at `x`). Ported from matlab/lmmcp/lmmcp.m (Dynare 7.2),
with its default options.
"""
function lmmcp(f, x::Vector{Float64}, lb::Vector{Float64}, ub::Vector{Float64})
    eps2 = 0.5*sqrt(eps())^2
    null = 1e-10
    kmax = 500
    beta, sigma, tmin = 0.55, 1e-4, 1e-12
    m, kwatch = 10, 20
    presteps = 20
    delta, deltamin, sigma1, sigma2, eta = 5.0, 1.0, 0.5, 2.0, 0.95

    merit(y) = 0.5*dot(y, y)
    k = 0
    k_main = 0
    # a feasible starting point
    x = nanlow_max.(lb, nanlow_min.(x, ub))
    indexset = lmmcp_indexset(lb, ub)
    F, DF = f(x, true)
    y = lmmcp_phi(x, F, lb, ub, indexset)
    normy = norm(y)
    Psi = merit(y)
    H = lmmcp_dphi(x, F, DF, lb, ub, indexset)
    initial = (x, y, Psi, H)
    aux = zeros(m)
    aux[1] = Psi
    MaxPsi = Psi
    kbest = 0
    best = initial

    # preprocessor: projected Levenberg-Marquardt steps in a box
    normp = 1.0
    while k < presteps && Psi > eps2 && normp > null
        k += 1
        p = lmmcp_step(H, y, 1e-6/(k + 1))
        normp = norm(p)
        lbnew = nanlow_max.(nanlow_min.(lb .- x, 0.0), -delta)
        ubnew = nanlow_min.(nanlow_max.(ub .- x, 0.0), delta)
        x = x .+ nanlow_max.(lbnew, nanlow_min.(p, ubnew))
        F, DF = f(x, true)
        y = lmmcp_phi(x, F, lb, ub, indexset)
        normnew = norm(y)
        if normnew <= eta*normy
            delta = max(deltamin, sigma2*delta)
        elseif normnew > 5*eta*normy
            delta = max(deltamin, sigma1*delta)
        end
        Psi = merit(y)
        normy = normnew
        H = lmmcp_dphi(x, F, DF, lb, ub, indexset)
    end
    if Psi < eps2
        return (; x, F, converged = true, iterations = k, merit = Psi)
    elseif Psi >= eps2
        x, y, Psi, H = initial
    end

    # main algorithm
    while k < kmax && Psi > eps2
        d = lmmcp_step(H, y, 1e-1/(k + 1))
        t = 1.0
        xnew = x .+ d
        F, _ = f(xnew, false)
        ynew = lmmcp_phi(xnew, F, lb, ub, indexset)
        Psinew = merit(ynew)
        slope = sigma*dot(H'*y, d)
        while Psinew > MaxPsi + slope*t && t > tmin
            t *= beta
            xnew = x .+ t.*d
            F, _ = f(xnew, false)
            ynew = lmmcp_phi(xnew, F, lb, ub, indexset)
            Psinew = merit(ynew)
        end
        x, y, Psi = xnew, ynew, Psinew
        _, DF = f(x, true)
        H = lmmcp_dphi(x, F, DF, lb, ub, indexset)
        k += 1
        k_main += 1
        aux[mod(k_main, m)+1] = Psi
        MaxPsi = k_main <= 5 ? Psi : reduce(nanlow_max, aux)
        # watchdog: back to the best point after kwatch iterations without progress
        if Psi < best[3]
            kbest = k
            best = (x, y, Psi, H)
        elseif k - kbest > kwatch
            x, y, Psi, H = best
            MaxPsi = Psi
        end
    end
    return (; x, F, converged = Psi <= eps2, iterations = k, merit = Psi)
end

"""
    mcp_equations_reordering(mcps, n) -> Vector{Int}

The order of the `n` equations for a complementarity problem: the equation with the complementarity condition on variable
`i` comes at position `i`. As `M_.dynamic_mcp_equations_reordering` (the preprocessor's `computeMCPEquationsReordering`,
ModelTree.cc, Dynare 7.2). `mcps`: the conditions of the model (`get_mcps!`).
"""
function mcp_equations_reordering(mcps, n::Int)
    order = collect(1:n)
    seen = falses(n)
    for (eq, variable, _, _) in mcps
        # one condition per variable: the second entry of a variable is its other bound
        seen[variable] && continue
        seen[variable] = true
        k = findfirst(==(eq), order)
        order[variable], order[k] = order[k], order[variable]
    end
    return order
end

"""
    mcp_bounds(context) -> (lb, ub)

The bounds of the endogenous variables in the complementarity conditions of the model (`ramsey_constraints`, the operator
`_|_`, the tag `mcp`), evaluated with the current parameters, as `+<model>/dynamic_complementarity_conditions.m`. A bound
that isn't a real number (`sqrt` or `log` of a negative number) is an error (in MATLAB the simulation fails); a `NaN` bound
is no bound, as in MATLAB, with a warning.
"""
function mcp_bounds(context::Context)
    m = context.models[1]
    lb = fill(-Inf, m.endogenous_nbr)
    ub = fill(Inf, m.endogenous_nbr)
    for (_, variable, op, expression) in m.mcps
        name() = get_endogenous(context.symboltable)[variable]
        value = try
            Float64(dynare_parse_eval(String(expression), context))
        catch e
            e isa DomainError || e isa InexactError || rethrow()
            error("the bound $expression of $(name()) in a complementarity condition is not a real number")
        end
        isnan(value) && @warn "the bound $expression of $(name()) in a complementarity condition is NaN: it is ignored, as in MATLAB"
        op[1] == '>' ? (lb[variable] = value) : (ub[variable] = value)
    end
    return lb, ub
end

"""
    StackedMCP(context, sm, endo, exo, steadystate, periods)

The perfect foresight problem with complementarity conditions: the bounds of one period (`low`, `high`) and of all the periods
(`lb`, `ub`), and the stacked residuals and Jacobian with the equations in the order of [`mcp_equations_reordering`](@ref)
(`problem(y, jacobian::Bool)`). Ported from matlab/perfect-foresight-models/perfect_foresight_mcp_problem.m and
solve_stacked_problem.m (Dynare 7.2). `endo` holds the last `y`.
"""
struct StackedMCP
    sm::StackedModel
    endo::Matrix{Float64}
    exo::Matrix{Float64}
    steadystate::Vector{Float64}
    periods::Int
    low::Vector{Float64}
    high::Vector{Float64}
    lb::Vector{Float64}
    ub::Vector{Float64}
    rows::Vector{Int}
    res::Vector{Float64}
end

function StackedMCP(context::Context, sm::StackedModel, endo, exo, steadystate, periods)
    low, high = mcp_bounds(context)
    order = mcp_equations_reordering(context.models[1].mcps, sm.n)
    rows = vec([(t - 1)*sm.n + i for i in order, t in 1:periods])
    return StackedMCP(sm, endo, exo, steadystate, periods, low, high, repeat(low, periods), repeat(high, periods), rows,
                      zeros(sm.n*periods))
end

stacked_path(p::StackedMCP) = view(p.endo, :, p.sm.ml .+ (1:p.periods))

function (p::StackedMCP)(y, jacobian::Bool)
    stacked_path(p) .= reshape(y, p.sm.n, p.periods)
    stacked_residuals!(p.res, p.sm, p.endo, p.exo, p.steadystate, p.periods)
    jacobian || return p.res[p.rows], nothing
    return p.res[p.rows], stacked_jacobian(p.sm, p.endo, p.exo, p.steadystate, p.periods)[p.rows, :]
end

"""
    mcp_maxerror!(p::StackedMCP, y, F)

MATLAB's `maxerror`: the largest absolute residual `F` at the solution `y`, where the residual of a variable at a bound (within
`eps`) is 0: there the bound holds, not the equation. When the solver stops a little further from the bound (up to about
1e-8) the residual counts. `solve_stacked_problem.m` zeroes the residuals at the bounds a second time with a logical matrix
(bounded variables x columns of `endo_simul`) as column index: MATLAB reads it as linear indices, so with several bounded
variables it zeroes the residuals of all of them in other periods than those of the bounds (pydynare, DYNARE_BUGS #230).
Reproduced, since it is the number MATLAB reports. Ported from matlab/optimization/dynare_solve.m (`solve_algo == 10`) and
matlab/perfect-foresight-models/solve_stacked_problem.m (Dynare 7.2).
"""
function mcp_maxerror!(p::StackedMCP, y, F)
    n = p.sm.n
    stacked_path(p) .= reshape(y, n, p.periods)
    at_bound(x, l, u) = x <= l + eps() || x >= u - eps()
    for i in eachindex(F)
        (isfinite(p.lb[i]) || isfinite(p.ub[i])) && at_bound(y[i], p.lb[i], p.ub[i]) && (F[i] = 0.0)
    end
    bounded = findall(i -> isfinite(p.low[i]) || isfinite(p.high[i]), 1:n)
    for (column, x) in enumerate(eachcol(p.endo)), (j, v) in enumerate(bounded)
        at_bound(x[v], p.low[v], p.high[v]) || continue
        t = (column - 1)*length(bounded) + j - p.sm.ml
        1 <= t <= p.periods && (F[(t-1)*n .+ bounded] .= 0.0)
    end
    return any(isnan, F) ? NaN : maximum(abs, F; init = 0.0)
end

"""
    pf_lmmcp!(context, sm, endo, exo, steadystate, periods) -> (success, maxerror, missing)

The perfect foresight problem with complementarity conditions, solved with [`lmmcp`](@ref) (`lmmcp` option of
`perfect_foresight_solver`, or `stack_solve_algo = 7` with `solve_algo = 10`). `success` is the solver's status; after a
failure `endo` holds the last iterate, as in MATLAB. Ported from matlab/perfect-foresight-models/solve_stacked_problem.m and
the branch `solve_algo == 10` of matlab/optimization/dynare_solve.m (Dynare 7.2).
"""
function pf_lmmcp!(context::Context, sm::StackedModel, endo::Matrix{Float64}, exo::Matrix{Float64},
                   steadystate::Vector{Float64}, periods::Int)
    p = StackedMCP(context, sm, endo, exo, steadystate, periods)
    r = lmmcp(vec(stacked_path(p)[:, :]), p.lb, p.ub) do y, jacobian
        F, J = p(y, jacobian)
        # without the zeros, as MATLAB's sparse matrices
        return F, jacobian ? dropzeros!(J) : J
    end
    return r.converged, mcp_maxerror!(p, r.x, r.F), missing
end

"""
    pf_path!(context, sm, endo, exo, steadystate, periods, o) -> (success, maxerror, missing)

The same problem solved by PATH (`stack_solve_algo = 7` with `solve_algo = 11`; MATLAB calls the user's copy of `pathmcp`). Needs
the package PATHSolver, whose free licence stops at 300 unknowns (an error). `success` is PATH's status (`MCP_Solved`); after
another failure the path is left at the starting values.
"""
function pf_path!(context::Context, sm::StackedModel, endo::Matrix{Float64}, exo::Matrix{Float64},
                  steadystate::Vector{Float64}, periods::Int, o::PerfectForesightSolverOptions72)
    isnothing(Base.get_extension(Dynare, :PathSolver)) && error("You must load PATH with 'using PATHSolver'")
    p = StackedMCP(context, sm, endo, exo, steadystate, periods)
    start = vec(stacked_path(p)[:, :])
    y = start
    solved = true
    try
        # every Jacobian has the same pattern
        _, y, _ = mcp_solve!(PathNLS(), (F, y) -> copyto!(F, p(y, false)[1]), (J, y) -> copyto!(nonzeros(J), nonzeros(p(y, true)[2])),
                             p(start, true)[2], p.lb, p.ub, start; silent = true, convergence_tolerance = o.tolf)
    catch e
        # PATH's status other than MCP_Solved (solve_path! of ext/PathSolver.jl); the licence error stays an error
        e isa ErrorException && startswith(e.msg, "PATH MCP solver failed") || rethrow()
        solved = false
        y = start
    end
    return solved, mcp_maxerror!(p, y, p(y, false)[1]), missing
end

"""
    persistent_solver_options!(context, options) -> Dict

The options (the preprocessor's JSON) of a perfect foresight solver command, completed with what holds from earlier statements,
as MATLAB's `options_` (Dynare 7.2): `lmmcp` once a command gave it (`options_.lmmcp.status` stays true, so the bounds hold in the
next simulations too), and the values of the lines `options_.stack_solve_algo = ...;` and `options_.solve_algo = ...;`
([`set_solver_option!`](@ref)). The other options of an earlier command don't carry over.
"""
function persistent_solver_options!(context::Context, options::AbstractDict)
    get(options, "lmmcp.status", false) == true && (context.workspaces[:lmmcp] = true)
    completed = merge(get(context.workspaces, :native_solver_options, Dict{String, Any}()), options)
    get(context.workspaces, :lmmcp, false) === true && (completed["lmmcp.status"] = true)
    return completed
end

const SOLVER_OPTION_LINE = r"^\s*options_\.(stack_solve_algo|solve_algo)\s*=\s*(\d+)\s*;?\s*$"

"""
    set_solver_option!(context, statement)

The MATLAB lines `options_.stack_solve_algo = <integer>;` and `options_.solve_algo = <integer>;` of a `.mod` file (Dynare's own
test of `ramsey_constraints` has them), passed through by the preprocessor as native statements: the values for the
perfect foresight solver commands that follow. In MATLAB `options_.solve_algo` is also the algorithm of a later `steady`: an
error there (`steady_!`) unless the command has its own `solve_algo`.
"""
function set_solver_option!(context::Context, statement::AbstractString)
    name, value = match(SOLVER_OPTION_LINE, statement).captures
    get!(context.workspaces, :native_solver_options, Dict{String, Any}())[name] = parse(Int, value)
    return nothing
end
