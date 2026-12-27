# Optimal policy under discretion: the discretionary_policy command (Dennis 2007).
#
# Ported from MATLAB Dynare 7.2 (Dynare Team, GPL-3): matlab/discretionary_policy/discretionary_policy.m,
# discretionary_policy_initialization.m, discretionary_policy_1.m and discretionary_policy_engine.m.
# The branches of matlab/stochastic_solver/stoch_simul.m and of matlab/optimal_policy/evaluate_planner_objective.m are in
# stoch_simul_core! (src/stoch_simul.jl) and evaluate_planner_objective (src/optimal_policy.jl).

"""
    DiscretionaryPolicyState

What the commands of a model with `discretionary_policy` share (`context.workspaces[:discretionary_policy]`, made by the
parser): the number of equations (`eq_nbr`; the instruments have none), and what MATLAB keeps from one call to the next:
the instruments (`M_.instr_id`, in the order of the command), `options_.discretionary_tol`, `options_.dp.maxit` and the last
solution `H`, the start of the next one (the persistent variable `Hold` of discretionary_policy_1.m; empty at first).
"""
Base.@kwdef mutable struct DiscretionaryPolicyState
    eq_nbr::Int
    instruments::Vector{Int} = Int[]
    tol::Float64 = 1e-7
    maxit::Int = 3000
    H::Matrix{Float64} = zeros(0, 0)
end

is_discretionary_policy(context::Context) = haskey(context.workspaces, :discretionary_policy)

# the number of equations of the model: that of the endogenous variables, except under discretion
equation_nbr(context::Context) =
    is_discretionary_policy(context) ? context.workspaces[:discretionary_policy].eq_nbr : context.models[1].endogenous_nbr

# the commands that don't know a model with fewer equations than variables (MATLAB Dynare 7.2 runs estimation, identification
# and method of moments under discretion; check stops with an error on the size of the model)
const NOT_WITH_DISCRETIONARY_POLICY = Set(["calib_smoother", "check", "conditional_forecast", "estimation", "extended_path",
    "initial_condition_decomposition", "occbin_setup", "occbin_solver", "perfect_foresight_setup", "perfect_foresight_solver",
    "perfect_foresight_with_expectation_errors_setup", "perfect_foresight_with_expectation_errors_solver",
    "realtime_shock_decomposition", "shock_decomposition", "simul", "squeeze_shock_decomposition"])

error_with_discretionary_policy(command) =
    error("$command: not supported by Dynare.jl in a model with discretionary_policy")

#############################################################################################
# The solver
#############################################################################################

# max(max(abs(Q))): MATLAB's max skips NaN unless there is nothing else
function matlab_max_abs(Q::AbstractMatrix{Float64})
    m = NaN
    for q in Q
        a = abs(q)
        (isnan(m) || a > m) && (m = a)
    end
    return m
end

# MATLAB's A\B for a square A: an exactly singular matrix gives Inf or NaN, not an error
function matlab_square_solve(A::AbstractMatrix{Float64}, B::AbstractMatrix{Float64})
    all(isfinite, A) || return fill(NaN, size(A, 2), size(B, 2))
    F = lu!(Matrix(A); check = false)
    return LinearAlgebra.LAPACK.getrs!('N', F.factors, F.ipiv, Matrix(B))
end

# MATLAB's inv: Inf everywhere for an exactly singular matrix
function matlab_inv(A::AbstractMatrix{Float64})
    all(isfinite, A) || return fill(NaN, size(A))
    F = lu!(Matrix(A); check = false)
    issuccess(F) || return fill(Inf, size(A))
    return inv(F)
end

"""
    sylvester_doubling(d, g, h, tol, maxit) -> v

`v = d + g*v*h` with the doubling algorithm, stopped when the 1-norm of a step is below `tol` times the one of `v`, or
after `maxit` steps. Ported from `SylvesterDoubling` of matlab/discretionary_policy/discretionary_policy_engine.m (Dynare 7.2).
"""
function sylvester_doubling(d::Matrix{Float64}, g::Matrix{Float64}, h::Matrix{Float64}, tol::Float64, maxit::Int)
    v = d
    for _ in 1:maxit
        vadd = g*v*h
        v = v + vadd
        opnorm(vadd, 1) <= tol*opnorm(v, 1) && break
        # NaN never leaves v: no need to go on until maxit
        any(isnan, v) && break
        g = g*g
        h = h*h
    end
    return v
end

"""
    sylvester_hessenberg_schur(d, g, h) -> v

`v = d + g'*v*h` with the Hessenberg-Schur algorithm, for `g` and `h` of the same size. Ported from
`SylvesterHessenbergSchur` and `sylvest_private` of matlab/discretionary_policy/discretionary_policy_engine.m (Dynare 7.2);
the branch for a `g` smaller than `h`, which the engine can't reach, is left out.

The engine calls it with the arguments of [`sylvester_doubling`](@ref), which solves `v = d + g*v*h`: where the doubling
algorithm diverges (`beta*rho(H1)^2 > 1`), MATLAB goes on with the solution of another equation. Kept as it is, so that the
iterations are MATLAB's: they matter only on the way to a stable solution, or with a `qz_criterium` that accepts an explosive one.
"""
function sylvester_hessenberg_schur(d::Matrix{Float64}, g::Matrix{Float64}, h::Matrix{Float64})
    # hess and schur don't take them (an error in MATLAB)
    all(isfinite, d) && all(isfinite, g) && all(isfinite, h) || return fill(NaN, size(d))
    n = size(d, 1)
    F = hessenberg(Matrix(transpose(g)))
    u = Matrix(F.Q)
    gbar = Matrix(F.H)
    S = schur(h)
    t, hbar = S.Z, S.T
    dbar = u'*d*t
    tol = 1e-15
    v = zeros(n, n)
    w = Matrix{Float64}(I, n, n)
    i = 1
    while i <= n
        b = 1:i-1
        gv = gbar*v[:, b]
        if i == n || abs(hbar[i+1, i]) < tol
            v[:, i] = matlab_square_solve(w - gbar*hbar[i, i], reshape(dbar[:, i] + gv*hbar[b, i], :, 1))
            i += 1
        else
            A = [w-gbar*hbar[i, i] -gbar*hbar[i+1, i]; -gbar*hbar[i, i+1] w-gbar*hbar[i+1, i+1]]
            C = [dbar[:, i] + gv*hbar[b, i]; dbar[:, i+1] + gv*hbar[b, i+1]]
            X = matlab_square_solve(A, reshape(C, :, 1))
            v[:, i] = X[1:n]
            v[:, i+1] = X[n+1:2n]
            i += 2
        end
    end
    return u*v*t'
end

"""
    dennis_matrices(AAlag, AA0, AAlead, BB, bigw, instruments) -> (; A0, A1, A2, A3, A4, A5, W, Q, aux, endo_augm)

The matrices of Dennis's form of the model, `A0*y(t) = A1*y(t-1) + A2*y(t+1) + A3*x(t) + A4*x(t+1) + A5*e(t)`, with the weights
`W` on `y` and `Q` on the instruments `x`. An instrument that appears with a lag (`aux`) has an auxiliary variable, added after
the others; `endo_augm` is the position of `y` among all the variables. Ported from `GetDennisMatrices` of
matlab/discretionary_policy/discretionary_policy_engine.m (Dynare 7.2).

Difference from MATLAB: `any(A6)` there is one number, not one per instrument, when the model has one equation; the first
instrument is then taken for the lagged one, whichever is (a wrong rule without a message). Here the columns are tested.
"""
function dennis_matrices(AAlag::Matrix{Float64}, AA0::Matrix{Float64}, AAlead::Matrix{Float64}, BB::Matrix{Float64},
                         bigw::Matrix{Float64}, instruments::Vector{Int})
    ny, n = size(AAlag)
    nx = size(BB, 2)
    y = setdiff(1:n, instruments)
    A6 = -AAlag[:, instruments]
    aux = [any(!iszero, c) for c in eachcol(A6)]
    na = count(aux)
    m = ny + na
    r = 1:ny
    ra = ny+1:m
    A0, A1, A2, W = zeros(m, m), zeros(m, m), zeros(m, m), zeros(m, m)
    A3, A4, A5 = zeros(m, length(instruments)), zeros(m, length(instruments)), zeros(m, nx)
    A0[r, r] = AA0[:, y]
    A0[ra, ra] = Matrix{Float64}(I, na, na)
    A1[r, r] = -AAlag[:, y]
    A1[r, ra] = A6[:, aux]
    A2[r, r] = -AAlead[:, y]
    A3[r, :] = -AA0[:, instruments]
    A3[ra, aux] = Matrix{Float64}(I, na, na)
    A4[r, :] = -AAlead[:, instruments]
    A5[r, :] = -BB
    W[r, r] = bigw[y, y]
    return (; A0, A1, A2, A3, A4, A5, W, Q = bigw[instruments, instruments], aux, endo_augm = setdiff(1:n+na, instruments))
end

"""
    discretionary_policy_engine(AAlag, AA0, AAlead, BB, bigw, instruments, beta, maxit, tol, qz_criterium, H00) -> H, G, info

The rule `y(t) = H*y(t-1) + G*e(t)` of a planner who minimises `E sum beta^t y'*bigw*y` under
`AAlag*y(t-1) + AA0*y(t) + AAlead*y(t+1) + BB*e(t) = 0` and can't commit: fixed-point iterations of Dennis (2007, Macroeconomic
Dynamics 11), equations (20) to (31), from `H00` (zeros if it is empty). `info`: 0; MATLAB's codes 61 (`maxit` reached), 62 (an
eigenvalue above `qz_criterium`), 63 (NaN), with empty matrices; or 2, when both Sylvester solvers fail (MATLAB then stops
because `H` is not set). Ported from matlab/discretionary_policy/discretionary_policy_engine.m (Dynare 7.2).
"""
function discretionary_policy_engine(AAlag::Matrix{Float64}, AA0::Matrix{Float64}, AAlead::Matrix{Float64},
                                     BB::Matrix{Float64}, bigw::Matrix{Float64}, instruments::Vector{Int}, beta::Float64,
                                     maxit::Int, tol::Float64, qz_criterium::Float64, H00::Matrix{Float64} = zeros(0, 0))
    (; A0, A1, A2, A3, A4, A5, W, Q, aux, endo_augm) = dennis_matrices(AAlag, AA0, AAlead, BB, bigw, instruments)
    n = size(AAlag, 2)
    na = count(aux)
    H0 = zeros(n + na, n + na)
    isempty(H00) || (H0[1:n, 1:n] = H00)
    H1 = H0[endo_augm, endo_augm]
    F1 = H0[instruments, endo_augm]
    failure(info) = (zeros(0, 0), zeros(0, 0), info)
    iter = 0
    # equations (20) and (22)
    while true
        iter += 1
        H10, F10 = H1, F1
        WQ = W + beta*F1'*Q*F1
        P = sylvester_doubling(WQ, beta*H1', H1, tol, maxit)
        if !all(isfinite, P)
            P = sylvester_hessenberg_schur(WQ, beta*H1', H1)
            all(isfinite, P) || return failure(2)
        end
        D = A0 - A2*H1 - A4*F1                       # (20)
        Dinv = matlab_inv(D)
        A3DPD = A3'*Dinv'*P*Dinv
        QA = Q + A3DPD*A3
        F1 = -matlab_square_solve(QA, A3DPD*A1)      # (26)
        H1 = Dinv*(A1 + A3*F1)                       # (27)
        gap = max_step(H1, H10, F1, F10)
        isnan(gap) && return failure(63)
        iter > maxit && return failure(61)
        gap < tol || continue
        all(isfinite, H1) || return failure(63)
        maximum(abs, eigvals(H1)) > qz_criterium && return failure(62)
        F2 = -matlab_square_solve(QA, A3DPD*A5)      # (29)
        H2 = Dinv*(A5 + A3*F2)                       # (31)
        H = zeros(n + na, n + na)
        G = zeros(n + na, size(BB, 2))
        H[endo_augm, endo_augm] = H1
        H[instruments, endo_augm] = F1
        G[endo_augm, :] = H2
        G[instruments, :] = F2
        # the lag of an instrument, from its auxiliary variable
        H[:, instruments[aux]] = H[:, n+1:n+na]
        return H[1:n, 1:n], G[1:n, :], 0
    end
end

max_step(H1, H10, F1, F10) = matlab_max_abs([H1 - H10; F1 - F10])

#############################################################################################
# The solution of a model
#############################################################################################

const DISCRETIONARY_POLICY_MESSAGES = Dict(   # get_error_message.m; 2: the engine without a code of get_error_message.m
    2 => "Discretionary policy: the Sylvester equation of the planner's value function has no finite solution. Procedure failed.",
    61 => "Discretionary policy: maximum number of iterations has been reached. Procedure failed.",
    62 => "Discretionary policy: some eigenvalues greater than options_.qz_criterium. Model potentially unstable.",
    63 => "Discretionary policy: NaN elements are present in the solution. Procedure failed.",
    64 => "discretionary_policy: the derivatives of the objective function contain NaN.",
    65 => "discretionary_policy: the model must be written in deviation form and not have constant terms or an analytical steady state needs to be provided.",
    66 => "discretionary_policy: the objective function must have zero first order derivatives.")

"""
    discretionary_policy_solution!(context, ws, options) -> dr

The decision rule under discretion, a first-order `StochSimulDecisionRule`; also stored in `results.linearrationalexpectations`,
with the steady state in `results.trends`. Ported from matlab/discretionary_policy/discretionary_policy_1.m (Dynare 7.2):
- the steady state is zero, or the one of the `steady_state_model` block (which may set parameters), evaluated as it is: the
  variables that it leaves out keep their current values;
- the objective must have zero first derivatives at zero, where its weights (second derivatives) are taken too;
- the model must hold at the steady state, with the shocks at zero (not at their steady state).
The iterations start from the last solution of the run. A failure is an error with MATLAB's message.
"""
function discretionary_policy_solution!(context::Context, ws::DynamicWs, options::StochSimulOptions)
    ensure_model_functions!(context)
    model = context.models[1]
    results = context.results.model_results[1]
    state = context.workspaces[:discretionary_policy]::DiscretionaryPolicyState
    isempty(state.instruments) &&
        error("stoch_simul: in a model with discretionary_policy, stoch_simul must come after that command (which gives the instruments)")
    options.nonstationary && error("stoch_simul: the option nonstationary is not supported with discretionary_policy")
    (options.k_order_solver || options.dr_algo != "GS") &&
        @warn "discretionary_policy: the options dr and k_order_solver have no effect, as in MATLAB Dynare"
    n = model.endogenous_nbr
    params = context.work.params
    fail(info) = error(DISCRETIONARY_POLICY_MESSAGES[info])
    # the terminal side after an endval block, as compute_stoch_simul!
    ys, xs = current_steady_state(context)
    flag = steadystate_flag(context)
    if flag == 1
        external_steadystate_file_error(context)
    elseif flag == 2
        evaluate_steady_state_file!(context, ys, xs, params, check_flag = !current_steady_nocheck(context),
                                    tolf = current_solve_tolf(context))
    else
        fill!(ys, 0.0)
    end
    beta = params[context.symboltable["optimal_policy_discount_factor"].orderintype]
    # the weights
    y0 = zeros(n)
    _, Uy, Uyy = planner_objective_derivatives(planner_objective(context), y0, params, 2)
    any(isnan, Uy) && fail(64)
    all(iszero, Uy) || fail(66)
    W = reshape(Uyy, n, n)
    # the model
    x0 = zeros(model.exogenous_nbr)
    jacobian = get_dynamic_jacobian!(ws, params, repeat(ys, 3), x0, ys, model, 2)
    any(r -> abs(r) > current_solve_tolf(context), ws.residuals) && fail(65)
    J = Matrix(jacobian)
    H, G, info = discretionary_policy_engine(J[:, 1:n], J[:, n+1:2n], J[:, 2n+1:3n], J[:, 3n+1:end], W, state.instruments,
                                             beta, state.maxit, state.tol, options.LRE_options.generalized_schur.criterium, state.H)
    info == 0 || fail(info)
    state.H = H
    # the solution where stoch_simul and the commands after it read it
    trends = results.trends
    trends.endogenous_steady_state = ys
    trends.exogenous_steady_state = xs
    context.modfileinfo.has_endval && (trends.endogenous_terminal_steady_state = copy(ys))
    L = results.linearrationalexpectations
    states = model.i_bkwrd_b
    others = setdiff(1:n, states)
    L.g1_1 .= H[:, states]
    L.g1_2 .= G
    L.gs1 .= H[states, states]
    L.hs1 .= G[states, :]
    L.gns1 .= H[others, states]
    L.hns1 .= G[others, :]
    empty!(L.eigenvalues)
    return StochSimulDecisionRule(model, [L.g1], 1, ys)
end

# the steady state of the steady command without a steady_state_model block: the static model has fewer equations than variables.
# The start values if they solve it, otherwise zero, the steady state that discretionary_policy takes whatever steady gives.
# (MATLAB's dynare_solve.m returns the start values too, or a solution of the underdetermined system.)
function discretionary_policy_steady_state(context::Context, ys::Vector{Float64}, xs::Vector{Float64}, params::Vector{Float64}, tolf)
    solves(y) = all(r -> abs(r) < tolf, static_residuals(context, y, xs, params))
    solves(ys) && return ys
    y0 = zeros(length(ys))
    solves(y0) && return y0
    error("steady: with discretionary_policy and without a steady_state_model block, the static model has fewer equations than " *
          "variables, and neither the start values nor zero solve it")
end

#############################################################################################
# The command
#############################################################################################

"""
    discretionary_policy!(context, field; kwargs...)

The `discretionary_policy` command: optimal policy under discretion for a quadratic `planner_objective` and a linear model (or
the first-order approximation of a nonlinear one at the steady state of its `steady_state_model` block). The rule is computed
by [`discretionary_policy_solution!`](@ref); the results are those of `stoch_simul` (whose options it takes, and whose keywords
for given shocks) and the welfare of [`evaluate_planner_objective`](@ref). Options of its own: `instruments`,
`discretionary_tol` and `maxit`; the last two hold for the rest of the run once given, as in MATLAB. The preprocessor turns
`planner_discount` into the value of the parameter `optimal_policy_discount_factor`.

Ported from matlab/discretionary_policy/discretionary_policy.m and discretionary_policy_initialization.m (Dynare 7.2).
"""
function discretionary_policy!(context::Context, field::AbstractDict; kwargs...)
    state = context.workspaces[:discretionary_policy]::DiscretionaryPolicyState
    model = context.models[1]
    options = Dict{String, Any}(get(field, "options", Dict{String, Any}()))
    given = pop!(options, "instruments", nothing)
    tol = pop!(options, "discretionary_tol", nothing)
    maxit = pop!(options, "dp.maxit", nothing)
    # the preprocessor rejects it (MATLAB's own test in stoch_simul.m can't fail)
    Int(pop!(options, "order", 1)) > 1 && error("discretionary_policy: order > 1 is not yet implemented")
    get(options, "loglinear", false) == true &&
        error("discretionary_policy is not compatible with `loglinear` option set to 1")
    model.exogenous_deterministic_nbr > 0 &&
        error("discretionary_policy: varexo_det is not supported by Dynare.jl")
    missing_equations = model.endogenous_nbr - state.eq_nbr
    missing_equations == 0 &&
        error("discretionary_policy:: There are no available instruments, because the model has as many equations as variables.")
    names = given === nothing ? String[] : String.(given isa AbstractDict ? given["symbol_list"] : given)
    length(names) < missing_equations &&
        error("discretionary_policy:: There are fewer declared instruments than omitted equations.")
    length(names) > missing_equations &&
        error("discretionary_policy:: There are more declared instruments than omitted equations.")
    instruments = map(names) do v
        haskey(context.symboltable, v) && context.symboltable[v].symboltype == Endogenous ||
            error("discretionary_policy_initialization:: instrument $v not found")
        context.symboltable[v].orderintype
    end
    state.instruments = instruments
    tol === nothing || (state.tol = Float64(tol))
    maxit === nothing || (state.maxit = Int(maxit))
    stoch_simul!(context, Dict{String, Any}("options" => options, "symbol_list" => get(field, "symbol_list", String[])); kwargs...)
    current_noprint(context) ||
        steadystate_display(context.results.model_results[1].trends.endogenous_steady_state, context)
    return evaluate_planner_objective!(context, Dict{String, Any}())
end
