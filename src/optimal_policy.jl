# Optimal policy: planner_objective, ramsey_model, evaluate_planner_objective and ramsey_policy.
#
# Ported from MATLAB Dynare 7.2 (Dynare Team, GPL-3): matlab/optimal_policy/evaluate_planner_objective.m,
# matlab/optimal_policy/get_optimal_policy_discount_factor.m, matlab/build_two_dim_hessian.m, and from
# matlab/matrix_solver/lyapunov_symm.m its method 3 (fixed point). The moments of disp_th_moments.m are those of
# stoch_simul (src/stoch_simul.jl).

#############################################################################################
# The planner's objective
#############################################################################################

"""
    PlannerObjective

The objective of `planner_objective`, from the preprocessor's JSON (`static_model_simple`; with `language=julia` the
preprocessor writes no function for it, where MATLAB gets `+<model>/+objective/static_{resid,g1,g2}.m`). The expressions
are Julia expressions in `y[i]` (endogenous variables, declaration order), `params[i]` and `T[i]` (temporary terms, one
list per order of derivation): `value`, `g1` (index => first derivative) and `g2` (index pair => second derivative, each
pair once). `g2_written` is false when the preprocessor left the second derivatives out: the 7.2 binary writes them only
for a model solved at order 2 or more.
"""
struct PlannerObjective
    temporary_terms::NTuple{3, Vector{Any}}
    value::Any
    g1::Vector{Pair{Int, Any}}
    g2::Vector{Pair{Tuple{Int, Int}, Any}}
    g2_written::Bool
    external_functions::Bool
end

# MATLAB's normcdf(x, mu, sigma) and normpdf(x, mu, sigma) (StatsFuns takes x last)
objective_normcdf(x, m = 0, s = 1) = StatsFuns.normcdf(m, s, x)
objective_normpdf(x, m = 0, s = 1) = StatsFuns.normpdf(m, s, x)

# the functions of an objective: MATLAB's arithmetic (DFunctions.matlab_arithmetic), so that e.g. the logarithm of a
# negative number doesn't raise a DomainError
const OBJECTIVE_FUNCTIONS = merge(
    Dict{Symbol, Function}(f => getfield(DFunctions, m) for (f, m) in DFunctions.MATLAB_OPERATIONS),
    Dict{Symbol, Function}(:(==) => ==, :(!=) => !=, :asin => asin, :acos => acos, :acosh => acosh, :atanh => atanh,
                           :floor => floor, :ceil => ceil,
                           :normcdf => objective_normcdf, :normpdf => objective_normpdf))

# an expression of the JSON -> an expression in y[i], params[i], T[i]
function objective_expression(s::AbstractString, symboltable::SymbolTable, temporary::Dict{Symbol, Int})
    return objective_expression(Meta.parse(s), symboltable, temporary)
end
objective_expression(x::Number, symboltable, temporary) = x
function objective_expression(s::Symbol, symboltable, temporary)
    haskey(temporary, s) && return Expr(:ref, :T, temporary[s])
    if haskey(symboltable, string(s))
        symbol = symboltable[string(s)]
        symbol.symboltype == Endogenous && return Expr(:ref, :y, symbol.orderintype)
        symbol.symboltype == Parameter && return Expr(:ref, :params, symbol.orderintype)
    end
    s in (:Inf, :NaN) && return s === :Inf ? Inf : NaN
    error("planner_objective: $s is neither an endogenous variable nor a parameter")
end
function objective_expression(ex::Expr, symboltable, temporary)
    ex.head === :block && length(ex.args) == 1 && return objective_expression(ex.args[1], symboltable, temporary)
    (ex.head === :call && ex.args[1] isa Symbol) || error("planner_objective: $ex is not supported")
    haskey(OBJECTIVE_FUNCTIONS, ex.args[1]) ||
        error("planner_objective: the function $(ex.args[1]) is not supported by Dynare.jl")
    return Expr(:call, ex.args[1], (objective_expression(a, symboltable, temporary) for a in ex.args[2:end])...)
end

function objective_evaluate(ex, y, params, T)
    ex isa Number && return ex
    if ex.head === :ref
        i = ex.args[2]::Int
        return ex.args[1] === :y ? y[i] : ex.args[1] === :params ? params[i] : T[i]
    end
    return OBJECTIVE_FUNCTIONS[ex.args[1]::Symbol]((objective_evaluate(a, y, params, T) for a in ex.args[2:end])...)
end

# whether an expression depends on an endogenous variable, given which temporary terms do
objective_depends(ex, Tdep) =
    ex isa Expr && (ex.head === :ref ? (ex.args[1] === :y || (ex.args[1] === :T && Tdep[ex.args[2]])) :
                    any(a -> objective_depends(a, Tdep), ex.args[2:end]))

# the indices of an entry of a derivative (without the equation), which the two preprocessors write differently: Dynare
# 7.2's `"indices": [1, i, j]`, each pair once; DynarePreprocessor_jll's `"row": 1, "col": c` or `"col": [c, c']` (the
# columns of the two symmetric elements in the matrix with n^2 columns)
function objective_indices(entry, n, order)
    haskey(entry, "indices") && return Tuple(Int.(entry["indices"][2:end]))
    c = Int(first(entry["col"])) - 1
    return order == 1 ? (c + 1,) : (c ÷ n + 1, c % n + 1)
end

"""
    planner_objective!(context, field)

`planner_objective` command: keeps the objective and its derivatives ([`PlannerObjective`](@ref)) in
`context.workspaces[:planner_objective]`, for `evaluate_planner_objective`.
"""
function planner_objective!(context::Context, field::Dict{String,Any})
    context.workspaces[:planner_objective] = field["static_model_simple"]
    return nothing
end

# the objective, read from the JSON when it is first needed (so that an objective that Dynare.jl can't evaluate stops
# evaluate_planner_objective only)
function planner_objective(context::Context)
    o = get(context.workspaces, :planner_objective, nothing)
    o === nothing && error("evaluate_planner_objective: there is no planner_objective")
    o isa PlannerObjective && return o
    o = read_planner_objective(o, context.symboltable, context.models[1].endogenous_nbr)
    context.workspaces[:planner_objective] = o
    return o
end

function read_planner_objective(json::AbstractDict, symboltable::SymbolTable, n::Int)
    temporary = Dict{Symbol, Int}()
    Tdep = Bool[]
    terms = map(("temporary_terms_", "temporary_terms_jacobian", "temporary_terms_hessian")) do key
        list = Any[]
        for t in get(json, key, Any[])
            ex = objective_expression(t["value"], symboltable, temporary)
            push!(list, ex)
            push!(Tdep, objective_depends(ex, Tdep))
            temporary[Symbol(t["temporary_term"])] = length(Tdep)
        end
        list
    end
    residual = only(json["residuals"])["residual"]
    expression(s) = objective_expression(s, symboltable, temporary)
    value = Expr(:call, :-, expression(residual["lhs"]), expression(residual["rhs"]))
    g1 = Pair{Int, Any}[objective_indices(e, n, 1)[1] => expression(e["val"]) for e in json["jacobian"]["entries"]]
    g2 = Pair{Tuple{Int, Int}, Any}[objective_indices(e, n, 2) => expression(e["val"]) for e in json["hessian"]["entries"]]
    # no second derivative although a first derivative isn't constant: not written
    written = !isempty(g2) || !any(p -> objective_depends(p.second, Tdep), g1)
    external = any(k -> startswith(k, "external_functions_temporary_terms") && !isempty(json[k]), keys(json))
    return PlannerObjective(terms, value, g1, g2, written, external)
end

"""
    ComplexPlannerObjectiveError

The planner's objective (or a derivative) is a complex number at the values of the variables. MATLAB goes on with complex numbers
in `evaluate_planner_objective`; in `osr` it is a point to avoid (error code 176 of `osr.objective`).
"""
struct ComplexPlannerObjectiveError <: Exception end
Base.showerror(io::IO, ::ComplexPlannerObjectiveError) =
    print(io, "evaluate_planner_objective: the planner's objective is a complex number at the values of the variables " *
              "(the logarithm or a power of a negative number)")

"""
    planner_objective_derivatives(objective, y, params, order) -> U, Uy, Uyy

The value of the planner's objective at `y` (all endogenous variables), its gradient (`1 x n`) for `order >= 1` and its
Hessian (`1 x n^2`, as MATLAB's build_two_dim_hessian.m) for `order >= 2`; empty matrices for the others.
"""
function planner_objective_derivatives(o::PlannerObjective, y::AbstractVector{Float64}, params::AbstractVector{Float64},
                                       order::Int)
    o.external_functions && error("planner_objective: external functions are not supported by Dynare.jl")
    n = length(y)
    T = Any[]
    for k in 1:order+1, ex in o.temporary_terms[k]
        push!(T, objective_evaluate(ex, y, params, T))
    end
    function value(ex)
        v = DFunctions.mnarrow(objective_evaluate(ex, y, params, T))
        v isa Real || throw(ComplexPlannerObjectiveError())
        return Float64(v)
    end
    U = value(o.value)
    Uy = zeros(1, order >= 1 ? n : 0)
    Uyy = zeros(1, order >= 2 ? n*n : 0)
    if order >= 1
        for (i, ex) in o.g1
            Uy[1, i] = value(ex)
        end
    end
    if order >= 2
        o.g2_written || error("evaluate_planner_objective: order 2 needs the second derivatives of planner_objective, which the " *
                              "preprocessor didn't write (Dynare 7.2's writes them when a command of the .mod file has order = 2)")
        for ((i, j), ex) in o.g2
            Uyy[1, (i - 1)*n + j] = Uyy[1, (j - 1)*n + i] = value(ex)
        end
    end
    return U, Uy, Uyy
end

#############################################################################################
# ramsey_model
#############################################################################################

"""
    ramsey_model!(context, field)

`ramsey_model` command: the preprocessor has already added the Lagrange multipliers and the first-order
conditions of the planner to the model, and gives the option `planner_discount` as the value of the parameter
`optimal_policy_discount_factor`. What is left is to compute the steady state as the one of a Ramsey
problem (`evaluate_ramsey_steady_state!`; MATLAB's `options_.ramsey_policy`), with `instruments`, the variables
that a `steady_state_model` block takes as given (MATLAB's `options_.instruments`).
"""
function ramsey_model!(context::Context, field::Dict{String,Any})
    instruments = String[]
    for (k, v) in pairs(get(field, "options", Dict{String,Any}()))
        if k == "instruments"
            instruments = String[string(s) for s in (v isa AbstractDict ? v["symbol_list"] : v)]
        else
            error("ramsey_model: option $k is not supported by Dynare.jl")
        end
    end
    for v in instruments
        haskey(context.symboltable, v) && context.symboltable[v].symboltype == Endogenous ||
            error("ramsey_model: the instrument $v is not an endogenous variable")
    end
    context.modfileinfo.has_ramsey_model = true
    context.modfileinfo.ramsey_instruments = instruments
    return nothing
end

#############################################################################################
# evaluate_planner_objective
#############################################################################################

"""
    a_times_b_kronecker_c(A, B, C)

`A*kron(B, C)` for a one-row `A` (MATLAB Dynare's `A_times_B_kronecker_C`), without forming the Kronecker product.
"""
function a_times_b_kronecker_c(A::AbstractMatrix{Float64}, B::AbstractMatrix{Float64}, C::AbstractMatrix{Float64})
    size(A) == (1, size(B, 1)*size(C, 1)) || throw(DimensionMismatch("A*kron(B, C) with A $(size(A)), B $(size(B)), C $(size(C))"))
    return reshape(transpose(C)*reshape(A, size(C, 1), size(B, 1))*B, 1, size(B, 2)*size(C, 2))
end

# MATLAB's a/b for a one-row a: an exactly singular b gives Inf or NaN, not an error
function matlab_row_mrdivide(a::AbstractMatrix{Float64}, b::AbstractMatrix{Float64})
    isempty(b) && return zeros(1, 0)
    return reshape(matlab_mldivide(Matrix(transpose(b)), vec(a)), 1, :)
end

# MATLAB's options_.lyapunov_fixed_point_tol and options_.huge_number (default_option_values.m; of the commands that
# Dynare.jl supports with these routines, osr has the option huge_number)
const LYAPUNOV_FIXED_POINT_TOL = 1e-10
const HUGE_NUMBER = 1e7
# options_.huge_number as the option of the last osr command left it
current_huge_number(context::Context) = get(context.workspaces, :huge_number, HUGE_NUMBER)::Float64

"""
    lyapunov_symm_fixed_point!(state, a, b; qz_criterium, tol) -> X

`X = a*X*a' + b` as MATLAB's lyapunov_symm.m with `method = 3`: fixed-point iterations stopped when the 1-norm of a step is
below `tol`, so not the exact solution. As in MATLAB (persistent variables), they start from the last solution when it
has the same size (`state[:X]`; otherwise from `b`), and after a failure to converge the exact method is used from then on
(`state[:method]`).
"""
function lyapunov_symm_fixed_point!(state::Dict{Symbol, Any}, a::Matrix{Float64}, b::Matrix{Float64};
                                    qz_criterium::Float64 = 1 + 1e-6, tol::Float64 = LYAPUNOV_FIXED_POINT_TOL,
                                    io::IO = stdout)
    if get(state, :method, 3) == 3
        X = get(state, :X, zeros(0, 0))::Matrix{Float64}
        if isempty(X) || size(X) != size(b)
            X = copy(b)
            maxit = 2000
        else
            maxit = 300
        end
        it = 0
        evol = 100.0
        while evol > tol && it < maxit
            Xnew = a*X*a' + b
            # the 1-norm of the step; MATLAB's max skips NaN
            evol = maximum(x -> isnan(x) ? -Inf : x, sum(abs, Xnew - X, dims = 1); init = -Inf)
            X = Xnew
            it += 1
        end
        state[:X] = X
        it < maxit && (state[:method] = 3; return X)
        println(io, "lyapunov_symm:: convergence not achieved in solution of Lyapunov equation after $it iterations, switching method from 3 to 0")
        state[:method] = 0
    end
    return lyapunov_symmetric(a, b; qz_criterium = qz_criterium)
end

# what the last stoch_simul left for evaluate_planner_objective (stoch_simul_core!): its options and the exogenous steady
# state it used, MATLAB's oo_.exo_simul(1, :) when nothing is simulated
struct StochSimulState
    options::StochSimulOptions
    exogenous_steady_state::Vector{Float64}
end

"""
    planner_initial_state(context, dr, exo_first) -> yhat_steady, yhat_zero, u

`get_initial_state` of evaluate_planner_objective.m: the states of period 0 in deviation from the steady state, with the
Lagrange multipliers at their steady state (`yhat_steady`) or at 0 (`yhat_zero`), and the shocks of period 1. The states
are those of `histval` (0 where the block gives nothing), or the steady state. The shocks are the deterministic shocks of
period 1, or `exo_first`, the first row of MATLAB's `oo_.exo_simul`.

Difference from MATLAB: `find(periods == 1)` there is a position in the list of the periods of all the shocks, used as
the number of a shock. With a shock over several periods (`periods 1:4`) MATLAB takes another shock or stops ("Index
exceeds the number of array elements"); here the shocks of period 1 are used, with a warning where MATLAB's result differs.
"""
function planner_initial_state(context::Context, dr::StochSimulDecisionRule, exo_first::Vector{Float64})
    model = context.models[1]
    ys = dr.ys
    n = model.endogenous_nbr
    multiplier = falses(n)
    for a in model.auxiliary_variables
        a["type"] == 6 && (multiplier[a["endo_index"]] = true)
    end
    hv = endo_histval(context)
    y0 = isempty(hv) ? ys : hv[:, 1]
    states = dr.order_var[dr.nstatic .+ (1:dr.nspred)]
    yhat_steady = [(multiplier[i] ? ys[i] : y0[i]) - ys[i] for i in states]
    yhat_zero = [(multiplier[i] ? 0.0 : y0[i]) - ys[i] for i in states]
    # shocks(learnt_in = ...) are not in M_.det_shocks
    shocks = filter(s -> s.learnt_in == 1, deterministic_shocks(context))
    isempty(shocks) && return yhat_steady, yhat_zero, copy(exo_first)
    all(iszero, exo_first) ||
        print("\nevaluate_planner_objective: oo_.exo_simul contains simulated values for the initial period.\n",
              "evaluate_planner_objective: Dynare will ignore them and use the provided initial condition.\n")
    u = copy(context.results.model_results[1].trends.exogenous_steady_state)
    all(s -> all(p -> p isa Integer, s.periods), shocks) ||
        error("evaluate_planner_objective: deterministic shocks given with dates are not supported")
    periods = Int[p for s in shocks for p in s.periods]
    any(==(0), periods) &&
        print("\nevaluate_planner_objective: M_.det_shocks contains values for the predetermined t=0 period.\n",
              "evaluate_planner_objective: Dynare will ignore them. Use histval to set the value of lagged innovations.\n")
    any(>(1), periods) &&
        print("\nevaluate_planner_objective: Shock values for periods not contained in the initial information set (t=1) have been provided.\n",
              "evaluate_planner_objective: Note that they will be ignored.\n")
    first_shocks = findall(s -> 1 in s.periods, shocks)
    # MATLAB: u([exo_id]) = value whatever exo_det, so a shock on a varexo_det changes a varexo of the same number
    any(k -> shocks[k].exo_det, first_shocks) &&
        error("evaluate_planner_objective: a deterministic shock on a varexo_det variable in period 1 is not supported " *
              "(MATLAB Dynare 7.2 gives its value to the varexo variable of the same number)")
    any(k -> shocks[k].type != :level, first_shocks) &&
        print("\nevaluate_planner_objective: Shock values need to be specified in level.\n")
    findall(==(1), periods) == first_shocks ||
        @warn "evaluate_planner_objective: the shocks of period 1 are used. MATLAB Dynare 7.2 takes others here, or stops, because a " *
              "deterministic shock covers several periods (evaluate_planner_objective.m, get_initial_state)"
    for k in first_shocks
        u[shocks[k].exo_id] = shocks[k].value
    end
    return yhat_steady, yhat_zero, u
end

# E(y) - ys and the variance of the states, as evaluate_planner_objective.m takes them from disp_th_moments.m, with
# options_.huge_number for the moments of nonstationary variables (NaN)
function planner_state_moments(context::Context, dr::StochSimulDecisionRule, options::StochSimulOptions, linear_quadratic::Bool;
                               io::IO = stdout)
    options.one_sided_hp_filter > 0 &&
        error("disp_th_moments:: theoretical moments incompatible with one-sided HP filter. Use simulated moments instead")
    !linear_quadratic && (options.hp_filter > 0 || options.bandpass_filter) &&
        error("Theoretical filtered moments not implemented above 1st order")
    states = dr.order_var[dr.nstatic .+ (1:dr.nspred)]
    names = get_endogenous(context.symboltable)[states]
    options = stoch_simul_options(options; nodecomposition = true, conditional_variance_decomposition = Int[])
    moments = theoretical_moments(context, dr, states, String.(names), options)
    m = copy(moments.mean)
    v = copy(moments.var)
    if !linear_quadratic && (any(isnan, m) || any(isnan, v))
        print(io, "evaluate_planner_objective: encountered NaN moments in the endogenous variables often associated\n",
              "evaluate_planner_objective: with either non-stationary variables or singularity due e.g. including\n",
              "evaluate_planner_objective: the planner objective function (or additive parts of it) in the model.\n",
              "evaluate_planner_objective: I will replace the NaN with a large number, but tread carefully,\n",
              "evaluate_planner_objective: check your model, and watch out for strange results.\n")
    end
    m[isnan.(m)] .= current_huge_number(context)
    v[isnan.(v)] .= current_huge_number(context)
    return m - dr.ys[states], vec(v)
end

"""
    evaluate_planner_objective(context = context) -> PlannerObjectiveValue

The welfare values of the `evaluate_planner_objective` command ([`PlannerObjectiveValue`](@ref)), without storing or
printing them. Ported from matlab/optimal_policy/evaluate_planner_objective.m (Dynare 7.2):
- after a successful perfect foresight simulation of a `ramsey_model`: backward recursion on the simulated path;
- after `stoch_simul(order = 1)`: first-order approximation;
- after `stoch_simul(order = 2)`: second-order approximation, or the linear-quadratic one when the Hessian of the model is
  zero (`M_.hessian_eq_zero`);
- in a model with `discretionary_policy`: the linear-quadratic one, whatever the order.
At order 3 and above MATLAB uses the MEX files k_order_welfare and k_order_mean with random draws: an error here.

As in MATLAB the values depend on the state left by the commands before: the decision rule of the last `stoch_simul`,
but the parameters, the covariance matrix of the shocks, `histval` and the deterministic shocks of the moment.

Difference from MATLAB: `evaluate_planner_objective` after a `discretionary_policy` without `order = 1`, for a nonlinear model,
stops there (`options_.order` is 2 again, and the test for the second-order formulas comes before the one for discretion).
"""
function evaluate_planner_objective(context::Context = context)
    model = context.models[1]
    results = context.results.model_results[1]
    params = context.work.params
    ramsey = context.modfileinfo.has_ramsey_model
    objective = planner_objective(context)
    beta = planner_discount_factor(context)

    simulation = deterministic_simulation(context)
    if ramsey && simulation !== nothing && simulation.status
        # perfect foresight: oo_.gui.ran_perfect_foresight
        endo_simul = simulation.endo_simul
        last_period = size(endo_simul, 2) - model.maximum_lead
        utility(t) = first(planner_objective_derivatives(objective, view(endo_simul, :, t), params, 0))
        terminal = utility(last_period)/(1 - beta)
        welfare = terminal
        for t in last_period:-1:1+model.maximum_lag
            welfare = utility(t) + beta*welfare
        end
        return PlannerObjectiveValue(terminal, welfare)
    end

    ss = results.stoch_simul
    haskey(context.workspaces, :stoch_simul_state) ||
        error("evaluate_planner_objective requires decision rules to have previously been computed (e.g. by stoch_simul or discretionary_policy)")
    state = context.workspaces[:stoch_simul_state]::StochSimulState
    # MATLAB's oo_.exo_simul(1, :): the first shocks of the simulation, else the steady state of stoch_simul
    exo_first = isempty(ss.exo_simul) ? state.exogenous_steady_state : ss.exo_simul[1, :]
    return stochastic_welfare(context, ss.dr, ss.options_order, state.options, beta, exo_first)
end

# get_optimal_policy_discount_factor.m
function planner_discount_factor(context::Context; io::IO = stdout)
    haskey(context.symboltable, "optimal_policy_discount_factor") ||
        error("evaluate_planner_objective: the model has no planner's discount factor (parameter optimal_policy_discount_factor)")
    beta = context.work.params[context.symboltable["optimal_policy_discount_factor"].orderintype]
    beta >= 1 &&
        println(io, "evaluate_planner_objective: the planner discount factor is not strictly smaller than 1. Unconditional welfare will not be finite.")
    return beta
end

"""
    stochastic_welfare(context, dr, options_order, options, beta, exo_first; io = stdout) -> PlannerObjectiveValue

The stochastic branches of [`evaluate_planner_objective`](@ref) for the decision rule `dr`, computed with the options `options`;
`options_order` is the order asked for (MATLAB's `options_.order`), `beta` the planner's discount factor, `exo_first` the shocks of
period 1 without deterministic shocks. The messages go to `io`. With `exo_first = nothing` (the `osr` command, which needs
the unconditional welfare only) the conditional welfare is NaN, but the Lyapunov equation of its second-order terms is solved,
because the solution is the start of the next one, as in MATLAB.
"""
function stochastic_welfare(context::Context, dr::StochSimulDecisionRule, options_order::Int, options::StochSimulOptions,
                            beta::Float64, exo_first::Union{Nothing, Vector{Float64}}; io::IO = stdout)
    model = context.models[1]
    params = context.work.params
    ramsey = context.modfileinfo.has_ramsey_model
    objective = planner_objective(context)
    discretion = is_discretionary_policy(context)
    # the linear-quadratic formulas need the second derivatives of the objective
    order = discretion ? 2 : options_order
    order > 2 &&
        error("evaluate_planner_objective: order = $order is not supported by Dynare.jl yet (MATLAB Dynare 7.2 uses the MEX files " *
              "k_order_welfare and k_order_mean): use stoch_simul(order = 1) or stoch_simul(order = 2)")
    linear_quadratic = discretion || (order == 2 && hessian_eq_zero(model))

    n = model.endogenous_nbr
    srows = dr.nstatic .+ (1:dr.nspred)
    in_declaration_order(x) = x[dr.inv_order_var, :]
    U, Uy, Uyy = planner_objective_derivatives(objective, dr.ys, params, order)
    Gy = dr.ghx[srows, :]
    Gu = dr.ghu[srows, :]
    gy = in_declaration_order(dr.ghx)
    gu = in_declaration_order(dr.ghu)
    Euu = vec(model.Sigma_e)

    Wbar = U/(1 - beta)
    Wy = matlab_row_mrdivide(Uy*gy, I - beta*Gy)
    Wu = Uy*gu + beta*Wy*Gu
    if order == 1
        exo_first === nothing && return PlannerObjectiveValue(Wbar, NaN)
        yhat_steady, yhat_zero, u = planner_initial_state(context, dr, exo_first)
        W1(yhat) = Wbar + only(Wy*yhat) + only(Wu*u)
        return planner_objective_value(ramsey, Wbar, W1(yhat_steady), W1(yhat_zero))
    end

    ns = dr.nspred
    AkBC = a_times_b_kronecker_c
    Uyygygy = AkBC(Uyy, gy, gy)
    Uyygugu = AkBC(Uyy, gu, gu)
    Uyygugy = AkBC(Uyy, gu, gy)
    !linear_quadratic && options.pruning &&
        println(io, "evaluate_planner_objective: pruning option is not supported and will be ignored")
    # the terms with the second derivatives of the policy functions, absent from the linear-quadratic formulas
    if linear_quadratic
        Ugyy, Ugyu, Uguu, Ugss = zeros(1, ns*ns), zeros(1, length(Uyygugy)), zeros(1, length(Uyygugu)), 0.0
        Wyy_constant = Uyygygy
    else
        Ugyy = Uy*in_declaration_order(dr.ghxx)
        Ugyu = Uy*in_declaration_order(dr.ghxu)
        Uguu = Uy*in_declaration_order(dr.ghuu)
        Ugss = only(Uy*dr.ghs2[dr.inv_order_var])
        Wyy_constant = Uyygygy + Ugyy + beta*Wy*dr.ghxx[srows, :]
    end

    # unconditional welfare
    EU = U + 0.5*(only((Uyygugu + Uguu)*Euu) + Ugss)
    if ns > 0
        Eyhat, Eyhatyhat = planner_state_moments(context, dr, options, linear_quadratic; io = io)
        EU += only(Uy*gy*Eyhat) + 0.5*only((Uyygygy + Ugyy)*Eyhatyhat)
    end
    EW = EU/(1 - beta)

    # conditional welfare
    lyapunov_state = get!(() -> Dict{Symbol, Any}(), context.workspaces, :lyapunov_symm_fixed_point)
    qz_criterium = options.LRE_options.generalized_schur.criterium
    Wyy = reshape(lyapunov_symm_fixed_point!(lyapunov_state, Matrix(sqrt(beta)*Gy'), Matrix(reshape(Wyy_constant, ns, ns));
                                             qz_criterium = qz_criterium, io = io), 1, ns*ns)
    exo_first === nothing && return PlannerObjectiveValue(EW, NaN)
    Wuu = Uyygugu + beta*AkBC(Wyy, Gu, Gu)
    Wyu = Uyygugy + beta*AkBC(Wyy, Gu, Gy)
    Wss_constant = 0.0
    if !linear_quadratic
        Wuu += Uguu + beta*Wy*dr.ghuu[srows, :]
        Wyu += Ugyu + beta*Wy*dr.ghxu[srows, :]
        Wss_constant = Ugss + beta*only(Wy*dr.ghs2[srows])
    end
    Wss = (Wss_constant + beta*only(Wuu*Euu))/(1 - beta)
    yhat_steady, yhat_zero, u = planner_initial_state(context, dr, exo_first)
    um = reshape(u, :, 1)
    function W2(yhat)
        ym = reshape(yhat, :, 1)
        return Wbar + only(Wy*yhat) + only(Wu*u) + only(AkBC(Wyu, ym, um)) +
               0.5*(Wss + only(AkBC(Wyy, ym, ym)) + only(AkBC(Wuu, um, um)))
    end
    return planner_objective_value(ramsey, EW, W2(yhat_steady), W2(yhat_zero))
end

planner_objective_value(ramsey::Bool, EW, W_steady, W_zero) =
    ramsey ? PlannerObjectiveValue(EW, (zero_initial_multiplier = W_zero, steady_initial_multiplier = W_steady)) :
             PlannerObjectiveValue(EW, W_steady)

"""
    evaluate_planner_objective!(context, field)

`evaluate_planner_objective` command: computes the welfare values ([`evaluate_planner_objective`](@ref)), stores them in
`context.results.model_results[1].planner_objective_value` (MATLAB's `oo_.planner_objective_value`) and prints them as
MATLAB does, unless `noprint` is in force. The options `periods` and `drop` are used at order 3 and above only, as in
MATLAB, which Dynare.jl doesn't support yet.
"""
function evaluate_planner_objective!(context::Context, field::AbstractDict)
    for k in keys(get(field, "options", Dict{String, Any}()))
        k in ("ramsey.periods", "ramsey.drop") ||
            error("evaluate_planner_objective: option $k is not supported by Dynare.jl")
    end
    value = evaluate_planner_objective(context)
    context.results.model_results[1].planner_objective_value = value
    current_noprint(context) || display_planner_objective_value(value, context)
    return value
end

function display_planner_objective_value(value::PlannerObjectiveValue, context::Context)
    w = value.conditional
    if w isa NamedTuple
        @printf("\nApproximated value of unconditional welfare:  %10.8f\n", value.unconditional)
        @printf("\nApproximated value of conditional welfare:\n")
        @printf("    - with initial Lagrange multipliers set to 0: %10.8f\n", w.zero_initial_multiplier)
        @printf("    - with initial Lagrange multipliers set to steady state: %10.8f\n\n", w.steady_initial_multiplier)
    elseif context.modfileinfo.has_ramsey_model
        @printf("\nSimulated value of unconditional welfare:  %10.8f\n", value.unconditional)
        @printf("\nSimulated value of conditional welfare:  %10.8f\n", w)
    elseif is_discretionary_policy(context)
        @printf("\nApproximated value of unconditional welfare with discretionary policy:  %10.8f\n", value.unconditional)
        @printf("\nApproximated value of conditional welfare with discretionary policy: %10.8f\n", w)
    else
        @printf("\nApproximated value of unconditional welfare:  %10.8f\n", value.unconditional)
        @printf("\nApproximated value of conditional welfare: %10.8f\n", w)
    end
    return nothing
end

"""
    ramsey_policy!(context, field)

The deprecated `ramsey_policy` command: `ramsey_model` (the preprocessor transforms the model for both), then `stoch_simul`
with the same options and variable list, then `evaluate_planner_objective`, as the driver file of MATLAB Dynare 7.2.
"""
function ramsey_policy!(context::Context, field::Dict{String,Any})
    @warn "The 'ramsey_policy' statement is deprecated. Please use 'ramsey_model', 'stoch_simul', and 'evaluate_planner_objective' instead."
    options = get(field, "options", Dict{String,Any}())
    ramsey_model!(context, Dict{String,Any}("options" => filter(p -> p.first == "instruments", options)))
    stoch_simul!(context, Dict{String,Any}("options" => filter(p -> p.first != "instruments", options),
                                           "symbol_list" => get(field, "symbol_list", String[])))
    return evaluate_planner_objective!(context, Dict{String,Any}())
end
