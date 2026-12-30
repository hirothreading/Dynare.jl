# Optimal simple rules: the commands osr and osr_params, the blocks optim_weights and osr_params_bounds.
#
# Ported from MATLAB Dynare 7.2 (Dynare Team, GPL-3): matlab/+osr/run.m, matlab/+osr/objective.m,
# matlab/+osr/get_variance_of_endogenous_variables.m, and the simulated annealing, csminwel, simplex, CMA-ES and SolvOpt branches (2, 4, 8,
# 9 and 101) of matlab/optimization/dynare_minimize_objective.m. The optimizers are simulated_annealing, csminwel1,
# simplex_optimization_routine, cmaes and solvopt (src/estimation: simulated_annealing.jl, csminwel.jl, simplex.jl, cmaes.jl, solvopt.jl), the
# welfare stochastic_welfare (src/optimal_policy.jl).

"""
    OsrState

What the statements of `osr` share (`context.workspaces[:osr]`), MATLAB's `M_.osr` and the options that stay in `options_` from
one command to the next: the indices of the parameters of `osr_params` (`parameters`), their `bounds` (`nothing` without an
`osr_params_bounds` block), the `weights` of `optim_weights` (as given: not made symmetric) and the variables of the block
(`variables`), `opt_algo`, `maxit`, `tolf`, `optim` (MATLAB's `options_.optim_opt`), `silent_optimizer`. `rng` is the source of the
random numbers of csminwel and simulated annealing, which MATLAB takes from its global stream: a second command goes on where the first
one stopped; `seed` is the seed it was made from ([`matlab_uniform_stream!`](@ref)). The draws of CMA-ES come from Julia's default
generator, see [`osr!`](@ref).
"""
Base.@kwdef mutable struct OsrState
    parameters::Vector{Int} = Int[]
    bounds::Union{Nothing, Matrix{Float64}} = nothing
    weights::Matrix{Float64} = zeros(0, 0)
    variables::Vector{Int} = Int[]
    opt_algo::Union{Int, String} = 4
    maxit::Union{Nothing, Int} = nothing
    tolf::Union{Nothing, Float64} = nothing
    optim::String = ""
    silent_optimizer::Bool = false
    analytic_derivation::Bool = false
    analytic_derivation_mode::Int = 0
    rng::MatlabTwister = MatlabTwister(0)
    seed::Int = 0
end

osr_state(context::Context) = get!(() -> OsrState(), context.workspaces, :osr)::OsrState

# a number of the JSON, which writes them as expressions (and the infinite ones as MATLAB does)
osr_number(context::Context, s::AbstractString) =
    Float64(dynare_parse_eval(replace(String(s), r"\binf\b"i => "Inf", r"\bnan\b"i => "NaN"), context))
osr_number(context::Context, x::Real) = Float64(x)

function osr_symbol(context::Context, name::AbstractString, type::SymbolType, statement)
    symbol = get(context.symboltable, name, nothing)
    (symbol !== nothing && symbol.symboltype == type) ||
        error("$statement: $name is not $(type == Parameter ? "a parameter" : "an endogenous variable")")
    return symbol.orderintype
end

"""
    osr_params!(context, field)

The `osr_params` command: the parameters that `osr` chooses. It replaces those of an earlier one.
"""
function osr_params!(context::Context, field::AbstractDict)
    osr_state(context).parameters = Int[osr_symbol(context, p, Parameter, "osr_params") for p in field["symbol_list"]]
    return nothing
end

"""
    optim_weights!(context, field)

The `optim_weights` block: the weights of the variances (`name value`) and covariances (`name1, name2 value`) in the objective
of `osr`. It replaces those of an earlier block. As in MATLAB (`M_.osr.variable_weights`), the weight of a pair goes to one of
the two symmetric elements only.
"""
function optim_weights!(context::Context, field::AbstractDict)
    state = osr_state(context)
    n = context.models[1].endogenous_nbr
    state.weights = zeros(n, n)
    state.variables = Int[]
    for w in field["weights"]
        names = haskey(w, "name") ? (w["name"], w["name"]) : (w["name1"], w["name2"])
        i, j = (osr_symbol(context, v, Endogenous, "optim_weights") for v in names)
        state.weights[i, j] = osr_number(context, w["value"])
        append!(state.variables, (i, j))
    end
    return nothing
end

"""
    osr_params_bounds!(context, field)

The `osr_params_bounds` block: lower and upper bounds of the parameters of `osr_params` (which must come first), infinite for those
that the block leaves out. Only `opt_algo = 2` (simulated annealing) and 9 (CMA-ES) use them; `osr` rejects them with csminwel, the simplex
and SolvOpt, which have no bounds. As in MATLAB they stay, by position, when a later `osr_params` names other parameters.
"""
function osr_params_bounds!(context::Context, field::AbstractDict)
    state = osr_state(context)
    bounds = repeat([-Inf Inf], length(state.parameters))
    for b in field["bounds"]
        # MATLAB ignores a parameter that isn't in osr_params
        k = findfirst(==(osr_symbol(context, b["parameter"], Parameter, "osr_params_bounds")), state.parameters)
        k === nothing && (@warn "osr_params_bounds: $(b["parameter"]) is not in osr_params: its bounds are ignored"; continue)
        bounds[k, :] = [osr_number(context, x) for x in b["bounds"]]
    end
    state.bounds = bounds
    return nothing
end

#############################################################################################
# The objective
#############################################################################################

"""
    osr_variance(dr, Σ, ivar; qz_criterium) -> vx

The covariance matrix of the variables `ivar` (positions in the order of the decision rule) at order 1, `Inf` in the rows and
columns of the nonstationary ones. Ported from matlab/+osr/get_variance_of_endogenous_variables.m (Dynare 7.2).

Difference from MATLAB: there a variable is stationary when *any* of its loadings on the unit-root vectors is zero, so that with
two unit roots or more a variable that depends on one of them gets a finite variance. Here all its loadings must be zero, as in the
theoretical moments of `stoch_simul`.
"""
function osr_variance(dr::StochSimulDecisionRule, Σ::AbstractMatrix{Float64}, ivar::Vector{Int}; qz_criterium::Float64 = 1 + 1e-6)
    srows = dr.nstatic .+ (1:dr.nspred)
    A = dr.ghx[srows, :]
    B = dr.ghu[srows, :]
    Q = B*Σ*B'
    ghx = dr.ghx[ivar, :]
    ghu = dr.ghu[ivar, :]
    if dr.nspred == 1
        # lyapunov_symm.m solves a scalar equation without a test for a unit root
        V = Q ./ (1 - A[1, 1]*A[1, 1])
        stationary = collect(eachindex(ivar))
    else
        V, U = lyapunov_symmetric_unit_roots(A, Q; qz_criterium = qz_criterium)
        stationary = size(U, 2) == 0 ? collect(eachindex(ivar)) :
                     findall(r -> all(x -> abs(x) < SCHUR_VEC_TOL, r), eachrow(ghx*U))
    end
    vx = fill(Inf, length(ivar), length(ivar))
    gx, gu = ghx[stationary, :], ghu[stationary, :]
    vx[stationary, stationary] = gx*V*gx' + gu*Σ*gu'
    return vx
end

# the error code and the penalty of osr.objective for an exception of the solution of the model (resol.m), or nothing for an
# exception that isn't a failure of the model at this point
function osr_failure(e, context::Context, options::StochSimulOptions)
    finite(x) = isfinite(x) ? x : 0.1
    if e isa DynareSteadyStateError
        # evaluate_steady_state_file.m tests the residuals above the tolerance before the NaN ones
        info = e.info == 22 && steadystate_flag(context) == 2 && any(r -> abs(r) > current_solve_tolf(context), e.residuals) ? 19 : e.info
        info == 20 && isnan(e.info2) && (info = 22)
        info in (19, 20, 21) && return info, finite(e.info2)
        info == 23 && return info, 0.0   # MATLAB's info(2) is computed from the parameters before the block: real
        return info, 0.1
    elseif e isa UnstableSystemException || e isa UndeterminateSystemException
        qz_criterium = options.LRE_options.generalized_schur.criterium
        model = context.models[1]
        code, p = blanchard_kahn_penalty(context.results.model_results[1].linearrationalexpectations.eigenvalues,
                                         model.n_fwrd + model.n_both; qz_criterium = qz_criterium)
        code != 0 && return code, finite(p)
        rc = blanchard_kahn_rcond(context; qz_criterium = qz_criterium)
        return 5, rc > 0 ? finite(-log(rc)) : 0.1
    elseif e isa RankConditionException
        return 5, e.rcond > 0 ? finite(-log(e.rcond)) : 0.1
    elseif e isa LRE.QZZeroEigenvalueException
        return 7, 0.1
    elseif e isa ComplexJacobianError
        return 6, finite(e.info2)
    elseif e isa ComplexPlannerObjectiveError
        return 176, 0.1
    elseif e isa LinearAlgebra.LAPACKException || e isa LinearAlgebra.SingularException || e isa DomainError ||
           (e isa ArgumentError && occursin(r"NaN|Inf", e.msg))
        # NaN or Inf in the derivatives of the model
        return 8, 0.1
    elseif e isa ErrorException && startswith(e.msg, "Cycle reduction")
        return 400, 0.1
    end
    return nothing
end

"""
    osr_objective(context, options; order = options.order) -> f

The objective of `osr`: `f(x) -> (loss, info1, info4, vx)`, with the outputs of matlab/+osr/objective.m (Dynare 7.2) at the values
`x` of the parameters of `osr_params`. With `optim_weights` the loss is the weighted sum of the variances and covariances `vx` of the
variables of the block at order 1; with a `planner_objective` it is minus the unconditional welfare
([`stochastic_welfare`](@ref)) at `order`. Where the model has no solution, or the loss is infinite (code 174), NaN (175)
or complex (176), the loss is 1e8, `info1` MATLAB's error code and `info4` its penalty, which csminwel adds to the value it
came from. `options`: the options of `stoch_simul`.

Every evaluation starts from the parameters and the steady state that `context` has when `f` is made, as MATLAB's. An evaluation
changes them: [`osr!`](@ref) sets them again at the end.
"""
function osr_objective(context::Context, options::StochSimulOptions; order::Int = options.order)
    state = osr_state(context)
    model = context.models[1]
    params = context.work.params
    results = context.results.model_results[1]
    planner = haskey(context.workspaces, :planner_objective)
    params0 = copy(params)
    start = mode_search_steady_state_start(context)
    ws = StochSimulWs(context, order).dynamicws
    css_ws = ComputeStochSimulWs(context)
    qz_criterium = options.LRE_options.generalized_schur.criterium
    variables = sort(unique(state.variables))
    # the zero weights don't count, even for an infinite variance (MATLAB: a sparse matrix)
    weights = planner ? zeros(0, 0) : state.weights[variables, variables]
    weighted = findall(!iszero, weights)
    empty_vx = zeros(0, 0)
    failure(info1, info4) = (1e8, info1, info4, empty_vx)
    first_evaluation = true
    return function (x::AbstractVector{Float64})
        copyto!(params, params0)
        params[state.parameters] = x
        reset_steady_state_start!(context, start)
        # the messages of the welfare: once
        io = first_evaluation ? stdout : devnull
        first_evaluation = false
        vx = empty_vx
        loss = try
            compute_stoch_simul!(context, ws, css_ws, params, options; variance_decomposition = false)
            G = order == 1 || length(results.solution_derivatives) < 2 ? [results.linearrationalexpectations.g1] :
                results.solution_derivatives
            dr = StochSimulDecisionRule(model, G, length(G), copy(results.trends.endogenous_steady_state))
            if options.loglinear
                nonpositive = filter(<(1e-16), dr.ys)
                isempty(nonpositive) || return failure(26, sum(abs2, nonpositive))
                loglinear_decision_rule!(dr, model)
            end
            if planner
                -stochastic_welfare(context, dr, order, options, planner_discount_factor(context; io = io), nothing; io = io).unconditional
            else
                vx = osr_variance(dr, model.Sigma_e, dr.inv_order_var[variables]; qz_criterium = qz_criterium)
                sum(k -> weights[k]*vx[k], weighted; init = 0.0)
            end
        catch e
            info = osr_failure(e, context, options)
            info === nothing && rethrow()
            return failure(info...)
        end
        isinf(loss) && return (1e8, 174, 0.1, vx)
        isnan(loss) && return (1e8, 175, 0.1, vx)
        return (loss, 0, 0.0, vx)
    end
end

"""
    osr_gradient(context, options, mode) -> g

The gradient of the objective of `osr` with `optim_weights`: `g(x) -> (gradient, false)`, the weighted sum of the derivatives of the variances and covariances
with respect to the parameters of `osr_params` (`NaN` where the model has no solution, as MATLAB). Ported from the `analytic_derivation` part of
matlab/+osr/objective.m and the order 1 of matlab/+pruned_SS/pruned_state_space_system.m (Dynare 7.2). `mode`: [`params_derivs`](@ref).

Difference: MATLAB's objective with this option is the weighted sum of the second moments about zero, `Var(y) + E(y) E(y)'`, and not of the variances as without
it. Here the option leaves the objective as it is, and this is its gradient.
"""
function osr_gradient(context::Context, options::StochSimulOptions, mode::Int)
    state = osr_state(context)
    model = context.models[1]
    results = context.results.model_results[1]
    start = mode_search_steady_state_start(context)
    f = osr_objective(context, options; order = 1)
    qz_criterium = options.LRE_options.generalized_schur.criterium
    variables = sort(unique(state.variables))
    weights = state.weights[variables, variables]
    parameters = Vector{Int}(state.parameters)
    return function (x::AbstractVector{Float64})
        loss, info1, _, vx = f(x)
        info1 == 0 || return fill(NaN, length(x)), false
        dr = StochSimulDecisionRule(model, [results.linearrationalexpectations.g1], 1, copy(results.trends.endogenous_steady_state))
        d = params_derivs(context, parameters; mode = mode, dr = dr, options = options, steady_state_start = start)
        states = dr.nstatic .+ (1:dr.nspred)
        rows = dr.inv_order_var[variables]
        Σ = model.Sigma_e
        A, B = dr.ghx[states, :], dr.ghu[states, :]
        # the variances of the stationary part of the states, as osr_variance
        lyapunov(D) = dr.nspred == 1 ? D ./ (1 - A[1, 1]^2) : first(lyapunov_symmetric_unit_roots(A, D; qz_criterium = qz_criterium))
        V = lyapunov(B*Σ*B')
        gx, gu = dr.ghx[rows, :], dr.ghu[rows, :]
        g = map(eachindex(parameters)) do k
            dA, dB = d.dghx[states, :, k], d.dghu[states, :, k]
            dgx, dgu = d.dghx[rows, :, k], d.dghu[rows, :, k]
            E = dA*V*A' + dB*Σ*B'
            dV = lyapunov(E + E')
            S = dgx*V*gx' + dgu*Σ*gu'
            dvx = S + S' + gx*dV*gx'
            sum(weights[i]*dvx[i] for i in eachindex(weights) if weights[i] != 0; init = 0.0)
        end
        return g, false
    end
end

#############################################################################################
# The command
#############################################################################################

# the optimizers of dynare_minimize_objective.m that Dynare.jl's osr doesn't have
const OSR_OPTIMIZERS = Dict(
    1 => "fmincon, of MATLAB's Optimization Toolbox",
    3 => "fminunc, of MATLAB's Optimization Toolbox",
    7 => "fminsearch, of MATLAB",
    12 => "particleswarm, of MATLAB's Global Optimization Toolbox",
    102 => "simulannealbnd, of MATLAB's Global Optimization Toolbox")

# the value of a number after MATLAB's num2str, through which run.m passes maxit and tolf
function matlab_num2str_value(x::Real)
    (isinteger(x) || !isfinite(x)) && return Float64(x)
    digits = clamp(floor(Int, log10(abs(x))) + 5, 5, 16)
    return parse(Float64, Printf.format(Printf.Format("%.$(digits)g"), Float64(x)))
end

# the options that `parse` (of the estimation command) reads in optim, with the name of this command in its messages
function osr_optim_options(parse)
    return try
        parse()
    catch e
        e isa ErrorException || rethrow()
        error(replace(e.msg, "estimation: optim" => "osr: optim", "estimated parameters" => "parameters of osr_params"))
    end
end

# MATLAB prints the iterations by default (options_.csminwel.verbosity = 1, options_.simplex.verbosity = 2); `given`: the
# value of verbosity in optim
function osr_verbose(state::OsrState, given::Bool)
    in_optim = !isempty(state.optim) && any(p -> p.first == "verbosity", read_key_value_string(state.optim))
    return !state.silent_optimizer && (!in_optim || given)
end

# the options of csminwel for osr: those of the csminwel branch of dynare_minimize_objective.m
function osr_csminwel_options(state::OsrState, n::Int)
    o = osr_optim_options(() -> csminwel_options_from_optim(state.optim, n))
    return CsminwelOptions(H0 = o.H0, crit = o.crit, nit = o.nit, method = o.method, epsilon = o.epsilon, verbose = osr_verbose(state, o.verbose))
end

# the options of the simplex for osr: those of the branch 8 of dynare_minimize_objective.m
function osr_simplex_options(state::OsrState)
    o = osr_optim_options(() -> simplex_options_from_optim(state.optim))
    return SimplexOptions(tolerance_x = o.tolerance_x, tolerance_f = o.tolerance_f, maxiter = o.maxiter, maxfcall = o.maxfcall,
                          maxfcallfactor = o.maxfcallfactor, delta_factor = o.delta_factor, verbose = osr_verbose(state, o.verbose))
end

# the options of CMA-ES for osr: those of the branch 9 of dynare_minimize_objective.m
osr_cmaes_options(state::OsrState) = cmaes_options_from_optim(state.optim; silent_optimizer = state.silent_optimizer, command = "osr")
# CMA-ES with the bounds of osr_params_bounds, called as the other optimizers
osr_cmaes(bounds) = (f, x0, options; rng) -> cmaes(f, x0, bounds, options; rng = rng)

# simulated annealing: the options of the branch 2 of dynare_minimize_objective.m, and the routine with the bounds, called as the others
osr_annealing_options(state::OsrState) =
    annealing_options_from_optim(state.optim; silent_optimizer = state.silent_optimizer, command = "osr")
osr_annealing(bounds, names, huge_number) = (f, x0, options; rng) ->
    simulated_annealing(f, x0, annealing_bounds(bounds, length(x0), huge_number)..., options; rng = rng, names = names)

# SolvOpt: the options of the branch 101; it draws no random number
osr_solvopt_options(state::OsrState) = solvopt_options_from_optim(state.optim; silent_optimizer = state.silent_optimizer, command = "osr")
osr_solvopt(f, x0, options; rng, gradient = nothing) = solvopt(f, x0, options; gradient = gradient)

# the objective as each optimizer sees osr.objective, which always returns the exit flag 1. MATLAB's csminwel never stops with "Bad
# initial parameter": the penalty of the first evaluation is given as a value
function osr_csminwel_objective(f)
    first_evaluation = true
    return function (x)
        fx, i1, i4, vx = f(x)
        if first_evaluation && i1 != 0
            fx, i1, i4 = 1e8 + i4, 0, 0.0
        end
        first_evaluation = false
        return fx, i1, i4, vx
    end
end
# the simplex uses the value alone: 1e8 where the model has no solution, without the penalty (so do CMA-ES, simulated annealing and
# SolvOpt, which take the first output of the objective)
osr_simplex_objective(f) = x -> (f(x)[1], true)

"""
    osr!(context, field; minimize = nothing, cmaes_rng = Random.default_rng(), kwargs...)

The `osr` command: the values of the parameters of `osr_params` that minimize the weighted variances of `optim_weights` (order 1),
or maximize the unconditional welfare of the `planner_objective`; then the parameters are set to them and `stoch_simul` runs
with the same options and variables. Ported from matlab/+osr/run.m (Dynare 7.2). The results are in
`context.results.model_results[1].osr` ([`OsrResults`](@ref)) and in those of `stoch_simul`.

Options: those of `stoch_simul`, and `opt_algo` (4, csminwel, the default; 2, simulated annealing; 8, Dynare's simplex; 9, CMA-ES; 101,
SolvOpt, for two parameters or more; only 2 and 9 accept an `osr_params_bounds` block, the others raise an error), `optim`, `maxit` and `tolf` (deprecated; with csminwel only), `silent_optimizer`, `huge_number`. Once given they hold for the next `osr` commands, as in MATLAB, and so does `order`:
without it, the order is that of the last `osr` or `stoch_simul`, or 2, which `optim_weights` doesn't accept.
With `analytic_derivation` (`optim_weights` only) csminwel and SolvOpt get the analytic gradient ([`osr_gradient`](@ref)), from the derivatives of the solution of
the mode `analytic_derivation_mode` ([`params_derivs`](@ref)); 2, 8 and 9 don't use a gradient. The option changes the gradient
only: in MATLAB it also adds the products of the steady states to the variances in the objective. The preprocessor turns `planner_discount` into
the value of the parameter `optimal_policy_discount_factor`.

As in MATLAB a start where the model has no solution is not an error: the optimizer starts from the penalty (1e8 and more). MATLAB
doesn't report it (its test can't succeed); here a warning does.

CMA-ES minimizes the loss itself (1e8 without a solution, no penalty). Its random draws come from `cmaes_rng`, by default Julia's
default generator, which every run of a `.mod` file seeds and `set_dynare_seed` changes: the same file gives the same result. They are
not MATLAB's (its `randn` can't be reproduced), and a csminwel search or simulated annealing later in the same file doesn't see that MATLAB's
stream moved. Simulated annealing and SolvOpt minimize the loss itself too. The draws of simulated annealing are MATLAB's
([`matlab_uniform_stream!`](@ref)); without an `osr_params_bounds` block its bounds are plus and minus `huge_number`.

`minimize(f, x0, options; rng)` replaces the optimizer (used by the parity tests to replay MATLAB's search; they give CMA-ES MATLAB's
draws with `cmaes_rng`); the other keywords go to `stoch_simul`.
"""
function osr!(context::Context, field::AbstractDict; minimize = nothing, cmaes_rng = Random.default_rng(), kwargs...)
    is_discretionary_policy(context) && error_with_discretionary_policy("osr")
    context.modfileinfo.has_ramsey_model && error("osr: not supported by Dynare.jl in a model with ramsey_model")
    ensure_model_functions!(context)
    model = context.models[1]
    params = context.work.params
    results = context.results.model_results[1]
    state = osr_state(context)
    options = persistent_noprint!(context, get(field, "options", Dict{String, Any}()))
    display = !current_noprint(context)
    planner = haskey(context.workspaces, :planner_objective)
    model.exogenous_deterministic_nbr > 0 && error("osr: varexo_det is not supported by Dynare.jl")

    # the options of osr; the others are those of stoch_simul
    haskey(options, "analytic_derivation") && (state.analytic_derivation = pop!(options, "analytic_derivation") in (true, 1))
    haskey(options, "analytic_derivation_mode") && (state.analytic_derivation_mode = Int(pop!(options, "analytic_derivation_mode")))
    analytic = state.analytic_derivation
    haskey(options, "osr.opt_algo") && (state.opt_algo = osr_opt_algo(pop!(options, "osr.opt_algo")))
    haskey(options, "osr.maxit") && (state.maxit = Int(pop!(options, "osr.maxit")))
    haskey(options, "osr.tolf") && (state.tolf = Float64(pop!(options, "osr.tolf")))
    haskey(options, "optim_opt") && (state.optim = String(pop!(options, "optim_opt")))
    haskey(options, "silent_optimizer") && (state.silent_optimizer = pop!(options, "silent_optimizer") in (true, 1))
    haskey(options, "huge_number") && (context.workspaces[:huge_number] = Float64(pop!(options, "huge_number")))
    last_order = results.stoch_simul.options_order
    order = Int(get!(options, "order", last_order > 0 ? last_order : 2))
    ss_options = StochSimulOptions(options; symbol_list = get(field, "symbol_list", String[]))
    check_stoch_simul_options(ss_options)

    # the tests of run.m, in its order
    if !planner
        order == 1 || error("OSR: OSR without planner_objective only supports order=1.")
        isempty(state.weights) && error("osr: there is neither an optim_weights block nor a planner_objective")
        any(isinf, state.weights) && error("OSR: At least one of the optim_weights is infinite.")
    elseif analytic
        error("OSR: analytic_derivation is only available at order=1 with optim_weights.")
    end
    if analytic
        state.analytic_derivation_mode in (0, 1, -1, -2) ||
            error("osr: analytic_derivation_mode = $(state.analytic_derivation_mode): the modes are 0, 1, -1 and -2")
        ss_options.loglinear && error("osr: the option loglinear is not supported by Dynare.jl with analytic_derivation")
    end
    planner && ss_options.loglinear && error("osr: the option loglinear is not supported by Dynare.jl with a planner_objective")
    isempty(state.parameters) && error("osr: there is no osr_params")
    # with a planner_objective the welfare has this limit
    planner && order > 2 &&
        error("osr: order = $order is not supported by Dynare.jl yet with a planner_objective (evaluate_planner_objective needs order 1 or 2)")
    display && println("\nOPTIMAL SIMPLE RULE")
    # MATLAB: `~M_.lead_lag_incidence(M_.maximum_lag+1,:) > 0`, true only when no variable at all is current
    all(iszero, view(model.lead_lag_incidence, model.maximum_endo_lag + 1, :)) &&
        error("OSR: Error in model specification: some variables don't appear as current")
    model.maximum_lead == 0 && error("OSR: Backward or static model: no point in using OSR")
    model.exogenous_nbr == 0 &&
        error("stoch_simul: does not support having no varexo in the model. As a workaround you could define a dummy exogenous variable.")
    any(isnan, params[state.parameters]) &&
        error("OSR: At least one of the initial parameter values for osr_params is NaN")
    if state.maxit !== nothing || state.tolf !== nothing
        @warn "OSR: The use of maxit and tolf is now deprecated. Please use the optim-option instead."
        state.opt_algo == 4 ||
            error("OSR: The maxit and tolf options are not supported when not using the default opt_algo=4. Use the optim-option instead.")
        # after the keys of optim, so that these values count
        given = isempty(state.optim) ? String[] : [state.optim]
        state.maxit === nothing || push!(given, "'MaxIter',$(state.maxit)")
        state.tolf === nothing || push!(given, "'TolFun',$(matlab_num2str_value(state.tolf))")
        state.optim = join(given, ",")
    end

    params0 = copy(params)
    start = mode_search_steady_state_start(context)
    x0 = params[state.parameters]
    names = get_parameter(context.symboltable)[state.parameters]
    f = osr_objective(context, ss_options; order = order)
    result = nothing
    try
        loss, info1, info4 = f(x0)
        info1 == 0 ||
            @warn "osr: the objective can't be computed at the initial values of the parameters (MATLAB Dynare's error code $info1): " *
                  "the optimizer starts from a penalty and may not find a solution"
        display && @printf("\nOSR: Initial value of the objective function: %g \n\n", loss)
        check_osr_optimizer(state)
        stream = matlab_uniform_stream!(context)
        optimizer, objective, optimizer_options, rng =
            state.opt_algo == 2 ? (osr_annealing(state.bounds, names, current_huge_number(context)), f, osr_annealing_options(state), stream) :
            state.opt_algo == 101 ? (osr_solvopt, f, osr_solvopt_options(state), stream) :
            state.opt_algo == 9 ? (osr_cmaes(state.bounds), f, osr_cmaes_options(state), cmaes_rng) :
            state.opt_algo == 8 ? (simplex_optimization_routine, osr_simplex_objective(f), osr_simplex_options(state), stream) :
            (csminwel1, osr_csminwel_objective(f), osr_csminwel_options(state, length(x0)), stream)
        minimize === nothing && (minimize = optimizer)
        keywords = (rng = rng,)
        if analytic && state.opt_algo in (4, 101)
            # (SolvOpt stops there itself, with the exit flag -4, as in MATLAB)
            info1 == 0 || state.opt_algo == 101 || error("osr: analytic_derivation: the objective has no gradient at the initial values of the parameters (error code $info1)")
            keywords = (rng = rng, gradient = osr_gradient(context, ss_options, state.analytic_derivation_mode))
        end
        runtime = @elapsed (result = minimize(objective, x0, optimizer_options; keywords...))
        results.osr = OsrResults(objective_function = result.fval,
                                 optim_params = NamedTuple{Tuple(Symbol.(names))}(Tuple(result.x)),
                                 error_indicator = 1,
                                 optimization_info = (runtime = runtime, iterations = result.iterations, funcCount = result.fcount,
                                                      exitflag = result.retcode, message = result.message))
    finally
        copyto!(params, params0)
        reset_steady_state_start!(context, start)
    end
    # the optimum, not the last point tried
    params[state.parameters] = result.x
    if display
        data = Matrix{Any}(undef, length(x0) + 1, 2)
        data[1, :] = ["Variables", "Value"]
        for (i, (p, v)) in enumerate(zip(names, result.x))
            data[i + 1, :] = [p, v]
        end
        println()
        dynare_table(data, "OPTIMAL VALUE OF THE PARAMETERS")
        @printf("\nObjective function : %16.6g\n\n", result.fval)
    end
    stoch_simul!(context, Dict{String, Any}("options" => options, "symbol_list" => get(field, "symbol_list", String[])); kwargs...)
    results.osr.error_indicator = 0
    return results.osr
end

osr_opt_algo(v::Real) = Int(v)
osr_opt_algo(v::AbstractString) = something(tryparse(Int, v), String(v))

# the errors of run.m on opt_algo and the bounds, then those of dynare_minimize_objective.m; simulated annealing (2),
# csminwel (4), the simplex (8), CMA-ES (9) and SolvOpt (101) are the ones here
function check_osr_optimizer(state::OsrState)
    a = state.opt_algo
    a in (5, 6, 10, 11) && error("OSR: OSR does not support opt_algo=$a.")
    state.bounds === nothing || isempty(state.bounds) || a in (1, 2, 9) || a isa String ||
        error("OSR: OSR with bounds on parameters requires a constrained optimizer, i.e. opt_algo= 1,2 or 9.")
    a in (2, 4, 8, 9, 101) && return nothing
    a isa String &&
        error("osr: opt_algo = $a: an optimizer given by the name of a function is not supported by Dynare.jl (only opt_algo = 2, simulated annealing, 4, csminwel, 8, simplex, 9, CMA-ES, and 101, SolvOpt)")
    a == 13 && error("Option mode_compute=13 is available only for method_of_moments estimation.")
    haskey(OSR_OPTIMIZERS, a) || error("Optimization algorithm $a is unknown!")
    error("osr: opt_algo = $a ($(OSR_OPTIMIZERS[a])) is not supported by Dynare.jl yet (only opt_algo = 2, simulated annealing, 4, csminwel, 8, simplex, 9, CMA-ES, and 101, SolvOpt)")
end
