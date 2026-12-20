# OccBin commands: occbin_constraints, shocks(surprise), occbin_setup, occbin_solver.
# Ported from Dynare 7.2: the driver code the preprocessor writes for these statements,
# matlab/+occbin/setup.m, set_default_options.m and solver.m (Dynare Team, GPL-3+).

"""
    occbin_constraints!(context, field)

Handles the `occbin_constraints` block: stores the constraints, finds each constraint's switch
parameter `occbin_<name>_bind` (added by the preprocessor), compiles the constraint function
and sets the default solver options (MATLAB: `occbin.set_default_options` in the driver).
"""
function occbin_constraints!(context::Context, field::Dict{String, Any})
    symboltable = context.symboltable
    model = context.models[1]
    constraints = OccbinConstraint[]
    for c in field["constraints"]
        name = c["name"]
        for k in ("error_bind", "error_relax")
            isempty(get(c, k, "")) ||
                error("occbin_constraints: the $(k) option (constraint '$name') is not supported yet")
        end
        pname = "occbin_$(name)_bind"
        (haskey(symboltable, pname) && symboltable[pname].symboltype == Parameter) ||
            error("occbin_constraints: no switch parameter $pname for constraint '$name'; " *
                  "check the bind/relax equation tags in the model block")
        push!(constraints, OccbinConstraint(name, c["bind"], c["relax"], symboltable[pname].orderintype))
    end
    1 <= length(constraints) <= 2 ||
        error("occbin_constraints: OccBin supports one or two constraints; $(length(constraints)) were declared")
    setup = context.work.occbin
    setup.constraints = constraints
    setup.difference = make_occbin_difference(constraints, symboltable)
    setup.simul = OccbinSimulOptions(endo_init = zeros(model.endogenous_nbr),
                                     exo_pos = collect(1:model.exogenous_nbr),
                                     SHOCKS = zeros(1, model.exogenous_nbr))
    return nothing
end

"""
    surprise_shocks!(context, field)

Handles a `shocks(surprise)` block (MATLAB: `M_.surprise_shocks`). Shocks of several blocks
accumulate, as in MATLAB. MATLAB's `shocks(surprise, overwrite)` replaces the earlier blocks
instead, but the preprocessor (7.0 and 7.2) leaves the `overwrite` flag out of the JSON, so
Dynare.jl can't see it: see PORTING_STATUS.md.
"""
function surprise_shocks!(context::Context, field::Dict{String, Any})
    setup = context.work.occbin
    symboltable = context.symboltable
    for s in field["surprise_shocks"]
        name = s["var"]
        (haskey(symboltable, name) && symboltable[name].symboltype == Exogenous) ||
            error("shocks(surprise): $name is not an exogenous variable")
        for v in s["values"]
            value = Float64(dynare_parse_eval(v["value"], context))
            push!(setup.surprise_shocks,
                  OccbinSurpriseShock(symboltable[name].orderintype, v["period1"]:v["period2"], value))
        end
    end
    return nothing
end

# options of occbin_setup and occbin_solver that are ported (validated against MATLAB Dynare 7.2
# in test/parity/occbin_solver); any other option raises an error
const OCCBIN_SIMUL_OPTIONS = Dict("simul.periods" => :periods,
                                  "simul.check_ahead_periods" => :check_ahead_periods)

function set_occbin_simul_options!(simul::OccbinSimulOptions, options, statement::String)
    for (k, v) in options
        # likelihood_piecewise_kalman_filter / likelihood_inversion_filter and the smoother
        # options: read by occbin_setup!
        k == "likelihood.inversion_filter" && continue
        statement == "occbin_setup" && haskey(OCCBIN_SMOOTHER_OPTIONS, k) && continue
        # the manual's option name: simul.maxit is simul_maxit, smoother.periods smoother_periods, ...
        k in OCCBIN_IGNORED_SMOOTHER_OPTIONS &&
            error("$statement: option $(replace(k, "." => "_")) is not supported (MATLAB Dynare 7.2 ignores it: " *
                  "occbin.setup doesn't copy it into options_.occbin.smoother)")
        haskey(OCCBIN_SIMUL_OPTIONS, k) ||
            error("$statement: option $(replace(k, "." => "_")) is not supported yet")
        f = OCCBIN_SIMUL_OPTIONS[k]
        setfield!(simul, f, convert(fieldtype(OccbinSimulOptions, f), v))
    end
end

# options of the OccBin smoother that matlab/+occbin/setup.m (Dynare 7.2) copies into
# options_.occbin.smoother (JSON name => OccbinSmootherOptions field). The manual also documents
# smoother_max_check_ahead_periods, smoother_first_period_occbin_update,
# smoother_max_number_of_iterations and smoother_plot, but setup.m doesn't copy them, so MATLAB
# ignores them: they raise an error here, as any other option
const OCCBIN_SMOOTHER_OPTIONS = Dict("smoother.periods" => :periods,
                                     "smoother.maxit" => :maxit,
                                     "smoother.check_ahead_periods" => :check_ahead_periods,
                                     "smoother.curb_retrench" => :curb_retrench,
                                     "smoother.periodic_solution" => :periodic_solution,
                                     "smoother.debug" => :debug,
                                     "smoother.inversion_filter" => :inversion_filter)

const OCCBIN_IGNORED_SMOOTHER_OPTIONS = ("smoother.max_check_ahead_periods", "smoother.first_period_occbin_update",
                                         "smoother.max_number_of_iterations", "smoother.plot")

function set_occbin_smoother_options!(smoother::OccbinSmootherOptions, options)
    for (k, v) in options
        haskey(OCCBIN_SMOOTHER_OPTIONS, k) || continue
        f = OCCBIN_SMOOTHER_OPTIONS[k]
        setfield!(smoother, f, convert(fieldtype(OccbinSmootherOptions, f), v))
    end
end

"""
    check_no_occbin(context, what)

Raises an error if the model has OccBin constraints: once an `occbin_constraints` block exists,
MATLAB Dynare's estimation and smoother switch to OccBin filters (`options_.occbin.likelihood.status`
and `options_.occbin.smoother.status`, matlab/+occbin/set_default_options.m), which Dynare.jl
doesn't have yet.
"""
check_no_occbin(context::Context, what::String) =
    isempty(context.work.occbin.constraints) ||
        error("$what with OccBin (occbin_constraints) is not supported yet")

function check_occbin_constraints(context::Context, statement::String)
    isempty(context.work.occbin.constraints) &&
        error("$statement: no occbin_constraints block has been declared")
end

"""
    occbin_setup!(context, field)

Handles `occbin_setup`. Ported from matlab/+occbin/setup.m (Dynare 7.2): sets the given options
(the others keep their values, as MATLAB's occbin.set_option) and builds the shock sequence from
the `shocks(surprise)` blocks (only the shocks that are nonzero in some period are kept, as
`exo_pos`).
"""
function occbin_setup!(context::Context, field::Dict{String, Any})
    check_occbin_constraints(context, "occbin_setup")
    setup = context.work.occbin
    options = get(field, "options", Dict{String, Any}())
    set_occbin_simul_options!(setup.simul, options, "occbin_setup")
    set_occbin_smoother_options!(setup.smoother, options)
    # likelihood_inversion_filter / likelihood_piecewise_kalman_filter (the preprocessor writes
    # likelihood.inversion_filter true / false); without either, the filter set before is kept
    haskey(options, "likelihood.inversion_filter") &&
        (setup.inversion_filter = options["likelihood.inversion_filter"] == true)
    if !isempty(setup.surprise_shocks)
        temp = zeros(maximum(last(s.periods) for s in setup.surprise_shocks), context.models[1].exogenous_nbr)
        for s in setup.surprise_shocks
            temp[s.periods, s.exo_id] .= s.value
        end
        shock_index = [!all(temp[:, j] .== 0) for j in axes(temp, 2)]
        setup.simul.SHOCKS = temp[:, shock_index]
        setup.simul.exo_pos = findall(shock_index)
    end
    return nothing
end

const OCCBIN_ERROR_MESSAGES = Dict(
    310 => "the OccBin solver loops between two regimes",
    311 => "the OccBin solver did not converge (increase simul_maxit)",
    312 => "a constraint binds at the end of the OccBin horizon (increase simul_periods or simul_check_ahead_periods)",
    313 => "the OccBin solver ran into an infinite loop of guessed regimes",
)

"""
    occbin_solve(context)

Ported from matlab/+occbin/solver.m (Dynare 7.2): computes the steady state and the first-order
solution of the reference regime (all switch parameters as calibrated), the regime matrices,
and runs the one- or two-constraint solver with the current options. Returns an
`OccbinSolution` (paths in deviations from the steady state).
"""
function occbin_solve(context::Context)
    setup = context.work.occbin
    results = context.results.model_results[1]
    ws = DynamicWs(context, order = 1)
    compute_stoch_simul!(context, ws, ComputeStochSimulWs(context), context.work.params,
                         StochSimulOptions(Dict{String, Any}()); variance_decomposition = false)
    DM = OccbinDM(context, setup.constraints)
    ys = copy(results.trends.endogenous_steady_state)
    if length(setup.constraints) == 1
        return occbin_solve_one_constraint(DM, setup.difference, context.work.params, ys, setup.simul)
    else
        return occbin_solve_two_constraints(DM, setup.difference, context.work.params, ys, setup.simul)
    end
end

"""
    occbin_solver!(context, field)

Handles `occbin_solver`: sets its options (they persist, as in MATLAB), solves, and stores the
results in `context.results.model_results[1].occbin.simul` (MATLAB: `oo_.occbin.simul`).
"""
function occbin_solver!(context::Context, field::Dict{String, Any})
    check_occbin_constraints(context, "occbin_solver")
    setup = context.work.occbin
    set_occbin_simul_options!(setup.simul, get(field, "options", Dict{String, Any}()), "occbin_solver")
    solution = occbin_solve(context)
    solution.error_flag == 0 ||
        error("occbin_solver: " * get(OCCBIN_ERROR_MESSAGES, solution.error_flag, "error $(solution.error_flag)"))
    ys = copy(context.results.model_results[1].trends.endogenous_steady_state)
    linear = setup.simul.piecewise_only ? solution.linear : solution.linear .+ transpose(ys)
    context.results.model_results[1].occbin.simul =
        OccbinSimulResults(solution.piecewise .+ transpose(ys), linear, ys, copy(setup.simul.exo_pos),
                           copy(setup.simul.SHOCKS), solution)
    return nothing
end
