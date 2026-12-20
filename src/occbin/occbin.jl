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

"""
    matlab_int2str(v)

MATLAB's `int2str` of an integer row vector: each entry right-aligned in a field of
(number of digits of the largest magnitude, plus one for a minus sign) + 2 characters, the
leading blanks removed (`int2str([0 1 0])` is `"0  1  0"`, `int2str([1 5 12])` is `"1   5  12"`).
"""
function matlab_int2str(v::AbstractVector)
    x = round.(Int, v)
    m = maximum(abs, x; init = 0)
    d = m == 0 ? 1 : ndigits(m)
    any(<(0), x) && (d += 1)
    return lstrip(join(lpad(string(k), d + 2) for k in x))
end

"""
    occbin_write_regimes!(context, field)

Handles `occbin_write_regimes` (preprocessor statement `occbin_write_regimes_xls`). Ported from
matlab/+occbin/write_regimes_to_xls.m (Dynare 7.2), except that it writes a **CSV** file, not an
Excel one: `<model folder>/output/<filename>.csv` (Dynare.jl's output folder; MATLAB writes
`<model>/Output/<filename>.xls`, sheet `Regimes`). Columns `time`, `regime_sequence`,
`starting_period_of_regime` (with two constraints `regime_sequence_1`, `starting_period_of_regime_1`,
`regime_sequence_2`, `starting_period_of_regime_2`), the sequences as MATLAB's `int2str` writes
them. Options (they persist from one call to the next, as MATLAB's `options_`): `simul` (the
default) or `smoother` (the regime history of `occbin_solver` or of the OccBin smoother),
`filename` (default `<model>_occbin_regimes`), `periods`: as in MATLAB's code (not as its manual
says), the list of time labels of the rows, row k holding the regime of the k-th element of the
history (`periods = 10` writes one row, time 10, with the regime of period 1).
"""
function occbin_write_regimes!(context::Context, field::Dict{String, Any})
    check_occbin_constraints(context, "occbin_write_regimes")
    setup = context.work.occbin
    fname = basename(context.modfileinfo.modfilepath)
    wr = setup.write_regimes
    haskey(wr, "type") || (wr["type"] = "simul")
    haskey(wr, "filename") || (wr["filename"] = fname * "_occbin_regimes")
    haskey(wr, "periods") || (wr["periods"] = Int[])
    for (k, v) in get(field, "options", Dict{String, Any}())
        if k == "write_regimes.type"
            wr["type"] = String(v)
        elseif k == "write_regimes.filename"
            wr["filename"] = String(v)
        elseif k == "write_regimes.periods"
            wr["periods"] = collect(Int, v isa AbstractVector ? v : [v])
        else
            error("occbin_write_regimes: option $(replace(k, "write_regimes." => "")) is not supported yet")
        end
    end
    occbin = context.results.model_results[1].occbin
    type = lowercase(wr["type"])
    regime_history = if type == "simul"
        occbin.simul === nothing && error("write_regimes_to_xls: the required field does not exist (no occbin_solver results)")
        occbin.simul.solution.regime_history
    elseif type == "smoother"
        occbin.smoother === nothing && error("write_regimes_to_xls: the required field does not exist (no OccBin smoother results)")
        occbin.smoother.regime_history
    else
        error("write_regimes_to_xls: output type can only be simul or smoother.")
    end
    T = isempty(wr["periods"]) ? collect(1:length(regime_history)) : wr["periods"]
    nc = length(regime_history[1].regime)
    header = nc == 1 ? ["time", "regime_sequence", "starting_period_of_regime"] :
             ["time", "regime_sequence_1", "starting_period_of_regime_1", "regime_sequence_2", "starting_period_of_regime_2"]
    path = mkpath(joinpath(context.modfileinfo.modfilepath, "output"))
    filename = joinpath(path, wr["filename"] * ".csv")
    isfile(filename) && rm(filename)
    open(filename, "w") do io
        println(io, join(header, ","))
        for (tp, time) in enumerate(T)
            r = regime_history[tp]
            cells = String[string(time)]
            for c in 1:nc
                push!(cells, "\"" * matlab_int2str(Int.(r.regime[c])) * "\"", "\"" * matlab_int2str(r.regimestart[c]) * "\"")
            end
            println(io, join(cells, ","))
        end
    end
    return nothing
end
