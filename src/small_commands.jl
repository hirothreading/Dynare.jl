# Small commands of MATLAB Dynare 7.2: `dsample`, `set_dynare_seed`, `estimated_params_bounds`,
# `estimated_params_remove`, `rplot`, `dynatype`, `dynasave` and the MATLAB commands that reach Dynare.jl
# as native lines (`histval` and `histval_file` are in initialization.jl, `save_params_and_steady_state`
# and `load_params_and_steady_state` too).
#
# Ported from MATLAB Dynare 7.2 (Dynare Team, GPL-3): matlab/dsample.m, matlab/dyn2vec.m,
# matlab/set_dynare_seed.m, matlab/set_dynare_seed_local_options.m, matlab/rplot.m, matlab/dynatype.m,
# matlab/dynasave.m, matlab/dyn_saveas.m, matlab/dynare_version.m, matlab/set_dynare_threads.m,
# matlab/accessors/set_param_value.m and set_shock_stderr_value.m, and the code the preprocessor
# writes for the estimated_params_bounds and estimated_params_remove blocks (edits of estim_params_).
# Parity test: test/parity/small_commands.

#############################################################################################
# dsample
#############################################################################################

"""
    dsample!(context, field)

`dsample INTEGER [INTEGER];` (ported from matlab/dsample.m, Dynare 7.2): sets the sample used by
[`dyn2vec`](@ref) (MATLAB's `options_.smpl`), `[1, n]` or `[n1, n2]`, stored in
`context.workspaces[:dsample]`. As MATLAB, the bounds are checked against the number of periods of
the last simulation (`options_.periods`: `stoch_simul(periods = ...)` or `perfect_foresight_setup`)
and nothing else uses the sample (in MATLAB only `dyn2vec` and `rplot` read it).
"""
function dsample!(context::Context, field::Dict{String,Any})
    s1 = Int(field["value1"])
    s2 = Int(get(field, "value2", -1))
    periods = dsample_periods(context)
    if s2 < 0
        s1 > periods && error("DSAMPLE: argument greater than number of periods")
        context.workspaces[:dsample] = [1, s1]
    else
        (s1 > periods || s2 > periods) &&
            error("DSAMPLE: one of the arguments is greater than number of periods")
        context.workspaces[:dsample] = [s1, s2]
    end
    return context.workspaces[:dsample]
end

# MATLAB's options_.periods: the periods of the last stochastic simulation, else of the last
# perfect-foresight set-up, else 0
function dsample_periods(context::Context)
    ss = context.results.model_results[1].stoch_simul
    size(ss.endo_simul, 2) > 0 && return size(ss.endo_simul, 2)
    return Int(get(context.work.perfect_foresight_setup, "periods", 0))
end

"""
    dyn2vec(context, name) -> Vector{Float64}

The simulated values of the endogenous variable `name` of the last `stoch_simul` simulation
(MATLAB's `oo_.endo_simul`), restricted to the sample set by `dsample` (ported from
matlab/dyn2vec.m, Dynare 7.2: periods `maximum_lag + smpl(1)` to `maximum_lag + smpl(2)`); all of
them without `dsample`.
"""
function dyn2vec(context::Context, name::Union{AbstractString, Symbol})
    ss = context.results.model_results[1].stoch_simul
    endo = get_endogenous(context.symboltable)
    j = findfirst(==(String(name)), endo)
    j === nothing && error("Dynare dyn2vec error: variable $name doesn't exist.")
    smpl = get(context.workspaces, :dsample, nothing)
    if smpl === nothing
        return ss.endo_simul[j, :]
    end
    ml = context.models[1].maximum_lag
    return ss.endo_simul[j, (ml + smpl[1]):(ml + smpl[2])]
end

#############################################################################################
# set_dynare_seed
#############################################################################################

"""
    DynareRandomStreams

The random-number settings of the last `set_dynare_seed` (MATLAB's `options_.DynareRandomStreams`):
`algo` (MATLAB's algorithm name) and `seed`.
"""
struct DynareRandomStreams
    algo::String
    seed::Int
end

const DYNARE_SEED_ALGORITHMS = ("mcg16807", "mlfg6331_64", "mrg32k3a", "mt19937ar", "shr3cong", "swb2712")

"""
    set_dynare_seed!(context, statement::AbstractString)
    set_dynare_seed_args!(context, a[, b])

`set_dynare_seed(INTEGER)`, `('default')`, `('clock')`, `('reset')` and `('ALGORITHM', INTEGER)`
(ported from matlab/set_dynare_seed.m and set_dynare_seed_local_options.m, Dynare 7.2, MATLAB's
stream interface). Dynare.jl seeds Julia's default random number generator (`Random.default_rng()`,
from which the simulations, IRFs and forecasts draw), so runs are reproducible; the random
numbers are not MATLAB's (different generators). As in MATLAB (global_initialization.m), every
run (`dynare`, `@dynare`) first calls `set_dynare_seed('default')`, before the statements of the
`.mod` file: two runs of the same file give the same draws, and `set_dynare_seed('clock')` in the
file gives other draws at each run. Functions called afterwards on a context don't reseed. The
settings are recorded in
`context.workspaces[:dynare_random_streams]` ([`DynareRandomStreams`](@ref)):
- `INTEGER`: algorithm `mt19937ar`, that seed;
- `'default'`: `mt19937ar`, seed 0;
- `'clock'`: `mt19937ar`, seed from the clock (MATLAB's `rem(floor(now*24*60*60), 2^32)`), not
  reproducible;
- `'reset'`: seeds again with the last algorithm and seed (the draws restart);
- `('ALGORITHM', INTEGER)`: one of `mcg16807, mlfg6331_64, mrg32k3a, mt19937ar, shr3cong,
  swb2712`, that seed (Julia's generator is seeded from the pair, so each algorithm gives other
  draws, as in MATLAB).
"""
function set_dynare_seed!(context::Context, statement::AbstractString)
    s = strip(statement)
    m = match(r"^set_dynare_seed\s*\((.*)\)\s*;?$"s, s)
    m === nothing && error("set_dynare_seed:: I need at least one input argument!")
    inside = strip(m.captures[1])
    isempty(inside) && error("set_dynare_seed:: I need at least one input argument!")
    args = Any[]
    for a in split(inside, ',')
        a = strip(a)
        if length(a) >= 2 && a[1] in ('\'', '"') && a[end] == a[1]
            push!(args, String(a[2:end-1]))
        else
            push!(args, dynare_parse_eval(String(a), context))
        end
    end
    return set_dynare_seed_args!(context, args...)
end

function set_dynare_seed_args!(context::Context, a)
    if a isa AbstractString && lowercase(a) == "default"
        streams = DynareRandomStreams("mt19937ar", 0)
    elseif a isa AbstractString && lowercase(a) == "reset"
        streams = get(context.workspaces, :dynare_random_streams, DynareRandomStreams("mt19937ar", 0))
    elseif a isa AbstractString && lowercase(a) == "clock"
        streams = DynareRandomStreams("mt19937ar", matlab_clock_seed())
    elseif a isa Real
        isinteger(a) || error("set_dynare_seed:: the seed must be an integer!")
        streams = DynareRandomStreams("mt19937ar", Int(a))
    else
        error("set_dynare_seed:: something is wrong in the calling sequence!")
    end
    return set_dynare_seed_stream!(context, streams)
end

function set_dynare_seed_args!(context::Context, a, b)
    if !(a isa AbstractString) || !(lowercase(a) in DYNARE_SEED_ALGORITHMS)
        error("set_dynare_seed:: third argument must be string designing the uniform random number algorithm! " *
              "($(a) is not one of $(join(DYNARE_SEED_ALGORITHMS, ", ")))")
    end
    (b isa Real && isinteger(b)) || error("set_dynare_seed:: The fourth input argument must be an integer!")
    return set_dynare_seed_stream!(context, DynareRandomStreams(lowercase(a), Int(b)))
end

set_dynare_seed_args!(context::Context, args...) =
    error("set_dynare_seed:: too many input arguments ($(length(args)); one or two expected)")

function set_dynare_seed_stream!(context::Context, streams::DynareRandomStreams)
    context.workspaces[:dynare_random_streams] = streams
    if streams.algo == "mt19937ar"
        Random.seed!(streams.seed)
    else
        k = findfirst(==(streams.algo), DYNARE_SEED_ALGORITHMS)
        Random.seed!(UInt64[UInt64(k), reinterpret(UInt64, Int64(streams.seed))])
    end
    return streams
end

# MATLAB's rem(floor(now*24*60*60), 2^32), now being the datenum of the local time
function matlab_clock_seed()
    t = Dates.now()
    datenum = Dates.datetime2rata(t) + 366 +
              (Dates.hour(t)*3600 + Dates.minute(t)*60 + Dates.second(t) + Dates.millisecond(t)/1000)/86400
    return Int(rem(floor(datenum*24*60*60), 2^32))
end

#############################################################################################
# estimated_params_bounds, estimated_params_remove
#############################################################################################

# `skew` lines of estimated_params, estimated_params_init, estimated_params_bounds and
# estimated_params_remove (Dynare 7.0 and later): the 7.2 preprocessor writes them as
# {"var": <shock>, "type": "skewness", ...}, which would otherwise read as a standard deviation;
# the pinned preprocessor rejects them. Skewed shocks are not ported.
function check_estimated_skew(p::AbstractDict, block::AbstractString)
    get(p, "type", "") == "skewness" &&
        error("$block: skew $(get(p, "var", "")) is not supported by Dynare.jl (skewed shocks are not ported)")
    return nothing
end

# the position of the estimated_params entry `p` (a JSON dictionary with "param", "var" or
# "var1"/"var2") in the estimated parameters, and its name for messages
function estimated_param_position(ep::EstimatedParameters, p::Dict{String,Any})
    if haskey(p, "param")
        name = String(p["param"])
        return findfirst(n -> n == name, ep.name), "parameter $name", name
    elseif haskey(p, "var")
        name = String(p["var"])
        return findfirst(n -> n == name, ep.name), "standard deviation of $name", name
    elseif haskey(p, "var1")
        v1 = String(p["var1"])
        v2 = String(p["var2"])
        k = findfirst(n -> n == (v1 => v2) || n == (v2 => v1), ep.name)
        return k, "correlation between $v1 and $v2", "$v1, $v2"
    end
    error("estimated_params: unrecognized entry $(p)")
end

bound_value(v, context) = v isa Number ? Float64(v) : Float64(dynare_parse_eval(String(v), context))

"""
    estimated_params_bounds!(context, field)

The `estimated_params_bounds` block (Dynare 7.2: the preprocessor replaces the bounds
`estim_params_.param_vals(:, 3:4)`, or `var_exo`, `corrx`, ..., of the entries already declared in
`estimated_params`): the new bounds replace those of the block (as MATLAB, bounds already given
in `estimated_params` are overwritten), and the bounds used by the estimation are again the prior's
support intersected with them (MATLAB's prior_bounds.m and set_prior.m). As in MATLAB, an entry
that is not estimated is left alone (with a warning in Dynare.jl).
"""
function estimated_params_bounds!(context::Context, field::Dict{String,Any})
    ep = context.work.estimated_parameters
    for p in field["params"]
        check_estimated_skew(p, "estimated_params_bounds")
        k, what, _ = estimated_param_position(ep, p)
        if k === nothing
            @warn "estimated_params_bounds: the $what is not estimated: bounds ignored (as MATLAB Dynare)"
            continue
        end
        lower = bound_value(p["lower_bound"], context)
        upper = bound_value(p["upper_bound"], context)
        lb = ep.prior_lower_bound[k]
        ub = ep.prior_upper_bound[k]
        ep.lower_bound[k], ep.upper_bound[k] = estimation_bounds(ep.parametertype[k], lb, ub, lower, upper)
    end
    return ep
end

"""
    estimated_params_remove!(context, field)

The `estimated_params_remove` block (Dynare 7.2: the preprocessor deletes the rows of
`estim_params_`): the entries are removed from the estimated parameters; the remaining ones keep
their order. A parameter that is not estimated raises MATLAB's error
"estimated_params_remove: parameter <p> is not estimated.". A removed parameter keeps its
calibrated value.
"""
function estimated_params_remove!(context::Context, field::Dict{String,Any})
    ep = context.work.estimated_parameters
    for p in field["params"]
        check_estimated_skew(p, "estimated_params_remove")
        k, what, _ = estimated_param_position(ep, p)
        k === nothing && error("estimated_params_remove: $what is not estimated.")
        n = length(ep.name)
        for f in fieldnames(EstimatedParameters)
            v = getfield(ep, f)
            v isa AbstractVector && length(v) == n && deleteat!(v, k)
        end
    end
    return ep
end

# ---------------------------------------------------------------------------------------------
# noprint, which persists from one command to the next

"""
    current_noprint(context)

MATLAB's `options_.noprint` (Dynare 7.2; false at the start of a run): the option `noprint` or `print` of the last
command that gave one. `steady`, `check`, `stoch_simul`, `simul`, `perfect_foresight_solver` and
`perfect_foresight_with_expectation_errors_solver` take `noprint` (the last four `print` too), and so does the line
`options_.noprint = true;` of a `.mod` file; every later command sees it.
"""
current_noprint(context::Context) = get(context.workspaces, :noprint, false) === true

"""
    persistent_noprint!(context, options) -> Dict

The options (the preprocessor's JSON, which writes `print` as `"noprint": false`) of a command that takes
`noprint`: records `noprint` if it is given ([`current_noprint`](@ref)), and returns the options with the value in force.
"""
function persistent_noprint!(context::Context, options::AbstractDict)
    haskey(options, "noprint") && (context.workspaces[:noprint] = options["noprint"] == true)
    return merge(Dict{String, Any}(options), Dict{String, Any}("noprint" => current_noprint(context)))
end

# `options_.noprint = <value>;` in the .mod file, passed through as a native statement
function set_noprint!(context::Context, statement::AbstractString)
    m = match(r"^\s*options_\.noprint\s*=\s*(true|false|0|1)\s*;?\s*$", statement)
    m === nothing && error("Unrecognized statement $statement: expected options_.noprint = true, false, 0 or 1")
    context.workspaces[:noprint] = m.captures[1] in ("true", "1")
    return nothing
end

#############################################################################################
# MATLAB's oo_.endo_simul and oo_.exo_simul (read by rplot, dynatype and dynasave)
#############################################################################################

"""
    record_oo_simul!(context, statementname)

Called after each statement of the `.mod` file: keeps in `context.workspaces[:oo_simul]` what
MATLAB Dynare 7.2 has in `oo_.endo_simul` (variables x periods) and `oo_.exo_simul` (periods x
shocks) after the statement, for [`rplot!`](@ref), [`dynatype!`](@ref) and [`dynasave!`](@ref).
- `stoch_simul` (and `osr`, `ramsey_policy`, `discretionary_policy`) with `periods`: the simulation,
  without the initial value; without `periods`, `endo_simul` keeps its value and `exo_simul` becomes
  `max(periods, 1) + maximum_lag + maximum_lead` rows of the exogenous steady state (stoch_simul.m).
  With `0 < periods <= drop` MATLAB simulates nothing; Dynare.jl keeps its simulation.
- `perfect_foresight_setup`, the solvers, `simul` and the `..._with_expectation_errors` commands: the
  paths, with the initial and terminal periods.
- `extended_path`: the initial value and the simulated periods.
"""
function record_oo_simul!(context::Context, statementname::AbstractString)
    ws = context.workspaces
    store(endo, exo) = (ws[:oo_simul] = (endo = copy(endo), exo = copy(exo)); nothing)
    if statementname == "perfect_foresight_setup"
        s = ws[:perfect_foresight_setup]
        store(s.endo_simul, s.exo_simul)
    elseif statementname in ("perfect_foresight_solver", "simul")
        haskey(ws, :perfect_foresight_state) || return nothing
        s = ws[:perfect_foresight_state]
        store(s.endo_simul, s.exo_simul)
    elseif statementname == "perfect_foresight_with_expectation_errors_setup"
        s = ws[:pfwee].setup
        store(s.endo_simul, s.exo_simul)
    elseif statementname == "perfect_foresight_with_expectation_errors_solver"
        r = ws[:deterministic_simulation]
        store(r.endo_simul, r.exo_simul)
    elseif statementname == "extended_path"
        r = ws[:extended_path]
        store(r.endo_simul, r.exo_simul)
    elseif statementname in ("stoch_simul", "osr", "ramsey_policy", "discretionary_policy")
        ss = context.results.model_results[1].stoch_simul
        if !isempty(ss.endo_simul)
            store(ss.endo_simul, ss.exo_simul)
        elseif haskey(ws, :oo_simul)
            m = context.models[1]
            _, xs = current_steady_state(context)
            store(ws[:oo_simul].endo, repeat(transpose(xs), 1 + m.maximum_lag + m.maximum_lead, 1))
        end
    end
    return nothing
end

# MATLAB's oo_.endo_simul and oo_.exo_simul, or nothing
oo_simul(context::Context) = get(context.workspaces, :oo_simul, nothing)

# the row (endogenous) or column (exogenous) of oo_.endo_simul / oo_.exo_simul of the variable `name`
function simulated_variable(context::Context, name::AbstractString, command::AbstractString)
    sim = oo_simul(context)
    j = findfirst(==(name), get_endogenous(context.symboltable))
    j === nothing || return (endogenous = true, index = j, values = sim.endo[j, :])
    j = findfirst(==(name), get_exogenous(context.symboltable))
    j === nothing && error("$command: $name is not an endogenous or exogenous variable")
    return (endogenous = false, index = j, values = sim.exo[:, j])
end

# the variables of dynatype and dynasave: the list of the command, else the declared endogenous variables
# (M_.endo_names(1:M_.orig_endo_nbr))
function simulation_var_list(context::Context, field::Dict{String,Any})
    list = String.(get(field, "symbol_list", String[]))
    isempty(list) || return list
    return get_endogenous(context.symboltable)[1:context.models[1].original_endogenous_nbr]
end

function check_simulation(context::Context, command::AbstractString)
    sim = oo_simul(context)
    (sim === nothing || isempty(sim.endo)) &&
        error("$command: The results structure does not contain simulated series. Maybe the periods option " *
              "has not been set. (Run stoch_simul with periods, perfect_foresight_solver or extended_path first.)")
    return sim
end

#############################################################################################
# dynatype, dynasave
#############################################################################################

"""
    dynatype!(context, field)

`dynatype(FILENAME) [VARIABLE...];` (ported from matlab/dynatype.m, Dynare 7.2): writes to `FILENAME`
(relative to the current folder), for each variable, its name and then its values of the last
simulation, one per line in the format `%15.8g`; without variables, all declared endogenous variables.
The whole series is written, whatever `dsample`. Without a simulation it is an error (MATLAB stops too,
with an index error).
"""
function dynatype!(context::Context, field::Dict{String,Any})
    list = simulation_var_list(context, field)
    check_simulation(context, "dynatype")
    open(String(field["filename"]), "w") do io
        for name in list
            v = simulated_variable(context, name, "dynatype").values
            println(io, name)
            foreach(x -> @printf(io, "%15.8g\n", x), v)
        end
    end
    return nothing
end

"""
    dynasave!(context, field)

`dynasave(FILENAME) [VARIABLE...];` (ported from matlab/dynasave.m, Dynare 7.2): writes the series of
the last simulation to a MAT file with one variable per name (endogenous: a row, exogenous: a column,
as MATLAB's `oo_.endo_simul` and `oo_.exo_simul`); without variables, all declared endogenous variables.
As MATLAB's `save`, `.mat` is added to a name without an extension.
"""
function dynasave!(context::Context, field::Dict{String,Any})
    list = simulation_var_list(context, field)
    check_simulation(context, "dynasave")
    file = String(field["filename"])
    isempty(splitext(file)[2]) && (file *= ".mat")
    data = Dict{String,Any}()
    for name in list
        v = simulated_variable(context, name, "dynasave")
        data[name] = v.endogenous ? reshape(v.values, 1, :) : reshape(v.values, :, 1)
    end
    MAT.matwrite(file, data)
    return nothing
end

#############################################################################################
# rplot
#############################################################################################

# MATLAB R2026a's default color order (the colors of the lines of rplot)
const RPLOT_COLORS = [(0.066, 0.443, 0.745), (0.866, 0.329, 0.0), (0.929, 0.694, 0.125), (0.521, 0.086, 0.819),
                      (0.231, 0.666, 0.196), (0.184, 0.745, 0.937), (0.819, 0.015, 0.545)]

# options_.rplottype (0: one plot, 1: one figure per variable, 2: one subplot per variable)
rplot_type(context::Context) = get(context.workspaces, :rplottype, 0)

"""
    rplot_figures(context, list) -> Vector{GraphFigure}

The figures of MATLAB's `rplot` (matlab/rplot.m, Dynare 7.2) for the variables `list` (endogenous or
exogenous), from the last simulation: MATLAB plots `oo_.endo_simul` / `oo_.exo_simul` against
`(1 - maximum_lag):(n - maximum_lag)`, over `max(1, maximum_lag):n` or the sample of `dsample`, in one
figure (`rplottype` 0), one figure each (1) or one subplot each with the steady state in red (2).
"""
function rplot_figures(context::Context, list::AbstractVector{<:AbstractString})
    sim = oo_simul(context)
    (sim === nothing || isempty(sim.endo)) && error("rplot: oo_.endo_simul is empty.")
    isempty(list) && error("rplot: no variable given")
    vars = [simulated_variable(context, String(n), "rplot") for n in list]
    ml = context.models[1].maximum_lag
    n = size(sim.endo, 2)
    all(length(v.values) == n for v in vars) ||
        error("rplot: the simulated exogenous variables have a length other than the endogenous ones ($n periods)")
    smpl = get(context.workspaces, :dsample, nothing)
    i = smpl === nothing ? (max(1, ml):n) : ((smpl[1] + ml):(smpl[2] + ml))
    (first(i) >= 1 && last(i) <= n) || error("rplot: the sample of dsample is outside the $n simulated periods")
    x = collect(Float64, i .- ml)
    isempty(x) && error("rplot: the sample of dsample is empty")
    xlim = extrema(x)
    name = "Simulated Trajectory"
    graphs = joinpath(basename(context.modfileinfo.modfilepath), "graphs")
    figure(file, nr, nc, panels) = GraphFigure(name, file, joinpath(graphs, file), nr, nc, panels, String[])
    series(k, color) = GraphSeries(x, vars[k].values[i]; color = color)
    rtype = rplot_type(context)
    if rtype == 0
        lines = [series(k, RPLOT_COLORS[mod1(k, length(RPLOT_COLORS))]) for k in eachindex(vars)]
        panel = GraphPanel(1, "Plot of " * join(list, ' '), lines, xlim, nothing)
        return [figure("SimulatedTrajectory_$(list[1])", 1, 1, [panel])]
    elseif rtype == 1
        return [figure("SimulatedTrajectory_$(list[k])", 1, 1,
                       [GraphPanel(1, "Plot of $(list[k])", [series(k, RPLOT_COLORS[1])], xlim, nothing)])
                for k in eachindex(vars)]
    else
        nv = length(vars)
        nr = max(1, nv ÷ 4)
        nc = ceil(Int, nv / nr)
        ys, xs = current_steady_state(context)
        panels = map(eachindex(vars)) do k
            v = vars[k]
            s = v.endogenous ? ys[v.index] : xs[v.index]
            GraphPanel(k, "Plot of $(list[k])",
                       [series(k, RPLOT_COLORS[1]),
                        GraphSeries(x, fill(s, length(x)); color = (1.0, 0.0, 0.0), linestyle = ":")],
                       xlim, nothing)
        end
        return [figure("SimulatedTrajectory_$(list[1])", nr, nc, panels)]
    end
end

# draws and saves a figure of rplot; the legend (rplottype 0 with several variables) is the variables
function draw_rplot_figure!(fig, path::AbstractString, list, formats; nodisplay::Bool)
    sp = [blank_panel() for _ in 1:(fig.nr * fig.nc)]
    labels = fig.nr * fig.nc == 1 && length(fig.panels[1].series) > 1
    for panel in fig.panels
        p = Plots.plot(title = panel.title, titlefontsize = 9, xlabel = "Periods", legend = labels ? :best : false)
        for (k, s) in enumerate(panel.series)
            Plots.plot!(p, s.x, s.y, color = Plots.RGB(s.color...), linestyle = s.linestyle == ":" ? :dot : :solid,
                        linewidth = s.width, label = labels ? String(list[k]) : "")
        end
        panel.xlim[1] < panel.xlim[2] && Plots.plot!(p, xlims = panel.xlim)
        sp[panel.position] = p
    end
    pl = Plots.plot(sp..., layout = (fig.nr, fig.nc), size = (900, fig.nr == 1 ? 600 : 900))
    nodisplay || graph_display(pl)
    for ext in graph_file_extensions(formats)
        file = joinpath(path, "$(fig.file).$(ext)")
        Plots.savefig(pl, file)
        push!(fig.files, file)
    end
    return fig.files
end

"""
    rplot!(context, field)

`rplot VARIABLE...;` (matlab/rplot.m, Dynare 7.2): draws [`rplot_figures`](@ref) and saves them as
`<model>/graphs/SimulatedTrajectory_<variable>` (MATLAB's names; Dynare.jl saves PNG files for MATLAB's
eps and fig, see [`graph_file_extensions`](@ref)). As MATLAB, the files are written whatever `nograph`;
`nodisplay` and `graph_format` are those of the commands before. `options_.rplottype` (0, 1 or 2) may be
set in the `.mod` file. The figures are appended to `context.workspaces[:rplot_figures]`. MATLAB's TeX
loader file (option `TeX`) is not written.
"""
function rplot!(context::Context, field::Dict{String,Any})
    list = String.(get(field, "symbol_list", String[]))
    figs = rplot_figures(context, list)
    options = persistent_graph_options(context)
    path = estimation_graph_path(context)
    for fig in figs
        draw_rplot_figure!(fig, path, list, options.graph_format; nodisplay = options.nodisplay)
    end
    append!(get!(context.workspaces, :rplot_figures, GraphFigure[]), figs)
    return figs
end

#############################################################################################
# MATLAB commands that reach Dynare.jl as native lines
#############################################################################################

"""
    dynare_version() -> String

The version of MATLAB Dynare whose behaviour Dynare.jl follows (matlab/dynare_version.m, Dynare 7.2).
"""
dynare_version() = "7.2"

# MATLAB commands of the manual that Dynare.jl doesn't have, with what to use instead
const MATLAB_COMMANDS_NOT_IN_JULIA = Dict{String,String}(
    "print_bytecode_dynamic_model" => "Dynare.jl has no bytecode.",
    "print_bytecode_static_model" => "Dynare.jl has no bytecode.",
    "prior" => "",
    "search" => "",
    "internals" => "",
    "dplot" => "",
    "clean_current_folder" => "Delete the folder <model> that the run creates.",
    "send_endogenous_variables_to_workspace" => "The simulations are in context.results.model_results[1].simulations.",
    "send_exogenous_variables_to_workspace" => "The simulations are in context.results.model_results[1].simulations.",
    "send_irfs_to_workspace" => "The IRFs are in context.results.model_results[1].irfs.",
    "get_mean" => "",
    "get_param_by_name" => "The parameters are in context.work.params.",
    "get_shock_stderr_by_name" => "The covariance matrix of the shocks is context.models[1].Sigma_e.",
    "get_shock_skew_by_name" => "Skewed shocks are not ported.",
    "set_shock_skew_value" => "Skewed shocks are not ported.",
    "set_param_value_locally" => "",
    "set_shock_stderr_value_locally" => "",
    "get_irf" => "The IRFs are in context.results.model_results[1].irfs.",
    "get_smooth" => "",
    "get_update" => "",
    "get_posterior_irf" => "",
    "get_posterior_covariance" => "",
    "get_posterior_timeseries" => "",
    "pac.initialize" => "PAC models are not ported.",
    "pac.update" => "PAC models are not ported.",
    "pac.estimate.nls" => "PAC models are not ported.",
    "pac.estimate.iterative_ols" => "PAC models are not ported.",
    "var_expectation.initialize" => "VAR expectations are not ported.",
    "var_expectation.update" => "VAR expectations are not ported.",
)

const MATLAB_COMMANDS_PORTED = ("dynare_version", "set_dynare_threads", "set_param_value", "set_shock_stderr_value")

# `name ...`, `name(...)`, `x = name...`, `[a, b] = name...` (not `name = value`)
const MATLAB_COMMAND_LINE =
    r"^\s*(?:([A-Za-z_]\w*|\[[^\]]*\])\s*=\s*)?([A-Za-z_][\w.]*)(?=\s*(?:\(|;|,|$)|\s+(?:--|[A-Za-z_'\"\[]))"

"""
    is_matlab_command_line(statement) -> Bool

Whether a native line of the `.mod` file is one of the MATLAB commands that
[`matlab_command_line!`](@ref) handles.
"""
function is_matlab_command_line(statement::AbstractString)
    startswith(lstrip(statement), "options_.rplottype") && return true
    m = match(MATLAB_COMMAND_LINE, statement)
    m === nothing && return false
    return m.captures[2] in MATLAB_COMMANDS_PORTED || haskey(MATLAB_COMMANDS_NOT_IN_JULIA, m.captures[2])
end

"""
    matlab_command_line!(context, statement)

A MATLAB command of Dynare that the preprocessor passes through as a native line:
- `dynare_version` (also `v = dynare_version;`): "7.2";
- `set_dynare_threads('name', n)`: the arguments are checked as MATLAB does and the number is
  ignored with a warning (Dynare.jl takes its threads from Julia: `julia --threads`, and
  `BLAS.set_num_threads`);
- `set_param_value('name', value)` and `set_shock_stderr_value('name', value)` (matlab/accessors);
- `options_.rplottype = 0, 1 or 2;` (for `rplot`);
- the other commands of the manual that Dynare.jl doesn't have raise an error that names them.
"""
function matlab_command_line!(context::Context, statement::AbstractString)
    if startswith(lstrip(statement), "options_.rplottype")
        m = match(r"^\s*options_\.rplottype\s*=\s*([012])\s*;?\s*$", statement)
        m === nothing && error("Unrecognized statement $statement: expected options_.rplottype = 0, 1 or 2")
        context.workspaces[:rplottype] = parse(Int, m.captures[1])
        return nothing
    end
    m = match(MATLAB_COMMAND_LINE, statement)
    target, command = m.captures[1], String(m.captures[2])
    if haskey(MATLAB_COMMANDS_NOT_IN_JULIA, command)
        hint = MATLAB_COMMANDS_NOT_IN_JULIA[command]
        error("$command is a MATLAB command of Dynare that Dynare.jl doesn't have (line: $(strip(statement)))." *
              (isempty(hint) ? "" : " " * hint))
    elseif command == "dynare_version"
        occursin(r"dynare_version\s*(\(\s*\))?\s*;?\s*$", statement) ||
            error("dynare_version takes no argument (line: $(strip(statement)))")
        if target !== nothing
            startswith(target, "[") && error("dynare_version has one output (line: $(strip(statement)))")
            Core.eval(@__MODULE__, :($(Symbol(target)) = dynare_version()))
        elseif !endswith(rstrip(statement), ';')
            println(dynare_version())
        end
        return nothing
    end
    target === nothing || error("$command has no output (line: $(strip(statement)))")
    a = match(r"^\s*\w+\s*\(\s*(['\"])([^'\"]*)\1\s*,(.*)\)\s*;?\s*$"s, statement)
    if a === nothing
        command == "set_dynare_threads" && error("set_dynare_threads:: First argument has to be a string!")
        error("$command: expected $command('name', value) (line: $(strip(statement)))")
    end
    name, expression = String(a.captures[2]), String(strip(a.captures[3]))
    value = dynare_parse_eval(expression, context)
    value isa Real || error("$command: the value $expression can't be evaluated")
    if command == "set_dynare_threads"
        isinteger(value) || error("set_dynare_threads:: Second argument has to be an integer!")
        if name in ("sparse_hessian_times_B_kronecker_C", "local_state_space_iteration_2",
                    "local_state_space_iteration_3", "local_state_space_iteration_k",
                    "perfect_foresight_problem", "k_order_perturbation", "pardiso")
            @warn "set_dynare_threads: Dynare.jl has no MEX files; the number of threads of $name is ignored (start Julia with --threads)"
        else
            @warn "$name is not a known parallel mex file."
        end
    elseif command == "set_param_value"
        s = get(context.symboltable, name, nothing)
        (s === nothing || s.symboltype != Parameter) && error("Parameter name $name doesn't exist")
        context.work.params[s.orderintype] = value
    else
        s = get(context.symboltable, name, nothing)
        (s === nothing || s.symboltype != Exogenous) && error("Shock name $name doesn't exist")
        context.models[1].Sigma_e[s.orderintype, s.orderintype] = value^2
    end
    return nothing
end
