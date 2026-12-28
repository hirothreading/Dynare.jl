# Historical shock decompositions: shock_decomposition, realtime_shock_decomposition,
# initial_condition_decomposition, squeeze_shock_decomposition, the shock_groups and init2shocks blocks and the
# numerical part of plot_shock_decomposition.
# Ported from matlab/shock_decomposition/shock_decomposition.m, realtime_shock_decomposition.m,
# initial_condition_decomposition.m, squeeze_shock_decomposition.m, plot_shock_decomposition.m
# (make_the_groups) and matlab/varlist_indices.m (Dynare 7.2). The smoother is that of
# calib_smoother (`evaluate_smoother!`, src/calib_smoother.jl).

"""
    ShockDecompositionResults

The decompositions of MATLAB Dynare's `oo_` (Dynare 7.2), in
`context.results.model_results[1].estimation.shock_decomposition`. Every array is variable ×
component × period; the variables are `endogenous_names` (all endogenous variables, auxiliary
ones included, in declaration order) or, after `squeeze_shock_decomposition`, those of `i_var`.

- `shock_decomposition`: `oo_.shock_decomposition`; components: the shocks
  (`exogenous_names`), the initial values, the smoothed value (deviation from the steady state).
- `realtime_shock_decomposition`, `conditional_shock_decomposition`,
  `realtime_forecast_shock_decomposition`, `realtime_conditional_shock_decomposition`: the fields
  of the `oo_` structures of the same name, keyed by MATLAB's field names (`"pool"`,
  `"time_34"`, ...).
- `initval_decomposition`: `oo_.initval_decomposition`; components: the endogenous variables
  (their smoothed values in period 1), the shocks, the smoothed value.
- `parameter_set`: `oo_.shock_decomposition_info.<decomposition>.parameter_set`, keyed by the
  decomposition (`"shock_decomposition"` for `oo_.shock_decomposition_info.parameter_set`).
- `i_var`: `oo_.shock_decomposition_info.i_var` (the variables kept by
  `squeeze_shock_decomposition`; empty before), `plot_i_var`:
  `oo_.plot_shock_decomposition_info.i_var`.
- `periods`: the periods of the data of the last decomposition (MATLAB's
  `options_.initial_date`), for the graphs.
"""
mutable struct ShockDecompositionResults
    endogenous_names::Vector{String}
    exogenous_names::Vector{String}
    shock_decomposition::Union{Nothing, Array{Float64, 3}}
    realtime_shock_decomposition::Dict{String, Array{Float64, 3}}
    conditional_shock_decomposition::Dict{String, Array{Float64, 3}}
    realtime_forecast_shock_decomposition::Dict{String, Array{Float64, 3}}
    realtime_conditional_shock_decomposition::Dict{String, Array{Float64, 3}}
    initval_decomposition::Union{Nothing, Array{Float64, 3}}
    parameter_set::Dict{String, String}
    i_var::Vector{Int}
    plot_i_var::Vector{Int}
    periods::Vector{Any}
end

ShockDecompositionResults(endogenous_names, exogenous_names) =
    ShockDecompositionResults(endogenous_names, exogenous_names, nothing, Dict{String, Array{Float64, 3}}(),
                              Dict{String, Array{Float64, 3}}(), Dict{String, Array{Float64, 3}}(),
                              Dict{String, Array{Float64, 3}}(), nothing, Dict{String, String}(), Int[], Int[], Any[])

function shock_decomposition_results(context::Context)
    est = context.results.model_results[1].estimation
    if est.shock_decomposition === nothing
        est.shock_decomposition = ShockDecompositionResults(String.(get_endogenous(context.symboltable)),
                                                            String.(get_exogenous(context.symboltable)))
    end
    return est.shock_decomposition
end

"""
    varlist_indices(sublist, list)

Ported from matlab/varlist_indices.m (Dynare 7.2): the positions of `sublist` in `list`, each
once, in the order of first appearance; an error for a name not in `list`.
"""
function varlist_indices(sublist, list)
    idx = Int[]
    absent = String[]
    for v in sublist
        k = findfirst(==(String(v)), list)
        k === nothing ? push!(absent, String(v)) : push!(idx, k)
    end
    isempty(absent) || error("The following symbols are not endogenous variables: $(join(absent, " "))")
    u = unique(idx)
    length(u) == length(idx) ||
        @warn "Some symbols are specified twice in the variable list and are considered only once"
    return u
end

# the options of the shock decomposition commands that only plotting reads (MATLAB), with the
# keys of the preprocessor's JSON
const SHOCK_DECOMPOSITION_GRAPH_OPTIONS = ("no_graph.shock_decomposition", "no_graph.plot_shock_decomposition")

"""
    shock_decomposition_parameter_set(context, parameter_set, command)

MATLAB's default `parameter_set` of the decompositions (shock_decomposition.m): the posterior
mean after an MCMC, else the posterior mode after an estimation, else an error.
"""
function shock_decomposition_parameter_set(context::Context, parameter_set::AbstractString, command::AbstractString)
    isempty(parameter_set) || return String(parameter_set)
    ep = context.work.estimated_parameters
    !isempty(ep.posterior_mean) && return "posterior_mean"
    !isempty(context.results.model_results[1].estimation.posterior_mode) && return "posterior_mode"
    error("$command: option parameter_set is not specified and posterior mode is not available")
end

# MATLAB: after squeeze_shock_decomposition, a decomposition can't be computed while other
# (squeezed) decompositions are stored: those of `fields` (MATLAB's lists differ by command)
function check_not_squeezed(context::Context, command::AbstractString, fields)
    sd = context.results.model_results[1].estimation.shock_decomposition
    (sd === nothing || isempty(sd.i_var)) && return nothing
    stored(f) = (v = getfield(sd, f); v isa AbstractDict ? !isempty(v) : v !== nothing)
    any(stored, fields) && error("$command::squeezed shock decompositions are already stored in oo_")
    return nothing
end

const REALTIME_DECOMPOSITIONS = (:realtime_conditional_shock_decomposition, :realtime_forecast_shock_decomposition,
                                 :realtime_shock_decomposition, :conditional_shock_decomposition)

"""
    decomposition_recursion!(z, dr, epsilon; first_shock_period = 1)

The recursion of shock_decomposition.m (Dynare 7.2) on `z` (variable × (shocks, initial values,
smoothed) × period, the last column filled with the smoothed deviations from the steady state):
the contribution of each shock follows the decision rule, `z[:, k, i] = ghx z[states, k, i - 1] +
ghu[:, k] ε[k, i]` (the shock term only for `i >= first_shock_period`), and the initial values are
the rest.
"""
function decomposition_recursion!(z::Array{Float64, 3}, dr, epsilon::AbstractMatrix; first_shock_period::Int = 1)
    nshocks = size(epsilon, 1)
    gend = size(z, 3)
    for i in 1:gend
        if i > 1
            z[:, 1:nshocks, i] .= dr.ghx * z[dr.states, 1:nshocks, i - 1]
        end
        if i >= first_shock_period
            z[:, 1:nshocks, i] .+= dr.ghu .* transpose(epsilon[:, i])
        end
        z[:, nshocks + 1, i] .= z[:, nshocks + 2, i] .- vec(sum(z[:, 1:nshocks, i], dims = 2))
    end
    return z
end

"""
    smoothed_deviations(s, dr)

The smoothed variables of `s` in deviation from the steady state of the decision rule `dr`
(MATLAB's `Smoothed_Variables_deviation_from_mean`), variable × period.
"""
smoothed_deviations(s, dr) = Matrix(transpose(s.smoothed_variables)) .- dr.ys

"""
    decomposition_options(field, command; extra)

Reads the options of a decomposition command: those of the smoother into a
`SmootherCommandOptions`, the others into a dictionary (keys of the preprocessor's JSON). Options
outside `extra` and the smoother's raise an error.
"""
function decomposition_options(field::Dict{String, Any}, command::AbstractString, extra)
    opts = SmootherCommandOptions()
    other = Dict{String, Any}()
    for (k, v) in get(field, "options", Dict{String, Any}())
        if k in extra
            other[k] = v
        elseif k in ("shock_decomp.with_epilogue", "initial_condition_decomp.with_epilogue")
            # Dynare.jl can't evaluate the epilogue block: the preprocessor's JSON output doesn't contain it
            (v == true || v == 1) &&
                error("$command: with_epilogue is not supported yet (the preprocessor's JSON output has no epilogue block)")
        elseif k == "shock_decomp.forecast_type"
            error("$command: forecast_type is not supported yet (it needs the forecasts of the forecast and conditional_forecast commands)")
        elseif !smoother_command_option!(opts, k, v, command)
            error("$command: option $(replace(k, r"^.*\." => "")) is not supported yet")
        end
    end
    return opts, other
end

# MATLAB's options_ persist: the data file, the sample and the parameter set that a decomposition command doesn't set are
# those of the decomposition commands before it. An estimation or a calib_smoother in between (which replaces
# context.work.data) sets the sample again
function keep_decomposition_options!(context::Context, opts::SmootherCommandOptions)
    context.workspaces[:decomposition_options] =
        (parameter_set = opts.parameter_set, datafile = opts.datafile, first_obs = opts.first_obs, nobs = opts.nobs,
         data = context.work.data)
    return nothing
end

function use_last_decomposition_options!(context::Context, opts::SmootherCommandOptions)
    last_opts = get(context.workspaces, :decomposition_options, nothing)
    last_opts === nothing && return opts
    isempty(opts.parameter_set) && (opts.parameter_set = last_opts.parameter_set)
    if last_opts.data === context.work.data
        isempty(opts.datafile) && (opts.datafile = last_opts.datafile)
        opts.first_obs == 0 && (opts.first_obs = last_opts.first_obs)
        opts.nobs == 0 && (opts.nobs = last_opts.nobs)
    end
    return opts
end

# the data of a decomposition: those of the data command, if there was one (src/estimation/data.jl)
function decomposition_dataset(context::Context, opts::SmootherCommandOptions, command::AbstractString)
    data = data_command_dataset(context, opts, command)
    return data === nothing ? smoother_dataset(context, opts, command) : data
end

"""
    shock_groups!(context, field)

Handles the `shock_groups` block (MATLAB's `M_.shock_groups.<name>`, default name `default`):
groups of shocks that `use_shock_groups` sums in the plots of the decompositions.
"""
function shock_groups!(context::Context, field::Dict{String, Any})
    name = String(get(field, "name", "default"))
    exo = String.(get_exogenous(context.symboltable))
    groups = Pair{String, Vector{String}}[]
    for g in field["groups"]
        shocks = String.(g["shocks"])
        for x in shocks
            x in exo || error("shock_groups: $x is not an exogenous variable")
        end
        push!(groups, String(g["group_name"]) => shocks)
    end
    context.work.shock_groups[name] = groups
    return nothing
end

"""
    shock_groups_decomposition(z, groups, exogenous_names)

The grouping of plot_shock_decomposition.m (`make_the_groups`, Dynare 7.2): the contributions of
the shocks of each group summed (variable × (groups, others, smoothed) × period), the shocks in
no group added to the initial values in column `Others + Initial Values`, the smoothed value
last. Returns the array and the labels of its columns.
"""
function shock_groups_decomposition(z::Array{Float64, 3}, groups, exogenous_names)
    nshocks = length(exogenous_names)
    ngroups = length(groups)
    z = copy(z)
    zz = zeros(size(z, 1), ngroups + 2, size(z, 3))
    for (i, (label, shocks)) in enumerate(groups)
        for x in shocks
            k = findfirst(==(x), exogenous_names)
            zz[:, i, :] .+= z[:, k, :]
            z[:, k, :] .= 0.0
        end
    end
    zz[:, ngroups + 1, :] .= dropdims(sum(z[:, 1:(nshocks + 1), :], dims = 2), dims = 2)
    zz[:, ngroups + 2, :] .= z[:, nshocks + 2, :]
    return zz, vcat(first.(groups), ["Others + Initial Values", "smoothed"])
end

function shock_groups_of(context::Context, use_shock_groups, command::AbstractString)
    name = (use_shock_groups === true || use_shock_groups == "") ? "default" : String(use_shock_groups)
    haskey(context.work.shock_groups, name) || error("$command: there is no shock_groups block named $name")
    return context.work.shock_groups[name]
end

"""
    init2shocks!(context, field)

Handles the `init2shocks` block (MATLAB's `M_.init2shocks.<name>`, default name `default`): pairs of an endogenous
variable and the shock to which the option `init2shocks` of `plot_shock_decomposition` attributes the contribution of
its initial value. A block with the name of an earlier one replaces it. Stored in `context.workspaces[:init2shocks]`.
"""
function init2shocks!(context::Context, field::Dict{String, Any})
    pairs = Pair{String, String}[]
    for g in field["groups"]
        endogenous, exogenous = String(g["endogenous"]), String(g["exogenous"])
        is_endogenous(endogenous, context.symboltable) || error("init2shocks: $endogenous is not an endogenous variable")
        is_exogenous(exogenous, context.symboltable) || error("init2shocks: $exogenous is not an exogenous variable")
        push!(pairs, endogenous => exogenous)
    end
    blocks = get!(() -> Dict{String, Vector{Pair{String, String}}}(), context.workspaces, :init2shocks)
    blocks[String(get(field, "name", "default"))] = pairs
    return nothing
end

function init2shocks_of(context::Context, name::AbstractString, command::AbstractString)
    blocks = get(context.workspaces, :init2shocks, nothing)
    (blocks === nothing || !haskey(blocks, name)) && error("$command: there is no init2shocks block named $name")
    return blocks[name]
end

"""
    init2shocks_decomposition(z, initval, pairs, endogenous_names, exogenous_names) -> (z, labels)

The step `init2shocks` of plot_shock_decomposition.m (Dynare 7.2) on the shock decomposition `z` (variable × (shocks,
initial values, smoothed) × period): for each pair of `pairs`, the contribution of the initial value of the endogenous
variable (its column of the decomposition of the initial conditions `initval`) goes from the initial values to the shock.
`labels`: the names of the shocks, `<shock> + <variable>` for those of the pairs.
"""
function init2shocks_decomposition(z::Array{Float64, 3}, initval::Array{Float64, 3}, pairs, endogenous_names, exogenous_names)
    T = size(z, 3)
    size(initval, 3) >= T ||
        error("plot_shock_decomposition: init2shocks: the decomposition of the initial conditions has $(size(initval, 3)) periods, " *
              "the shock decomposition $T (it was computed on another sample)")
    z = copy(z)
    labels = String.(exogenous_names)
    for (endogenous, exogenous) in pairs
        j = findfirst(==(endogenous), endogenous_names)
        k = findfirst(==(exogenous), exogenous_names)
        labels[k] *= " + $endogenous"
        z[:, k, :] .+= view(initval, :, j, 1:T)
        z[:, end - 1, :] .-= view(initval, :, j, 1:T)
    end
    return z, labels
end

"""
    shock_decomposition!(context, field)

Handles `shock_decomposition`. Ported from matlab/shock_decomposition/shock_decomposition.m
(Dynare 7.2): the smoother of `calib_smoother` ([`evaluate_smoother!`](@ref)) at `parameter_set`
(default: the posterior mean after an MCMC, else the posterior mode), on the data of the command
(`datafile`, `first_obs`, `nobs`; by default those of the estimation), and the decomposition of
the smoothed variables (deviations from the steady state) into the contributions of the smoothed
shocks (from period 1, or 2 with `init_state = 1`) and of the initial values, with the
first-order decision rule. Stored in
`context.results.model_results[1].estimation.shock_decomposition` ([`ShockDecompositionResults`](@ref));
the smoother's results are not (as MATLAB). The variable list and `use_shock_groups` only
select what is plotted (unless `nograph`). Not supported yet (error): `with_epilogue` (the
preprocessor's JSON has no epilogue block), `forecast_type`, `colormap` and the options that
`calib_smoother` doesn't support.
"""
function shock_decomposition!(context::Context, field::Dict{String, Any})
    command = "shock_decomposition"
    opts, other = decomposition_options(field, command,
                                        ("no_graph.shock_decomposition", "shock_decomp.init_state",
                                         "plot_shock_decomp.use_shock_groups"))
    check_not_squeezed(context, command, (REALTIME_DECOMPOSITIONS..., :initval_decomposition))
    use_last_decomposition_options!(context, opts)
    endo = String.(get_endogenous(context.symboltable))
    varlist = String.(get(field, "symbol_list", String[]))
    isempty(varlist) && (varlist = endo[1:context.models[1].original_endogenous_nbr])
    varlist = endo[varlist_indices(varlist, endo)]
    init_state = Int(get(other, "shock_decomp.init_state", 0))
    parameter_set = shock_decomposition_parameter_set(context, opts.parameter_set, command)
    data = decomposition_dataset(context, opts, command)
    keep_decomposition_options!(context, opts)
    varobs = context.work.observed_variables
    s, _, dr = evaluate_smoother!(context, data.Y, varobs, opts; command = command, parameter_set = parameter_set,
                                  first_obs = data.first_obs, store = false)
    s === nothing && error("$command: the smoother failed")
    dev = smoothed_deviations(s, dr)
    epsilon = Matrix(transpose(s.smoothed_shocks))
    nshocks = size(epsilon, 1)
    z = zeros(size(dev, 1), nshocks + 2, size(dev, 2))
    z[:, nshocks + 2, :] .= dev
    decomposition_recursion!(z, dr, epsilon; first_shock_period = init_state + 1)
    sd = shock_decomposition_results(context)
    sd.shock_decomposition = z
    sd.parameter_set["shock_decomposition"] = parameter_set
    sd.periods = collect(Any, data.periods)
    if !get(other, "no_graph.shock_decomposition", false)
        plot_shock_decomposition_core(context, varlist; use_shock_groups = get(other, "plot_shock_decomp.use_shock_groups", ""))
    end
    return nothing
end

"""
    realtime_shock_decomposition!(context, field)

Handles `realtime_shock_decomposition`. Ported from
matlab/shock_decomposition/realtime_shock_decomposition.m (Dynare 7.2): for each sample end `j`
from `presample + 1` to `nobs` (effective `presample`: `min(max(1, presample of the estimation -
1), max(1, presample of the command))`, 1 when the command doesn't set it), the smoother on the
first `j` observations and the decomposition of its smoothed variables, extended by `forecast`
periods with zero shocks; stored as MATLAB stores them (`pool`, and `time_<j>` for `j` in
`save_realtime`) in `realtime_shock_decomposition`, `conditional_shock_decomposition`,
`realtime_forecast_shock_decomposition` and `realtime_conditional_shock_decomposition` of
[`ShockDecompositionResults`](@ref). `fast_realtime = [a:b]` runs the smoother only for the samples
ending in `a:b` (and `nobs`), and truncates the next longer one for the others, as MATLAB does.
"""
function realtime_shock_decomposition!(context::Context, field::Dict{String, Any})
    command = "realtime_shock_decomposition"
    opts, other = decomposition_options(field, command,
                                        ("no_graph.shock_decomposition", "shock_decomp.presample", "shock_decomp.forecast",
                                         "shock_decomp.save_realtime", "shock_decomp.fast_realtime",
                                         "plot_shock_decomp.use_shock_groups"))
    check_not_squeezed(context, command, (REALTIME_DECOMPOSITIONS..., :shock_decomposition, :initval_decomposition))
    use_last_decomposition_options!(context, opts)
    endo = String.(get_endogenous(context.symboltable))
    varlist = String.(get(field, "symbol_list", String[]))
    isempty(varlist) && (varlist = endo[1:context.models[1].original_endogenous_nbr])
    varlist = endo[varlist_indices(varlist, endo)]
    parameter_set = shock_decomposition_parameter_set(context, opts.parameter_set, command)
    # MATLAB: options_.shock_decomp.presample is NaN when the command doesn't set it, and
    # max(1, NaN) = 1, so the default is 1 (and the estimation's presample - 1 caps the option)
    presample = max(1, context.work.likelihood.presample - 1)
    presample = min(presample, max(1, Int(get(other, "shock_decomp.presample", 1))))
    forecast = Int(get(other, "shock_decomp.forecast", 0))
    tolist(v) = v isa AbstractVector ? collect(Int, v) : (v == 0 ? Int[] : [Int(v)])
    save_realtime = tolist(get(other, "shock_decomp.save_realtime", Int[]))
    fast_realtime = tolist(get(other, "shock_decomp.fast_realtime", Int[]))
    (opts.nobs == 0 && (isempty(context.work.data) || size(context.work.data, 1) == 0)) &&
        error("realtime_shock_decomposition: the nobs-option must be set.")
    data = decomposition_dataset(context, opts, command)
    keep_decomposition_options!(context, opts)
    # after a data command, nobs limits the vintages (MATLAB runs the smoother on the whole sample for each of them:
    # makedataset.m doesn't read options_.nobs then)
    nobs = opts.nobs > 0 ? min(opts.nobs, data.nobs) : data.nobs
    varobs = context.work.observed_variables
    n = context.models[1].endogenous_nbr
    nshocks = context.models[1].exogenous_nbr
    zreal = zeros(n, nshocks + 2, nobs + forecast)
    zcond = zeros(n, nshocks + 2, nobs)
    zfrcst = zeros(n, nshocks + 2, nobs + 1)
    sd = shock_decomposition_results(context)
    realtime = Dict{String, Array{Float64, 3}}()
    conditional = Dict{String, Array{Float64, 3}}()
    rforecast = Dict{String, Array{Float64, 3}}()
    rconditional = Dict{String, Array{Float64, 3}}()
    tmp_forecast = Dict{Int, Array{Float64, 3}}()
    # the smoother on the first jj observations: smoothed deviations, shocks, decision rule
    function smooth(jj)
        s, _, dr = evaluate_smoother!(context, data.Y[:, 1:jj], varobs, opts; command = command,
                                      parameter_set = parameter_set, first_obs = data.first_obs, store = false)
        s === nothing && error("$command: the smoother failed")
        return (dev = smoothed_deviations(s, dr), epsilon = Matrix(transpose(s.smoothed_shocks)), dr = dr)
    end
    init = true
    gend0 = 0
    local0 = nothing
    for j in (presample + 1):nobs
        if isempty(fast_realtime)
            loc = smooth(j)
            gend = size(loc.epsilon, 2)
        else
            if j < minimum(fast_realtime) && gend0 < j
                local0 = smooth(minimum(fast_realtime))
                gend0 = size(local0.epsilon, 2)
            end
            if j in fast_realtime && gend0 < j
                loc = smooth(j)
                gend = size(loc.epsilon, 2)
                gend0 = gend
                local0 = loc
            else
                if j > gend0
                    nn = j > maximum(fast_realtime) ? nobs : minimum(filter(>(j), fast_realtime))
                    local0 = smooth(nn)
                    gend0 = size(local0.epsilon, 2)
                end
                gend = j
                loc = (dev = local0.dev[:, 1:gend], epsilon = local0.epsilon, dr = local0.dr)
            end
        end
        dr = loc.dr
        dev = loc.dev
        epsilon = hcat(loc.epsilon[:, 1:gend], zeros(nshocks, forecast))
        z = zeros(n, nshocks + 2, gend + forecast)
        z[:, nshocks + 2, 1:gend] .= dev
        for i in 1:(gend + forecast)
            if i > 1
                if i > gend
                    z[:, nshocks + 2, i] .= dr.ghx * z[dr.states, nshocks + 2, i - 1]
                end
                z[:, 1:nshocks, i] .= dr.ghx * z[dr.states, 1:nshocks, i - 1]
                z[:, 1:nshocks, i] .+= dr.ghu .* transpose(epsilon[:, i])
            end
            z[:, nshocks + 1, i] .= z[:, nshocks + 2, i] .- vec(sum(z[:, 1:nshocks, i], dims = 2))
        end
        # the one-step decomposition of the update in period gend
        z1 = zeros(n, nshocks + 2)
        z1[:, nshocks + 2] .= dev[:, gend]
        z1[:, 1:nshocks] .+= dr.ghu .* transpose(epsilon[:, gend])
        z1[:, nshocks + 1] .= z1[:, nshocks + 2] .- vec(sum(z1[:, 1:nshocks], dims = 2))
        if forecast > 0 && forecast < j
            zn = zeros(n, nshocks + 2, forecast + 1)
            zn[:, nshocks + 2, :] .= dev[:, (gend - forecast):gend]
            for i in 1:(forecast + 1)
                if i > 1
                    zn[:, 1:nshocks, i] .= dr.ghx * zn[dr.states, 1:nshocks, i - 1]
                    zn[:, 1:nshocks, i] .+= dr.ghu .* transpose(epsilon[:, i + gend - forecast - 1])
                end
                zn[:, nshocks + 1, i] .= zn[:, nshocks + 2, i] .- vec(sum(zn[:, 1:nshocks, i], dims = 2))
            end
            (j - forecast) in save_realtime && (conditional["time_$(j - forecast)"] = zn)
        end
        if init
            zreal[:, :, 1:j] .= z[:, :, 1:j]
        elseif j < nobs
            zreal[:, :, j] .= z[:, :, gend]
        else
            zreal[:, :, j:end] .= z[:, :, gend:end]
        end
        zcond[:, :, j] .= z1
        j in save_realtime && (realtime["time_$j"] = z)
        if forecast > 0
            zfrcst[:, :, j + 1] .= z[:, :, gend + 1]
            tmp_forecast[j] = z[:, :, gend:end]
            j in save_realtime && (rforecast["time_$j"] = tmp_forecast[j])
            if j > forecast + presample
                for my in (j == nobs ? (forecast:-1:1) : (forecast:forecast))
                    f = tmp_forecast[j - my]
                    c = zreal[:, :, (j - my):j] .- f[:, :, 1:(my + 1)]
                    c[:, nshocks + 1, :] .+= f[:, nshocks + 2, 1:(my + 1)]
                    c[:, nshocks + 2, :] .= zreal[:, nshocks + 2, (j - my):j]
                    if (j - my) in save_realtime
                        rconditional["time_$(j - my)"] = c
                        sd.parameter_set["realtime_conditional_shock_decomposition"] = parameter_set
                    end
                end
            end
        end
        init = false
    end
    realtime["pool"] = zreal
    conditional["pool"] = zcond
    forecast > 0 && (rforecast["pool"] = zfrcst)
    sd.realtime_shock_decomposition = realtime
    sd.conditional_shock_decomposition = conditional
    sd.realtime_forecast_shock_decomposition = rforecast
    sd.realtime_conditional_shock_decomposition = rconditional
    sd.parameter_set["realtime_shock_decomposition"] = parameter_set
    sd.periods = collect(Any, data.periods)
    sd.parameter_set["conditional_shock_decomposition"] = parameter_set
    forecast > 0 && (sd.parameter_set["realtime_forecast_shock_decomposition"] = parameter_set)
    if !get(other, "no_graph.shock_decomposition", false)
        plot_shock_decomposition_core(context, varlist; realtime = 1,
                                      use_shock_groups = get(other, "plot_shock_decomp.use_shock_groups", ""))
    end
    return nothing
end

"""
    initial_condition_decomposition!(context, field)

Handles `initial_condition_decomposition`. Ported from
matlab/shock_decomposition/initial_condition_decomposition.m (Dynare 7.2): the smoother at the
default `parameter_set` of [`shock_decomposition!`](@ref) on the sample of the estimation, and
the decomposition of the smoothed variables into the contributions of the smoothed values of
each endogenous variable in period 1 (propagated with the decision rule, without shocks) and of
the shocks (the rest), in `initval_decomposition` of [`ShockDecompositionResults`](@ref). Then the
decomposition of the variables of the list is plotted (MATLAB always plots: its `nodisplay`
saves the graphs without showing them).
"""
function initial_condition_decomposition!(context::Context, field::Dict{String, Any})
    command = "initial_condition_decomposition"
    graph_options = ("initial_condition_decomp.nodisplay", "initial_condition_decomp.graph_format",
                     "initial_condition_decomp.steadystate", "initial_condition_decomp.type",
                     "initial_condition_decomp.diff", "initial_condition_decomp.flip",
                     "initial_condition_decomp.fig_name")
    opts, other = decomposition_options(field, command, graph_options)
    endo = String.(get_endogenous(context.symboltable))
    varlist = String.(get(field, "symbol_list", String[]))
    isempty(varlist) && (varlist = endo[1:context.models[1].original_endogenous_nbr])
    varlist = endo[varlist_indices(varlist, endo)]
    sd0 = context.results.model_results[1].estimation.shock_decomposition
    if sd0 === nothing || sd0.initval_decomposition === nothing
        compute_initval_decomposition!(context, opts, command)
    end
    plot_shock_decomposition_core(context, varlist; initval = true,
                                  steadystate = get(other, "initial_condition_decomp.steadystate", false) != false,
                                  type = String(get(other, "initial_condition_decomp.type", "")),
                                  diff = get(other, "initial_condition_decomp.diff", false) != false,
                                  flip = get(other, "initial_condition_decomp.flip", false) != false,
                                  fig_name = String(get(other, "initial_condition_decomp.fig_name", "")),
                                  formats = graph_formats(get(other, "initial_condition_decomp.graph_format", "eps")),
                                  display = !get(other, "initial_condition_decomp.nodisplay", false), record = false)
    return nothing
end

# The computation of initial_condition_decomposition.m, stored in `initval_decomposition` (without a graph: MATLAB's call
# with varlist = 0).
function compute_initval_decomposition!(context::Context, opts::SmootherCommandOptions, command::AbstractString)
    check_not_squeezed(context, command, (REALTIME_DECOMPOSITIONS..., :shock_decomposition))
    use_last_decomposition_options!(context, opts)
    parameter_set = shock_decomposition_parameter_set(context, opts.parameter_set, command)
    data = decomposition_dataset(context, opts, command)
    varobs = context.work.observed_variables
    s, _, dr = evaluate_smoother!(context, data.Y, varobs, opts; command = command, parameter_set = parameter_set,
                                  first_obs = data.first_obs, store = false)
    s === nothing && error("$command: the smoother failed")
    dev = smoothed_deviations(s, dr)
    n, gend = size(dev)
    z = zeros(n, n + 2, gend)
    z[:, n + 2, :] .= dev
    for i in 1:n
        z[i, i, 1] = dev[i, 1]
    end
    for i in 1:gend
        if i > 1
            z[:, 1:n, i] .= dr.ghx * z[dr.states, 1:n, i - 1]
        end
        z[:, n + 1, i] .= z[:, n + 2, i] .- vec(sum(z[:, 1:n, i], dims = 2))
    end
    sd = shock_decomposition_results(context)
    sd.initval_decomposition = z
    sd.parameter_set["initval_decomposition"] = parameter_set
    sd.periods = collect(Any, data.periods)
    return nothing
end

"""
    squeeze_shock_decomposition!(context, field)

Handles `squeeze_shock_decomposition`. Ported from
matlab/shock_decomposition/squeeze_shock_decomposition.m (Dynare 7.2): keeps only the variables of
the list and those already plotted by `plot_shock_decomposition` in every stored decomposition;
`i_var` records them.
"""
function squeeze_shock_decomposition!(context::Context, field::Dict{String, Any})
    sd = context.results.model_results[1].estimation.shock_decomposition
    endo = String.(get_endogenous(context.symboltable))
    my_vars = sd === nothing ? Int[] : copy(sd.plot_i_var)
    if haskey(field, "symbol_list")
        my_vars = vcat(varlist_indices(String.(field["symbol_list"]), endo), my_vars)
    end
    if isempty(my_vars)
        println("Nothing has been squeezed: there is no list of variables for it!")
        return nothing
    end
    i_var = varlist_indices(endo[my_vars], endo)
    sd === nothing && (sd = shock_decomposition_results(context))
    sd.plot_i_var = i_var
    sd.i_var = i_var
    sd.shock_decomposition === nothing || (sd.shock_decomposition = sd.shock_decomposition[i_var, :, :])
    for d in (sd.realtime_conditional_shock_decomposition, sd.realtime_forecast_shock_decomposition,
              sd.realtime_shock_decomposition, sd.conditional_shock_decomposition)
        for (k, v) in d
            d[k] = v[i_var, :, :]
        end
    end
    sd.initval_decomposition === nothing || (sd.initval_decomposition = sd.initval_decomposition[i_var, :, :])
    return nothing
end

graph_formats(v) = v isa AbstractVector ? String.(v) : [String(v)]

"""
    plot_shock_decomposition_core(context, varlist; realtime = 0, vintage = 0, use_shock_groups = "",
                                  type = "", diff = false, flip = false, initval = false, graph = true,
                                  display = true, record = true, formats = ["png"], fig_name = "", init2shocks = "")

The numerical steps of matlab/shock_decomposition/plot_shock_decomposition.m (Dynare 7.2) and the
graphs (`graph`): the decomposition to plot (`realtime` 0: `shock_decomposition` (or, with
`initval`, `initval_decomposition`); 1: the realtime pool or vintage `time_<vintage>`; 2: the
conditional (one-step ahead) pool or vintage; 3: the forecast pool or vintage), the attribution of
initial values to shocks (`init2shocks`: the name of a block, [`init2shocks_decomposition`](@ref); as in MATLAB, only
with `realtime` 0, and the decomposition of the initial conditions is computed and stored if it wasn't), the grouping of
the shocks (`use_shock_groups`: [`shock_groups_decomposition`](@ref)), `diff` (first
differences), `type` (`qoq`, default: as is; `yoy`: sums of four periods; `aoa` is not supported
yet), `flip` (sign change). One graph per variable of `varlist`, saved in the model's `graphs`
folder. With `record`, the plotted variables are added to `plot_i_var` (MATLAB's
`oo_.plot_shock_decomposition_info.i_var`, unless the decompositions are squeezed). Returns the
decomposition (variable × component × period) and the labels of its components.
"""
function plot_shock_decomposition_core(context::Context, varlist; realtime::Int = 0, vintage::Int = 0,
                                       use_shock_groups = "", type::AbstractString = "", diff::Bool = false,
                                       flip::Bool = false, initval::Bool = false, graph::Bool = true,
                                       display::Bool = true, record::Bool = true, formats = ["png"],
                                       fig_name::AbstractString = "", steadystate::Bool = false,
                                       init2shocks::AbstractString = "")
    command = "plot_shock_decomposition"
    sd = context.results.model_results[1].estimation.shock_decomposition
    sd === nothing && error("$command: no shock decomposition is stored (run shock_decomposition first)")
    steadystate && error("$command: the steadystate option is not supported yet")
    rows = isempty(sd.i_var) ? sd.endogenous_names : sd.endogenous_names[sd.i_var]
    exist_varlist = !isempty(varlist)
    exist_varlist || (varlist = sd.endogenous_names[1:context.models[1].original_endogenous_nbr])
    i_var = varlist_indices(varlist, rows)
    if record && exist_varlist && isempty(sd.i_var)
        sd.plot_i_var = isempty(sd.plot_i_var) ? i_var : sort(unique(vcat(i_var, sd.plot_i_var)))
    end
    getz(d, key, what) = haskey(d, key) ? d[key] : error("$command: there is no $what $key (run realtime_shock_decomposition with save_realtime first)")
    offset = 0
    if realtime == 0
        z = initval ? sd.initval_decomposition : sd.shock_decomposition
        z === nothing && error("$command: no $(initval ? "initial condition" : "shock") decomposition is stored")
        parameter_set = get(sd.parameter_set, initval ? "initval_decomposition" : "shock_decomposition", "")
    elseif realtime == 1
        z = getz(sd.realtime_shock_decomposition, vintage > 0 ? "time_$vintage" : "pool", "realtime shock decomposition")
        parameter_set = get(sd.parameter_set, "realtime_shock_decomposition", "")
    elseif realtime == 2
        z = vintage > 0 ? getz(sd.realtime_conditional_shock_decomposition, "time_$vintage", "conditional shock decomposition") :
            getz(sd.conditional_shock_decomposition, "pool", "conditional shock decomposition")
        vintage > 0 && (offset = vintage - 1)
        parameter_set = get(sd.parameter_set, "realtime_conditional_shock_decomposition", "")
    elseif realtime == 3
        z = getz(sd.realtime_forecast_shock_decomposition, vintage > 0 ? "time_$vintage" : "pool", "forecast shock decomposition")
        vintage > 0 && (offset = vintage - 1)
        parameter_set = get(sd.parameter_set, "realtime_forecast_shock_decomposition", "")
    else
        error("$command: realtime must be 0, 1, 2 or 3")
    end
    labels = initval ? vcat(sd.endogenous_names, ["Shocks", "Smoothed"]) :
             vcat(sd.exogenous_names, ["Initial values", "Smoothed"])
    init2shocks != "" && (initval || realtime != 0) && (init2shocks = "")
    if init2shocks != ""
        pairs = init2shocks_of(context, init2shocks, command)
        if sd.initval_decomposition === nothing
            opts = SmootherCommandOptions(parameter_set = parameter_set)
            periods0 = sd.periods
            compute_initval_decomposition!(context, opts, "initial_condition_decomposition")
            sd.periods = periods0
        end
        z, shock_labels = init2shocks_decomposition(z, sd.initval_decomposition, pairs, sd.endogenous_names, sd.exogenous_names)
        labels = vcat(shock_labels, ["Initial values", "Smoothed"])
    end
    if !initval && use_shock_groups != "" && use_shock_groups != false
        z, labels = shock_groups_decomposition(z, shock_groups_of(context, use_shock_groups, command), sd.exogenous_names)
    end
    if diff
        z = copy(z)
        z[:, :, 2:end] .= z[:, :, 2:end] .- z[:, :, 1:(end - 1)]
        z[:, :, 1] .= NaN
    end
    periods = string.(sd.periods)
    if type == "yoy"
        z = z[:, :, 1:(end - 3)] .+ z[:, :, 2:(end - 2)] .+ z[:, :, 3:(end - 1)] .+ z[:, :, 4:end]
        offset += 3
    elseif type == "aoa"
        error("$command: type = aoa is not supported yet")
    elseif !(type in ("", "qoq"))
        error("plot_shock_decomposition:: Wrong type")
    end
    flip && (z = -z)
    if graph
        T = size(z, 3)
        labs = [offset + t <= length(periods) ? periods[offset + t] : "$(isempty(periods) ? "" : periods[end])+$(offset + t - length(periods))"
                for t in 1:T]
        path = joinpath(context.modfileinfo.modfilepath, "graphs")
        mkpath(path)
        what = initval ? "initval_decomposition" : "shock_decomposition"
        title0 = (initval ? "Initial condition decomposition" : "Historical shock decomposition") *
                 (isempty(fig_name) ? "" : " $fig_name") * (isempty(init2shocks) ? "" : " init2shocks") *
                 (isempty(parameter_set) ? "" : " ($parameter_set)")
        for i in i_var
            name = rows[i]
            plot_shock_decomposition_graph(z[i, :, :], labels, labs, "$title0: $name",
                                           joinpath(path, "$(basename(context.modfileinfo.modfilepath))_$(what)$(isempty(type) ? "" : "_" * type)$(isempty(init2shocks) ? "" : "_init2shocks")_$(name)");
                                           formats = formats, display = display)
        end
    end
    return z, labels
end

"""
    plot_shock_decomposition!(context, field)

Handles `plot_shock_decomposition` ([`plot_shock_decomposition_core`](@ref)): options `realtime`,
`vintage`, `use_shock_groups`, `init2shocks`, `type` (`qoq`, `yoy`), `diff`, `flip`, `fig_name`,
`graph_format`, `nodisplay`, `nograph` (the plotted variables are still recorded, as in MATLAB);
the others raise an error. As MATLAB's set_default_plot_shock_decomposition_options.m, the
options don't persist from one call to the next. Returns what
[`plot_shock_decomposition_core`](@ref) returns.
"""
function plot_shock_decomposition!(context::Context, field::Dict{String, Any})
    command = "plot_shock_decomposition"
    o = Dict{String, Any}()
    for (k, v) in get(field, "options", Dict{String, Any}())
        key = replace(k, r"^plot_shock_decomp\." => "")
        key in ("realtime", "vintage", "use_shock_groups", "init2shocks", "type", "diff", "flip", "fig_name", "graph_format",
                "nodisplay", "no_graph.plot_shock_decomposition") ||
            error("$command: option $key is not supported yet")
        o[key] = v
    end
    tobool(v) = v != false && v != 0
    return plot_shock_decomposition_core(context, String.(get(field, "symbol_list", String[]));
                                  realtime = Int(get(o, "realtime", 0)), vintage = Int(get(o, "vintage", 0)),
                                  use_shock_groups = get(o, "use_shock_groups", ""), type = String(get(o, "type", "")),
                                  diff = tobool(get(o, "diff", false)), flip = tobool(get(o, "flip", false)),
                                  fig_name = String(get(o, "fig_name", "")),
                                  formats = graph_formats(get(o, "graph_format", "eps")),
                                  display = !tobool(get(o, "nodisplay", false)),
                                  graph = !tobool(get(o, "no_graph.plot_shock_decomposition", false)),
                                  init2shocks = String(get(o, "init2shocks", "")))
end
