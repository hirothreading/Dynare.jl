# Small commands of MATLAB Dynare 7.2: `dsample`, `set_dynare_seed`, `estimated_params_bounds`,
# `estimated_params_remove` (`histval` and `histval_file` are in initialization.jl).
#
# Ported from MATLAB Dynare 7.2 (Dynare Team, GPL-3): matlab/dsample.m, matlab/dyn2vec.m,
# matlab/set_dynare_seed.m, matlab/set_dynare_seed_local_options.m, and the code the preprocessor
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
