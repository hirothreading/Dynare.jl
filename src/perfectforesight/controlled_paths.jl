# The block `perfect_foresight_controlled_paths`: the path of an endogenous variable is imposed in some periods and an
# exogenous variable is left free in exchange. Ported from matlab/perfect-foresight-models/controlled_paths_by_period.m and
# controlled_paths_substitute_stacked_jacobian.m (Dynare 7.2), Copyright (C) Dynare Team, GPL-3. The solvers that use it are in
# deterministic_simulation.jl.

"""
    ControlledPath

One entry of a `perfect_foresight_controlled_paths` block (MATLAB's `M_.perfect_foresight_controlled_paths(i)`): the endogenous
variable `exogenize_id` takes `value` in `periods` (integers or dates) and the exogenous variable `endogenize_id` is left free
there. `learnt_in` is the informational period (an integer or a date; 1 without the option; `missing` when the preprocessor
doesn't write it: the pinned build drops it).
"""
struct ControlledPath
    exogenize_id::Int
    endogenize_id::Int
    periods::Vector{Any}
    value::Float64
    learnt_in::Any
end

"""
    ControlledPeriod

What is controlled in one simulation period (MATLAB's `controlled_paths_by_period(p)`): the endogenous variables
`exogenize_id`, set to `values`, the exogenous variables `endogenize_id` that are left free, pairwise, and the informational
periods `learnt_in` of the entries.
"""
struct ControlledPeriod
    exogenize_id::Vector{Int}
    endogenize_id::Vector{Int}
    values::Vector{Float64}
    learnt_in::Vector{Int}
end
ControlledPeriod() = ControlledPeriod(Int[], Int[], Float64[], Int[])
Base.:(==)(a::ControlledPeriod, b::ControlledPeriod) =
    a.exogenize_id == b.exogenize_id && a.endogenize_id == b.endogenize_id && a.values == b.values && a.learnt_in == b.learnt_in
Base.isempty(c::ControlledPeriod) = isempty(c.exogenize_id)

# one element per simulation period; empty without controlled path (MATLAB's [])
const ControlledPaths = Vector{ControlledPeriod}

controlled_path_list(context::Context) = get(context.workspaces, :controlled_paths, ControlledPath[])::Vector{ControlledPath}

"""
    controlled_paths!(context, field)

`perfect_foresight_controlled_paths` block, with its option `learnt_in` (not passed on by the pinned preprocessor): kept as declared for `perfect_foresight_setup` and
`perfect_foresight_with_expectation_errors_setup`. Several blocks add up.
"""
function controlled_paths!(context::Context, field::Dict{String,Any})
    list = get!(context.workspaces, :controlled_paths, ControlledPath[])::Vector{ControlledPath}
    learnt_in = haskey(field, "learnt_in") ? learnt_in_value(field["learnt_in"]) : missing
    for path in field["paths"]
        exogenize = context.symboltable[path["exogenize"]].orderintype
        endogenize = context.symboltable[path["endogenize"]].orderintype
        for v in path["values"]
            push!(list, ControlledPath(exogenize, endogenize, shock_period_list(simulation_date(v["period1"]), simulation_date(v["period2"])),
                                       Float64(dynare_parse_eval(string(v["value"]), context)), learnt_in))
        end
    end
    return nothing
end

"""
    controlled_paths_by_period(context, periods, first_period; info_period = nothing) -> ControlledPaths

The controlled paths of the `perfect_foresight_controlled_paths` blocks, period by period, with MATLAB's checks: a variable
exogenized or endogenized twice in a period, an exogenous variable that is also in a `shocks` block in that period, periods before
`learnt_in`. With `info_period` (expectation errors), only the blocks learnt up to that period count, and a block replaces what an
earlier one said of the same pair of variables. Without it every block counts, whatever its `learnt_in`, as in MATLAB. Ported
from matlab/perfect-foresight-models/controlled_paths_by_period.m (Dynare 7.2).

With `info_period`, an error when the preprocessor didn't write `learnt_in`: the paths would silently be known from period 1.
"""
function controlled_paths_by_period(context::Context, periods::Int, first_period; info_period::Union{Nothing,Int} = nothing)
    list = controlled_path_list(context)
    isempty(list) && return ControlledPeriod[]
    if any(c -> ismissing(c.learnt_in), list)
        isnothing(info_period) ||
            error("perfect_foresight_controlled_paths: the preprocessor in use does not pass on the option learnt_in of the block, which perfect_foresight_with_expectation_errors_setup needs; use the preprocessor of Dynare 7.2 (environment variable DYNARE_PREPROCESSOR)")
        list = [ControlledPath(c.exogenize_id, c.endogenize_id, c.periods, c.value, coalesce(c.learnt_in, 1)) for c in list]
    end
    endo_names = get_endogenous(context.symboltable)
    exo_names = get_exogenous(context.symboltable)
    if isnothing(first_period) && any(c -> !(c.learnt_in isa Integer) || any(p -> !(p isa Integer), c.periods), list)
        error("perfect_foresight_controlled_paths: a period or the learnt_in option is specified using a date but neither first_simulation_period nor last_simulation_period option was passed")
    end
    controlled = [ControlledPeriod() for _ in 1:periods]
    for c in list
        learnt_in = pfwee_index(c.learnt_in, first_period)
        !isnothing(info_period) && learnt_in > info_period && continue
        prange = [pfwee_index(p, first_period) for p in c.periods]
        if !isnothing(info_period) && any(<(learnt_in), prange)
            error("perfect_foresight_controlled_paths(learnt_in=$learnt_in)/shock_paths(learnt_in=$learnt_in)+exogenize: the periods are inconsistent with the learnt_in value")
        end
        for p in prange
            1 <= p <= periods ||
                error("perfect_foresight_controlled_paths: variable $(endo_names[c.exogenize_id]) is exogenized in period $p, outside the simulation (periods 1 to $periods)")
            cp = controlled[p]
            i = findfirst(j -> cp.exogenize_id[j] == c.exogenize_id && cp.endogenize_id[j] == c.endogenize_id &&
                               cp.learnt_in[j] < learnt_in, eachindex(cp.exogenize_id))
            if isnothing(i)
                push!(cp.exogenize_id, c.exogenize_id)
                push!(cp.endogenize_id, c.endogenize_id)
                push!(cp.values, c.value)
                push!(cp.learnt_in, learnt_in)
            else
                cp.values[i] = c.value
                cp.learnt_in[i] = learnt_in
            end
        end
    end
    for (p, cp) in enumerate(controlled)
        for (ids, names, what) in ((cp.exogenize_id, endo_names, "exogenized"), (cp.endogenize_id, exo_names, "endogenized"))
            i = findfirst(j -> ids[j] in view(ids, 1:j-1), eachindex(ids))
            isnothing(i) ||
                error("perfect_foresight_controlled_paths/shock_paths+exogenize: variable $(names[ids[i]]) is $what two times in period $p")
        end
    end
    for s in deterministic_shocks(context)
        s.exo_det && continue
        bare = s.learnt_in == 1 && s.learnt_type == :level    # M_.det_shocks; the others are in M_.learnt_shocks
        bare || !isnothing(info_period) || continue
        learnt_in = pfwee_index(s.learnt_in, first_period)
        !bare && learnt_in > info_period && continue
        for q in s.periods
            p = pfwee_index(q, first_period)
            1 <= p <= periods && s.exo_id in controlled[p].endogenize_id || continue
            block = bare ? "shocks" : "shocks(learnt_in=$learnt_in)"
            error("Exogenous variable $(exo_names[s.exo_id]) is present in both the $block and the perfect_foresight_controlled_paths in period $p")
        end
    end
    return controlled
end

"""
    check_controlled_paths(context, controlled, o)

The options of the solver and the kinds of model that MATLAB doesn't accept with controlled paths. Ported from
matlab/perfect-foresight-models/perfect_foresight_solver_core.m and sim1.m (Dynare 7.2).
"""
function check_controlled_paths(context::Context, controlled::ControlledPaths, o)
    isempty(controlled) && return nothing
    m = context.models[1]
    if o.lmmcp || (o.stack_solve_algo == 7 && o.solve_algo in (10, 11))
        error("perfect_foresight_controlled_paths or shock_paths+exogenize is not available for mixed-complementarity problems (LMMCP or PATH solvers)")
    elseif m.maximum_endo_lead == 0 || m.maximum_endo_lag == 0
        error("perfect_foresight_controlled_paths or shock_paths+exogenize is not available with purely backward, purely forward or static models")
    elseif o.stack_solve_algo == 7 && o.linear_approximation
        error("The combination of the linear or linear_approximation option, stack_solve_algo=7 and perfect_foresight_controlled_paths or shock_paths+exogenize is not supported")
    elseif o.endogenous_terminal_period
        error("The endogenous_terminal_period option not available with perfect_foresight_controlled_paths or shock_paths+exogenize")
    end
    return nothing
end

"""
    check_homotopy_exclude_varexo(context, controlled, excluded)

An exogenous variable left free by a controlled path can't be in `homotopy_exclude_varexo` (`perfect_foresight_solver.m`, Dynare
7.2, which names another variable in its message, or fails on an index 0).
"""
function check_homotopy_exclude_varexo(context::Context, controlled::ControlledPaths, excluded::Vector{String})
    (isempty(controlled) || isempty(excluded)) && return nothing
    exo_names = get_exogenous(context.symboltable)
    for cp in controlled, i in cp.endogenize_id
        exo_names[i] in excluded &&
            error("Exogenous $(exo_names[i]) cannot be in the homotopy_exclude_varexo option and a perfect_foresight_controlled_paths or shock_paths+exogenize block at the same time")
    end
    return nothing
end

# the imposed values in the paths of the endogenous variables (`ml` columns of initial conditions first)
function impose_controlled_values!(endo::AbstractMatrix{Float64}, controlled::ControlledPaths, ml::Int)
    for (p, cp) in enumerate(controlled), (i, v) in zip(cp.exogenize_id, cp.values)
        endo[i, ml+p] = v
    end
    return endo
end

"""
    update_controlled_paths!(endo, exo, step, controlled, ml)

After a step `step` (variables x periods) of the stacked system: where an exogenous variable is left free, the row of the
variable that is controlled holds the change of that exogenous variable; the controlled variable keeps its value.
"""
function update_controlled_paths!(endo::AbstractMatrix{Float64}, exo::AbstractMatrix{Float64}, step::AbstractMatrix{Float64},
                                  controlled::ControlledPaths, ml::Int)
    for (p, cp) in enumerate(controlled), (i, j) in zip(cp.exogenize_id, cp.endogenize_id)
        exo[ml+p, j] += step[i, p]
    end
    return impose_controlled_values!(endo, controlled, ml)
end
