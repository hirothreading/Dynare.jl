# Deterministic simulations as MATLAB Dynare 7.2 runs them (`perfect_foresight_setup`,
# `perfect_foresight_solver`, `simul`). Ported from
# matlab/perfect-foresight-models/perfect_foresight_setup.m, make_ex_.m, make_y_.m,
# perfect_foresight_solver.m (homotopy_loop, create_scenario), perfect_foresight_solver_core.m,
# sim1.m, sim1_lbj.m (stopping rule), sim1_linear.m, sim1_purely_backward.m,
# sim1_purely_forward.m, sim1_purely_static.m, solve_stacked_problem.m and compute_maxerror.m
# (Dynare 7.2), Copyright (C) Dynare Team, GPL-3.

"""
    PerfectForesightSetup72

State left by `perfect_foresight_setup` (MATLAB's `oo_.endo_simul`, `oo_.exo_simul`,
`oo_.steady_state`, `oo_.initial_steady_state`, ...). `endo_simul` is
`endogenous_nbr × (maximum_lag + periods + maximum_lead)`, `exo_simul`
`(maximum_lag + periods + maximum_lead) × exogenous_nbr`, as in MATLAB.
"""
mutable struct PerfectForesightSetup72
    periods::Int
    first_simulation_period::Any
    endo_simul::Matrix{Float64}
    exo_simul::Matrix{Float64}
    steady_state::Vector{Float64}
    exo_steady_state::Vector{Float64}
    initial_steady_state::Vector{Float64}
    initial_exo_steady_state::Vector{Float64}
    endval_steady::Bool
    endval_steady_nocheck::Bool
    controlled_paths::ControlledPaths    # empty without a perfect_foresight_controlled_paths block
end
PerfectForesightSetup72(args::Vararg{Any,10}) = PerfectForesightSetup72(args..., ControlledPeriod[])

"""
    PartialSimulation72

A simulation of a share of the shocks (MATLAB's `oo_.deterministic_simulation.sim1` and `sim2`), from which the linearization
fallbacks of the homotopy extrapolate.
"""
struct PartialSimulation72
    endo_simul::Matrix{Float64}
    exo_simul::Matrix{Float64}
    steady_state::Vector{Float64}
    exo_steady_state::Vector{Float64}
    homotopy_completion_share::Float64
end

"""
    DeterministicSimulationResults

MATLAB's `oo_.deterministic_simulation` after `perfect_foresight_solver`: `status` (true when
the solution was found), `error` (largest absolute residual of the stacked system),
`iterations` (Newton iterations of the last solve; `missing` when MATLAB reports none:
`stack_solve_algo=7`, purely backward/forward/static models, `linear_approximation`),
`homotopy_iterations`, `homotopy_completion_share`, `homotopy_linearization` and
`homotopy_marginal_linearization`, with the simulated `endo_simul` and `exo_simul` (same layout
as `PerfectForesightSetup72`) and the `steady_state` used as terminal condition;
`controlled_paths_by_period` (one `ControlledPeriod` per period, empty without controlled paths; after
the expectation-errors solver, that of the last problem solved); `sim1` and `sim2`, the partial
simulations of the two linearization fallbacks (`nothing` when they weren't used).
"""
mutable struct DeterministicSimulationResults
    status::Bool
    error::Float64
    iterations::Union{Int,Missing}
    homotopy_iterations::Int
    homotopy_completion_share::Float64
    homotopy_linearization::Bool
    homotopy_marginal_linearization::Bool
    endo_simul::Matrix{Float64}
    exo_simul::Matrix{Float64}
    steady_state::Vector{Float64}
    controlled_paths_by_period::ControlledPaths
    sim1::Union{Nothing,PartialSimulation72}
    sim2::Union{Nothing,PartialSimulation72}
end

"""
    deterministic_simulation(context = context)

The results of the last `perfect_foresight_solver` (`DeterministicSimulationResults`), or
`nothing`.
"""
deterministic_simulation(context::Context = context) =
    get(context.workspaces, :deterministic_simulation, nothing)

const PF_SETUP_OPTIONS = ("periods", "datafile", "simul.first_simulation_period",
                          "simul.last_simulation_period", "simul.endval_steady",
                          "simul.endval_steady_nocheck")

# a period of the preprocessor's JSON: an integer or a date, annual ones (dates('2001Y')) included, which parse_dynare_date
# doesn't read
function simulation_date(s)
    # a sum of a date and integers (2000Q1+2), which the preprocessor writes dates('2000Q1')+2
    sum = s isa AbstractString ? match(r"^(dates\('[^']*'\))((?:\+\d+)+)$", s) : nothing
    isnothing(sum) || return shift_date(simulation_date(sum.captures[1]), Base.sum(parse.(Int, split(sum.captures[2], '+'; keepempty = false))))
    m = s isa AbstractString ? match(r"^(?:dates\(')?(-?\d+)[YyAa]1?(?:'\))?$", s) : nothing
    return isnothing(m) ? parse_dynare_date(s) : YearSE(parse(Int, m.captures[1]))
end

# number of periods from d1 to d2 (dates of the same frequency)
date_difference(d2, d1) = date_index(d2) - date_index(d1)

"""
    perfect_foresight_setup!(context, field)

`perfect_foresight_setup` command: builds the initial guess and the paths of the exogenous
variables as `make_ex_.m` and `make_y_.m` do (Dynare 7.2). A `shock_paths` block with a period `end` leaves the state of an
`endval` block, as in MATLAB: the steady state becomes the initial one, and the terminal values of the exogenous variables are those
of the block.
"""
function perfect_foresight_setup!(context::Context, field = Dict{String,Any}())
    options = get(field, "options", Dict{String,Any}())
    for k in keys(options)
        k in PF_SETUP_OPTIONS || error("perfect_foresight_setup: option $k is not supported by Dynare.jl")
    end
    m = context.models[1]
    # MATLAB fills oo_.exo_det_simul (make_ex_.m); not ported
    m.exogenous_deterministic_nbr == 0 ||
        error("perfect_foresight_setup: models with varexo_det are not supported by Dynare.jl yet")
    n = m.endogenous_nbr
    nx = m.exogenous_nbr
    ml = m.maximum_lag
    mlead = m.maximum_lead
    # MATLAB's options_.periods: the periods option, else the number of periods left by an
    # earlier initval_file (histvalf_initvalf.m)
    periods = Int(get(options, "periods", get(context.workspaces, :initval_file_periods, 0)))
    first_period = haskey(options, "simul.first_simulation_period") ?
        simulation_date(options["simul.first_simulation_period"]) : nothing
    last_period = haskey(options, "simul.last_simulation_period") ?
        simulation_date(options["simul.last_simulation_period"]) : nothing
    if periods == 0
        if isnothing(first_period) || isnothing(last_period)
            error("Options first_simulation_period and last_simulation_period must be set when periods is not provided")
        end
        periods = date_difference(last_period, first_period) + 1
        periods > 0 || error("perfect_foresight_setup: last_simulation_period must come after first_simulation_period")
    elseif !isnothing(first_period) && !isnothing(last_period)
        periods == date_difference(last_period, first_period) + 1 ||
            error("Options first_simulation_period, last_simulation_period and periods are inconsistent")
    elseif !isnothing(first_period)
        last_period = shift_date(first_period, periods - 1)
    elseif !isnothing(last_period)
        first_period = shift_date(last_period, -(periods - 1))
    end
    endval_steady = get(options, "simul.endval_steady", false) == true
    endval_steady_nocheck = get(options, "simul.endval_steady_nocheck", false) == true
    if endval_steady && mlead == 0
        error("PERFECT_FORESIGHT_SETUP: Option endval_steady cannot be used on a purely backward or static model.")
    end
    shocks = filter(s -> s.learnt_in == 1, deterministic_shocks(context))
    mess = String[]
    exo_names = get_exogenous(context.symboltable)
    for s in shocks
        if any(p -> !(p isa Integer), s.periods) && isnothing(last_period)
            error("PERFECT_FORESIGHT_SETUP: temporary shocks are specified using dates but neither first_simulation_period nor last_simulation_period option was passed")
        end
        if any(p -> p isa Integer ? p > periods : date_index(p) > date_index(last_period), s.periods)
            push!(mess, "   At least one expected value for $(exo_names[s.exo_id]) has been declared after the terminal period.")
        end
    end
    if !isempty(mess)
        println("\nPERFECT_FORESIGHT_SETUP: Problem with the declaration of the expected shocks:\n", join(unique(mess), "\n"))
        error("PERFECT_FORESIGHT_SETUP: Please check the declaration of the shocks or increase the number of periods in the simulation.")
    end
    isnothing(last_period) && any(b -> b.contains_date, shock_path_blocks(context)) &&
        error("perfect_foresight_setup: the shock_paths block contains dates but neither first_simulation_period nor last_simulation_period option was passed")
    controlled = controlled_paths_by_period(context, periods, first_period)
    trends = context.results.model_results[1].trends
    ss, xss = current_steady_state(context)
    if context.modfileinfo.has_endval
        initial_ss = isempty(trends.endogenous_steady_state) ? zeros(n) : Vector{Float64}(trends.endogenous_steady_state)
        initial_xss = isempty(trends.exogenous_steady_state) ? zeros(nx) : Vector{Float64}(trends.exogenous_steady_state)
    else
        initial_ss = Float64[]
        initial_xss = Float64[]
    end
    if any(b -> b.contains_endval, shock_path_blocks(context))
        # a permanent shock in a shock_paths block: the current steady state becomes the initial one, as after an endval block
        initial_ss, initial_xss = copy(ss), copy(xss)
    end
    ncol = ml + periods + mlead
    # initval_file (oo_.initval_series): rows orig_maximum_lag - maximum_lag + 1 to
    # orig_maximum_lag + periods + maximum_lead of the file's observations (make_y_.m, make_ex_.m)
    series = get(context.workspaces, :initval_series, nothing)
    if !isnothing(series)
        rows = (m.orig_maximum_lag - ml + 1):(m.orig_maximum_lag + periods + mlead)
        last(rows) <= size(series, 1) ||
            error("perfect_foresight_setup: initval_file: the data hold $(size(series, 1)) observations; $(last(rows)) are needed for $periods periods (MATLAB: Index exceeds the number of array elements)")
        series = series[rows, :]
    end
    # make_ex_.m
    if isnothing(series)
        exo_simul = repeat(transpose(xss), ncol, 1)
        if !isempty(initial_xss)
            exo_simul[1:ml, :] .= transpose(initial_xss)
        end
    else
        exo_simul = nx > 0 ? series[:, n .+ (1:nx)] : zeros(ncol, nx)
    end
    for s in shocks
        for p in s.periods
            k = p isa Integer ? p + ml : date_difference(p, first_period) + 1 + ml
            if k < 1 || (!(p isa Integer) && k <= 1)
                error("make_ex_: some shocks are set at a date before the first simulation period")
            elseif p isa Integer && k == 0
                error("make_ex_: The model does not have lags, so you cannot set values for period 0")
            end
            if s.type == :level
                exo_simul[k, s.exo_id] = s.value
            elseif s.type == :multiply_steady_state
                exo_simul[k, s.exo_id] = xss[s.exo_id] * s.value
            else
                isempty(initial_xss) &&
                    error("Option relative_to_initval of mshocks block cannot be used without an endval block")
                exo_simul[k, s.exo_id] = initial_xss[s.exo_id] * s.value
            end
        end
    end
    terminal = shock_paths_exo_simul!(exo_simul, context, periods, first_period)
    isnothing(terminal) || (xss = terminal)
    # make_y_.m
    if isnothing(series)
        endo_simul = repeat(ss, 1, ncol)
        if !isempty(initial_ss)
            endo_simul[:, 1:ml] .= initial_ss
        end
    else
        endo_simul = permutedims(series[:, 1:n])
    end
    work = context.work
    if context.modfileinfo.has_histval && !isempty(work.histval) && ml > 0
        # MATLAB 7.2: M_.endo_histval and M_.exo_histval hold the histval values and 0 for the
        # variables the block doesn't set (test/parity/perfect_foresight case s09)
        isempty(initial_ss) || error("histval and endval cannot be used simultaneously")
        hv = work.histval
        nh = size(hv, 1)
        for l in 1:ml
            row = nh - ml + l
            row < 1 && continue
            for col in 1:min(size(hv, 2), n + nx)
                v = coalesce(hv[row, col], 0.0)
                col <= n ? (endo_simul[col, l] = v) : (exo_simul[l, col - n] = v)
            end
        end
    end
    datafile = get(options, "datafile", "")
    if !isempty(datafile)
        read_pf_datafile!(context, datafile, endo_simul, exo_simul)
    end
    if !isnothing(terminal)
        trends.endogenous_steady_state = copy(initial_ss)
        trends.exogenous_steady_state = copy(initial_xss)
        trends.endogenous_terminal_steady_state = copy(ss)
        trends.exogenous_terminal_steady_state = copy(xss)
        context.modfileinfo.has_endval = true
        context.modfileinfo.initval_is_reset = false
    end
    setup = PerfectForesightSetup72(periods, first_period, endo_simul, exo_simul, ss, xss,
                                    initial_ss, initial_xss, endval_steady, endval_steady_nocheck, controlled)
    context.workspaces[:perfect_foresight_setup] = setup
    delete!(context.workspaces, :perfect_foresight_state)
    work.perfect_foresight_setup["periods"] = periods
    work.perfect_foresight_setup["datafile"] = datafile
    return setup
end

"""
    read_pf_datafile!(context, datafile, endo_simul, exo_simul)

`datafile` option of `perfect_foresight_setup`: MATLAB reads a `.m`, `.mat`, `.xls` or `.xlsx`
file; Dynare.jl reads a `.csv` file (the same name with `.csv`, next to the `.mod` file) with one
column per variable (named in the first line) and one row per period, from the initial period to
the terminal one. Variables absent from the file keep their value.
"""
function read_pf_datafile!(context::Context, datafile::String, endo_simul, exo_simul)
    dir = dirname(context.modfileinfo.modfilepath)
    base = splitext(datafile)[1]
    candidates = [datafile, base * ".csv", joinpath(dir, datafile), joinpath(dir, base * ".csv")]
    i = findfirst(f -> isfile(f) && endswith(f, ".csv"), candidates)
    isnothing(i) && error("perfect_foresight_setup: can't find datafile $(base).csv (Dynare.jl reads only .csv files)")
    df = CSV.read(candidates[i], DataFrame)
    nrows = size(endo_simul, 2)
    size(df, 1) == nrows ||
        error("perfect_foresight_setup: the datafile has $(size(df, 1)) rows; $nrows are needed (initial period, simulation periods and terminal period)")
    names_df = names(df)
    for (j, v) in enumerate(get_endogenous(context.symboltable))
        k = findfirst(==(v), names_df)
        isnothing(k) || (endo_simul[j, :] .= Float64.(df[!, k]))
    end
    for (j, v) in enumerate(get_exogenous(context.symboltable))
        k = findfirst(==(v), names_df)
        isnothing(k) || (exo_simul[:, j] .= Float64.(df[!, k]))
    end
    return nothing
end

"""
    PerfectForesightSolverOptions72

Options of `perfect_foresight_solver` (Dynare 7.2 manual); see `pf_solver_options`.
"""
Base.@kwdef mutable struct PerfectForesightSolverOptions72
    display::Bool = true
    maxit::Int = 50
    tolf::Float64 = 1e-5
    tolx::Float64 = 1e-5
    stack_solve_algo::Int = 0
    solve_algo::Int = 4
    robust_lin_solve::Bool = false
    allow_nonfinite_values::Bool = false
    check_jacobian_singularity::Bool = false
    no_homotopy::Bool = false
    homotopy_initial_step_size::Float64 = 1.0
    homotopy_min_step_size::Float64 = 1e-3
    homotopy_step_size_increase_success_count::Int = 3
    homotopy_linearization_fallback::Bool = false
    homotopy_marginal_linearization_fallback::Float64 = 0.0
    homotopy_max_completion_share::Float64 = 1.0
    homotopy_exclude_varexo::Vector{String} = String[]
    lmmcp::Bool = false
    endogenous_terminal_period::Bool = false
    linear_approximation::Bool = false
    steady_solve_algo::Int = 4
    steady_tolf::Float64 = DEFAULT_SOLVE_TOLF
    steady_tolx::Float64 = DEFAULT_SOLVE_TOLX
    steady_maxit::Int = 50
    steady_markowitz::Float64 = 0.5
    markowitz::Float64 = 0.5
    minimal_solving_periods::Int = 1
end

"""
    pf_solver_options(options::Dict)

Read the options of `perfect_foresight_solver` (JSON keys of the preprocessor). Supported:
`maxit`, `tolf`, `tolx`, `noprint`/`print`, `stack_solve_algo` 0, 1, 6, 7, 8, 9, 10 (9 and 10:
direct sparse solve in place of PARDISO, the same Newton iterates as 0), `solve_algo` (with
`stack_solve_algo=7` and purely backward, forward or static models), `robust_lin_solve`,
`allow_nonfinite_values`, `check_jacobian_singularity`, every homotopy option, `lmmcp` (the same as
`stack_solve_algo=7` with `solve_algo=10`; `solve_algo=11` is PATH and needs PATHSolver), `endogenous_terminal_period`, `linear_approximation`, the `steady_*` options;
`markowitz` and `minimal_solving_periods` are accepted with no effect (MATLAB uses them only with
`bytecode`). The options of `stack_solve_algo` 2 and 3 (GMRES, BiCGStab: `preconditioner`,
`iter_tol`, `iter_maxit`, `gmres_restart`, `block_diagonal_lu_*`) raise an error, as do 2, 3, 4
and 5.
"""
function pf_solver_options(options::AbstractDict)
    o = PerfectForesightSolverOptions72()
    for (k, v) in pairs(options)
        if k == "noprint"
            o.display = !(v == true)
        elseif k == "simul.maxit" || k == "maxit"
            o.maxit = Int(v)
        elseif k == "dynatol.f" || k == "tolf"
            o.tolf = Float64(v)
        elseif k == "dynatol.x" || k == "tolx"
            o.tolx = Float64(v)
        elseif k == "stack_solve_algo"
            o.stack_solve_algo = Int(v)
        elseif k == "solve_algo"
            o.solve_algo = Int(v)
        elseif k == "simul.robust_lin_solve"
            o.robust_lin_solve = v == true
        elseif k == "simul.allow_nonfinite_values"
            o.allow_nonfinite_values = v == true
        elseif k == "simul.check_jacobian_singularity"
            o.check_jacobian_singularity = v == true
        elseif k == "no_homotopy"
            o.no_homotopy = v == true
        elseif k == "simul.homotopy_initial_step_size"
            o.homotopy_initial_step_size = Float64(v)
        elseif k == "simul.homotopy_min_step_size"
            o.homotopy_min_step_size = Float64(v)
        elseif k == "simul.homotopy_step_size_increase_success_count"
            o.homotopy_step_size_increase_success_count = Int(v)
        elseif k == "simul.homotopy_linearization_fallback"
            o.homotopy_linearization_fallback = v == true
        elseif k == "simul.homotopy_marginal_linearization_fallback"
            o.homotopy_marginal_linearization_fallback = v == true ? 0.01 : Float64(v)
        elseif k == "simul.homotopy_max_completion_share"
            o.homotopy_max_completion_share = Float64(v)
        elseif k == "simul.homotopy_exclude_varexo"
            o.homotopy_exclude_varexo = Vector{String}(v isa AbstractDict ? v["symbol_list"] : v)
        elseif k == "lmmcp.status"
            o.lmmcp = v == true
        elseif k == "endogenous_terminal_period"
            o.endogenous_terminal_period = v == true
        elseif k == "linear_approximation"
            o.linear_approximation = v == true
        elseif k == "simul.steady_solve_algo"
            o.steady_solve_algo = Int(v)
        elseif k == "simul.steady_tolf"
            o.steady_tolf = Float64(v)
        elseif k == "simul.steady_tolx"
            o.steady_tolx = Float64(v)
        elseif k == "simul.steady_maxit"
            o.steady_maxit = Int(v)
        elseif k == "simul.steady_markowitz"
            o.steady_markowitz = Float64(v)
        elseif k == "markowitz"
            o.markowitz = Float64(v)
        elseif k == "minimal_solving_periods"
            o.minimal_solving_periods = Int(v)
        elseif k in ("simul.preconditioner", "simul.iter_tol", "simul.iter_maxit", "simul.gmres_restart",
                     "simul.block_diagonal_lu_maxlu", "simul.block_diagonal_lu_nperiods",
                     "simul.block_diagonal_lu_nlu", "simul.block_diagonal_lu_relu", "preconditioner",
                     "iter_tol", "iter_maxit", "gmres_restart")
            error("perfect_foresight_solver: option $(replace(k, "simul." => "")) belongs to stack_solve_algo=2 or 3 (GMRES, BiCGStab), which are not supported by Dynare.jl")
        else
            error("perfect_foresight_solver: option $k is not supported by Dynare.jl")
        end
    end
    ssa = o.stack_solve_algo
    if ssa < 0 || ssa > 10
        error("PERFECT_FORESIGHT_SOLVER: stack_solve_algo must be between 0 and 10")
    elseif ssa in (4, 5)
        error("PERFECT_FORESIGHT_SOLVER: you must use stack_solve_algo={0,1,2,3,6,7,8,9,10} when not using block nor bytecode option")
    elseif ssa in (2, 3)
        error("perfect_foresight_solver: stack_solve_algo=$ssa (iterative linear solver) is not supported by Dynare.jl; use 0, 1, 6, 7, 8, 9 or 10")
    end
    if o.no_homotopy && (o.homotopy_initial_step_size != 1 || o.homotopy_max_completion_share != 1 ||
                         o.homotopy_linearization_fallback || o.homotopy_marginal_linearization_fallback != 0)
        error("perfect_foresight_solver: the no_homotopy option is incompatible with homotopy_initial_step_size, homotopy_max_completion_share, homotopy_linearization_fallback and homotopy_marginal_linearization_fallback options")
    end
    for (name, v) in (("homotopy_initial_step_size", o.homotopy_initial_step_size),
                      ("homotopy_min_step_size", o.homotopy_min_step_size),
                      ("homotopy_max_completion_share", o.homotopy_max_completion_share),
                      ("homotopy_marginal_linearization_fallback", o.homotopy_marginal_linearization_fallback))
        (v > 1 || v < 0) && error("perfect_foresight_solver: The value given to $name option must be in the [0,1] interval")
    end
    o.homotopy_initial_step_size < o.homotopy_min_step_size &&
        error("perfect_foresight_solver: The value given to homotopy_initial_step_size option must be greater or equal to that given to homotopy_min_step_size option")
    o.homotopy_linearization_fallback && o.homotopy_marginal_linearization_fallback > 0 &&
        error("perfect_foresight_solver: Options homotopy_linearization_fallback and homotopy_marginal_linearization_fallback cannot be used together")
    o.homotopy_max_completion_share < 1 && !o.homotopy_linearization_fallback && o.homotopy_marginal_linearization_fallback == 0 &&
        error("perfect_foresight_solver: Option homotopy_max_completion_share has a value less than 1, so you must also specify either homotopy_linearization_fallback or homotopy_marginal_linearization_fallback")
    if o.linear_approximation && !(ssa in (0, 7))
        error("perfect_foresight_solver: option linear_approximation is only available with stack_solve_algo option equal to 0 or 7")
    end
    if o.endogenous_terminal_period && ssa != 0
        error("perfect_foresight_solver: option endogenous_terminal_period is only available with stack_solve_algo option equal to 0")
    end
    return o
end

#
# The stacked perfect foresight problem
#

struct StackedModel
    n::Int
    nx::Int
    ml::Int
    mlead::Int
    colptr::Vector{Int}
    rowval::Vector{Int}
    T::Vector{Float64}
    nzval::Vector{Float64}
    y3::Vector{Float64}
    r::Vector{Float64}
    params::Vector{Float64}
end

function StackedModel(context::Context)
    m = context.models[1]
    n = m.endogenous_nbr
    StackedModel(n, m.exogenous_nbr, m.maximum_lag, m.maximum_lead,
                 m.dynamic_g1_sparse_colptr, m.dynamic_g1_sparse_rowval,
                 zeros(sum(m.dynamic_tmp_nbr[1:2])), zeros(length(m.dynamic_g1_sparse_rowval)),
                 zeros(3 * n), zeros(n), context.work.params)
end

# y3 = [y(t-1); y(t); y(t+1)] for the period in column `col` of endo (absent lags/leads: y(t))
function fill_y3!(sm::StackedModel, endo::AbstractMatrix, col::Int)
    n = sm.n
    y3 = sm.y3
    @views y3[n+1:2n] .= endo[:, col]
    @views y3[1:n] .= sm.ml > 0 ? endo[:, col-1] : endo[:, col]
    @views y3[2n+1:3n] .= sm.mlead > 0 ? endo[:, col+1] : endo[:, col]
    return y3
end

"""
    stacked_residuals!(res, sm, endo, exo, steadystate, periods)

Residuals of the stacked system for periods `1:periods` (MATLAB's `perfect_foresight_problem`).
`NaN` where the evaluation fails. Where a real evaluation raises a `DomainError` (the log or a
non-integer power of a negative number), the period is evaluated in MATLAB's complex arithmetic
and, as the MEX file `perfect_foresight_problem` does (`cmplxToReal`, DynamicModelCaller.cc), a
value with a zero imaginary part is kept and a complex value becomes `NaN` (also for the Jacobian,
`stacked_jacobian`).
"""
function stacked_residuals!(res::AbstractVector{Float64}, sm::StackedModel, endo::AbstractMatrix{Float64},
                            exo::AbstractMatrix{Float64}, steadystate::Vector{Float64}, periods::Int)
    n = sm.n
    for t in 1:periods
        col = sm.ml + t
        fill_y3!(sm, endo, col)
        try
            DFunctions.dynamic!(sm.T, sm.r, sm.y3, view(exo, col, :), sm.params, steadystate)
        catch e
            e isa InterruptException && rethrow()
            if e isa DomainError
                # MATLAB's model functions compute in complex arithmetic and the MEX file keeps
                # the real values and turns the complex ones into NaN
                DFunctions.dynamic_resid_real_or_nan!(sm.T, sm.r, sm.y3, view(exo, col, :), sm.params, steadystate)
            else
                fill!(sm.r, NaN)
            end
        end
        @views res[(t-1)*n+1:t*n] .= sm.r
    end
    return res
end

"""
    stacked_jacobian(sm, endo, exo, steadystate, periods; controlled = ControlledPeriod[])

Sparse Jacobian of the stacked system (rows: periods × equations, columns: periods × variables).
Where a path is controlled, the column of the controlled endogenous variable holds the derivatives with
respect to the exogenous variable left free, which is in the equations of that period only. Ported from
matlab/perfect-foresight-models/controlled_paths_substitute_stacked_jacobian.m (Dynare 7.2).
"""
function stacked_jacobian(sm::StackedModel, endo::AbstractMatrix{Float64}, exo::AbstractMatrix{Float64},
                          steadystate::Vector{Float64}, periods::Int; controlled::ControlledPaths = ControlledPeriod[])
    n = sm.n
    colptr = sm.colptr
    rowval = sm.rowval
    nnz1 = colptr[3n+1] - 1
    I = Vector{Int}(undef, 0)
    J = Vector{Int}(undef, 0)
    V = Vector{Float64}(undef, 0)
    sizehint!(I, nnz1 * periods)
    sizehint!(J, nnz1 * periods)
    sizehint!(V, nnz1 * periods)
    for t in 1:periods
        col = sm.ml + t
        fill_y3!(sm, endo, col)
        try
            DFunctions.dynamic_derivatives!(sm.T, sm.nzval, sm.y3, view(exo, col, :), sm.params, steadystate)
        catch e
            e isa InterruptException && rethrow()
            if e isa DomainError
                DFunctions.dynamic_derivatives_real_or_nan!(sm.T, sm.nzval, sm.y3, view(exo, col, :), sm.params,
                                                            steadystate)
            else
                fill!(sm.nzval, NaN)
            end
        end
        for c in 1:3n
            offset = (c - 1) ÷ n - 1
            v = (c - 1) % n + 1
            tt = t + offset
            (tt < 1 || tt > periods) && continue
            !isempty(controlled) && v in controlled[tt].exogenize_id && continue
            for k in colptr[c]:colptr[c+1]-1
                push!(I, (t - 1) * n + rowval[k])
                push!(J, (tt - 1) * n + v)
                push!(V, sm.nzval[k])
            end
        end
        isempty(controlled) && continue
        for (v, x) in zip(controlled[t].exogenize_id, controlled[t].endogenize_id)
            for k in colptr[3n+x]:colptr[3n+x+1]-1
                push!(I, (t - 1) * n + rowval[k])
                push!(J, (t - 1) * n + v)
                push!(V, sm.nzval[k])
            end
        end
    end
    return sparse(I, J, V, n * periods, n * periods)
end

function compute_maxerror(sm::StackedModel, endo, exo, steadystate, periods)
    res = zeros(sm.n * periods)
    stacked_residuals!(res, sm, endo, exo, steadystate, periods)
    return any(isnan, res) ? NaN : maximum(abs, res; init = 0.0)
end

"""
    linear_step(A, res, o)

The Newton step `A \\ res` of `sim1.m`, as `lin_solve.m` and `lin_solve_robust` (in `sim1.m`)
compute it (Dynare 7.2): a zero step when `norm(res) < sqrt(eps)` (`x = 0` is then taken as a
solution, so Newton's method can't get below that residual and fails at `maxit` when `tolf` is
smaller), and non-finite entries of the step set to 0 unless `allow_nonfinite_values`.
`lin_solve = false` (`stack_solve_algo` 1 and 6: `sim1_lbj.m` doesn't call `lin_solve.m`) keeps the
plain sparse LU step. Ported from matlab/perfect-foresight-models/lin_solve.m and sim1.m (Dynare 7.2).
"""
function linear_step(A, res, o::PerfectForesightSolverOptions72; lin_solve::Bool = true)
    lin_solve && norm(res) < sqrt(eps()) && return zeros(length(res))
    F = lu(A; check = false)
    dy = issuccess(F) ? F \ res : fill(NaN, length(res))
    if o.robust_lin_solve && !all(isfinite, dy)
        # lin_solve_robust of sim1.m: fall back on a least-squares solution
        dy = qr(Matrix(A), ColumnNorm()) \ res
    end
    lin_solve && !o.allow_nonfinite_values && (dy[.!isfinite.(dy)] .= 0.0)
    return dy
end

"""
    sim1!(sm, endo, exo, steadystate, periods, o; controlled = ControlledPeriod[]) -> (success, err, iter)

Newton's method on the stacked system, as `sim1.m` (stack_solve_algo 0, 8, 9, 10): stops when
the largest absolute residual is below `tolf`, after at most `maxit` iterations. With
`stack_solve_algo` 1 or 6 (`sim1_lbj.m`) it stops when the largest Newton step is below `tolx`.
With controlled paths the unknowns are the exogenous variables left free (updated in `exo`) in place of
the controlled endogenous variables.
"""
function sim1!(sm::StackedModel, endo::Matrix{Float64}, exo::Matrix{Float64},
               steadystate::Vector{Float64}, periods::Int, o::PerfectForesightSolverOptions72;
               controlled::ControlledPaths = ControlledPeriod[])
    n = sm.n
    ml = sm.ml
    impose_controlled_values!(endo, controlled, ml)
    lbj = o.stack_solve_algo in (1, 6)
    res = zeros(n * periods)
    iter = 1
    converged = false
    err = NaN
    P = periods
    while !(converged || iter > o.maxit)
        stacked_residuals!(res, sm, endo, exo, steadystate, P)
        A = stacked_jacobian(sm, endo, exo, steadystate, P; controlled)
        if iter == 1 && o.check_jacobian_singularity
            issuccess(lu(A; check = false)) || println("perfect_foresight_solver: the stacked Jacobian is singular")
        end
        if o.endogenous_terminal_period && iter > 1
            for it in 1:P
                if maximum(abs, view(res, (it-1)*n+1:it*n)) < o.tolf / 1e7
                    if it < P
                        # the remaining periods are frozen at their current values
                        P = it
                        res = res[1:it*n]
                        A = A[1:it*n, 1:it*n]
                    end
                    break
                end
            end
        end
        err = any(isnan, res) ? NaN : maximum(abs, res; init = 0.0)
        if !lbj && err < o.tolf
            converged = true
        else
            dy = linear_step(A, res, o; lin_solve = !lbj)
            y = view(endo, :, ml .+ (1:P))
            y .-= reshape(dy, n, P)
            isempty(controlled) || update_controlled_paths!(endo, exo, reshape(-dy, n, P), controlled, ml)
            if lbj
                err_x = any(isnan, dy) ? NaN : maximum(abs, dy; init = 0.0)
                converged = err_x < o.tolx
            end
        end
        iter += 1
    end
    if lbj || o.endogenous_terminal_period
        err = compute_maxerror(sm, endo, exo, steadystate, periods)
    end
    # sim1_lbj.m reports the number of Newton steps (its loop breaks on convergence)
    lbj && converged && (iter -= 1)
    success = converged && all(isfinite, view(endo, :, ml .+ (1:periods)))
    return success, err, iter
end

"""
    sim1_linear!(sm, endo, exo, steadystate, exo_steadystate, periods, o)

`linear_approximation` (`sim1_linear.m`): the model linearised at the terminal steady state,
solved in one linear step.
"""
function sim1_linear!(sm::StackedModel, endo::Matrix{Float64}, exo::Matrix{Float64},
                      steadystate::Vector{Float64}, exo_steadystate::Vector{Float64},
                      periods::Int, o::PerfectForesightSolverOptions72, context::Context;
                      controlled::ControlledPaths = ControlledPeriod[])
    n = sm.n
    ml = sm.ml
    impose_controlled_values!(endo, controlled, ml)
    ncol = size(endo, 2)
    ybar = repeat(steadystate, 1, ncol)
    xbar = repeat(transpose(exo_steadystate), size(exo, 1), 1)
    # residual at the steady state (sim1_linear.m checks it against solve_tolf)
    d1 = zeros(n * periods)
    stacked_residuals!(d1, sm, ybar, xbar, steadystate, periods)
    if maximum(abs, view(d1, 1:n); init = 0.0) > current_solve_tolf(context)
        error("Jacobian is not evaluated at the steady state!")
    end
    A = stacked_jacobian(sm, ybar, xbar, steadystate, periods; controlled)
    # Jacobian with respect to the exogenous variables and the initial/terminal conditions
    g1 = zeros(n, 3n + sm.nx)
    fill_y3!(sm, ybar, ml + 1)
    DFunctions.dynamic_derivatives!(sm.T, sm.nzval, sm.y3, view(xbar, ml + 1, :), sm.params, steadystate)
    for c in 1:3n+sm.nx, k in sm.colptr[c]:sm.colptr[c+1]-1
        g1[sm.rowval[k], c] = sm.nzval[k]
    end
    # linear_perfect_foresight_problem.m leaves out d1, which is zero to the tolerance of the steady state only
    res = zeros(n * periods)
    Y = endo .- ybar
    X = exo .- xbar
    for t in 1:periods
        col = ml + t
        r = view(res, (t-1)*n+1:t*n)
        r .+= view(g1, :, 3n+1:3n+sm.nx) * view(X, col, :)
        for (j, c) in enumerate((col - 1, col, col + 1))
            tt = t + j - 2
            if tt < 1 || tt > periods
                (c < 1 || c > ncol) && continue
                r .+= view(g1, :, (j-1)*n+1:j*n) * view(Y, :, c)
            else
                r .+= view(g1, :, (j-1)*n+1:j*n) * view(Y, :, c)
            end
        end
    end
    # lin_solve.m: no step when norm(res) < sqrt(eps), non-finite entries set to 0
    if norm(res) < sqrt(eps())
        dY = zeros(length(res))
    else
        F = lu(A; check = false)
        if !issuccess(F)
            # what sim1_linear.m means to do: MATLAB's A\b only warns, and the simulation is reported as a success
            println("Singularity problem! The jacobian matrix of the stacked model cannot be inverted.")
            return false, NaN
        end
        dY = -(F \ res)
    end
    o.allow_nonfinite_values || (dY[.!isfinite.(dY)] .= 0.0)
    view(Y, :, ml .+ (1:periods)) .+= reshape(dY, n, periods)
    endo .= Y .+ ybar
    isempty(controlled) || update_controlled_paths!(endo, exo, reshape(dY, n, periods), controlled, ml)
    err = maximum(abs, A * dY .+ res; init = 0.0)
    return all(isfinite, endo), err
end

"""
    sim1_period_by_period!(sm, endo, exo, steadystate, periods, o, direction)

Purely backward (`sim1_purely_backward.m`), purely forward (`sim1_purely_forward.m`) and purely
static (`sim1_purely_static.m`) models: one nonlinear solve per period with `dynare_solve`
(`solve_algo`, `maxit`, `tolf`, `tolx` of the solver), from the values of the period solved before (the first period
of a static model: from its own start values). A failure stops the simulation, except for a static model, whose
other periods are solved all the same.
"""
function sim1_period_by_period!(sm::StackedModel, endo::Matrix{Float64}, exo::Matrix{Float64},
                                steadystate::Vector{Float64}, periods::Int,
                                o::PerfectForesightSolverOptions72, direction::Symbol)
    n = sm.n
    ml = sm.ml
    order = direction == :forward ? (periods:-1:1) : (1:periods)
    success = true
    for t in order
        col = ml + t
        guess = direction == :forward ? endo[:, col+1] : endo[:, direction == :backward ? col-1 : max(col-1, 1)]
        function f!(r, y)
            endo[:, col] .= y
            fill_y3!(sm, endo, col)
            DFunctions.dynamic!(sm.T, r, sm.y3, view(exo, col, :), sm.params, steadystate)
            return r
        end
        function j!(Jm, y)
            endo[:, col] .= y
            fill_y3!(sm, endo, col)
            DFunctions.dynamic_derivatives!(sm.T, sm.nzval, sm.y3, view(exo, col, :), sm.params, steadystate)
            fill!(Jm, 0.0)
            for c in n+1:2n, k in sm.colptr[c]:sm.colptr[c+1]-1
                Jm[sm.rowval[k], c-n] = sm.nzval[k]
            end
            return Jm
        end
        y, errorflag = dynare_solve!(f!, j!, Vector{Float64}(guess), solve_algo = o.solve_algo,
                                     maxit = o.maxit, tolf = o.tolf, tolx = o.tolx)
        endo[:, col] .= y
        if errorflag
            success = false
            println("sim1_purely_$(direction): Nonlinear solver routine failed in period $t")
            direction == :static || break
        end
    end
    return success
end

"""
    solve_stacked_problem!(sm, endo, exo, steadystate, periods, o)

`stack_solve_algo=7` (`solve_stacked_problem.m`): the stacked system solved with
`dynare_solve` and the `solve_algo` option (dense Jacobian).
"""
function solve_stacked_problem!(sm::StackedModel, endo::Matrix{Float64}, exo::Matrix{Float64},
                                steadystate::Vector{Float64}, periods::Int,
                                o::PerfectForesightSolverOptions72; controlled::ControlledPaths = ControlledPeriod[])
    n = sm.n
    ml = sm.ml
    cols = ml .+ (1:periods)
    # the unknowns: the exogenous variables left free take the place of the controlled variables
    function set_paths!(y)
        endo[:, cols] .= reshape(y, n, periods)
        for (p, cp) in enumerate(controlled), (i, j) in zip(cp.exogenize_id, cp.endogenize_id)
            exo[ml+p, j] = endo[i, ml+p]
        end
        impose_controlled_values!(endo, controlled, ml)
        return nothing
    end
    f!(r, y) = (set_paths!(y); stacked_residuals!(r, sm, endo, exo, steadystate, periods))
    j!(Jm, y) = (set_paths!(y); Jm .= stacked_jacobian(sm, endo, exo, steadystate, periods; controlled))
    start = endo[:, cols]
    for (p, cp) in enumerate(controlled), (i, j) in zip(cp.exogenize_id, cp.endogenize_id)
        start[i, p] = exo[ml+p, j]
    end
    y0 = vec(start)
    y, errorflag = dynare_solve!(f!, j!, y0, solve_algo = o.solve_algo, maxit = o.maxit,
                                 tolf = o.tolf, tolx = o.tolx)
    set_paths!(y)
    err = compute_maxerror(sm, endo, exo, steadystate, periods)
    return !errorflag && all(isfinite, y), err
end

"""
    pf_solver_core!(context, endo, exo, steadystate, exo_steadystate, periods, o; controlled = ControlledPeriod[])
        -> (success, maxerror, iterations)

`perfect_foresight_solver_core.m`: chooses the algorithm from the model (purely backward,
forward, static) and `stack_solve_algo`; `lmmcp` uses the LMMCP solver (`pf_lmmcp!`). With
`controlled` paths `exo` is changed too (the exogenous variables left free).
"""
function pf_solver_core!(context::Context, endo::Matrix{Float64}, exo::Matrix{Float64},
                         steadystate::Vector{Float64}, exo_steadystate::Vector{Float64},
                         periods::Int, o::PerfectForesightSolverOptions72; controlled::ControlledPaths = ControlledPeriod[])
    check_controlled_paths(context, controlled, o)
    ensure_model_functions!(context)
    sm = StackedModel(context)
    m = context.models[1]
    # MATLAB: the option lmmcp is stack_solve_algo = 7 with solve_algo = 10
    mcp_algo = o.lmmcp ? 10 : o.stack_solve_algo == 7 ? o.solve_algo : 0
    if o.lmmcp && o.endogenous_terminal_period
        error("perfect_foresight_solver: option endogenous_terminal_period is only available with stack_solve_algo option equal to 0")
    end
    if mcp_algo == 10 || mcp_algo == 11
        if o.linear_approximation
            error("perfect_foresight_solver: since you are requesting an MCP solver, you should not use the linear_approximation option")
        end
        mcp_algo == 10 && return pf_lmmcp!(context, sm, endo, exo, steadystate, periods)
        return pf_path!(context, sm, endo, exo, steadystate, periods, o)
    end
    if o.linear_approximation && (m.maximum_endo_lead == 0 || m.maximum_endo_lag == 0)
        error("perfect_foresight_solver: option linear_approximation is not available with purely backward, purely forward or static models")
    end
    if o.endogenous_terminal_period && (m.maximum_endo_lead == 0 || m.maximum_endo_lag == 0)
        error("perfect_foresight_solver: option endogenous_terminal_period is not available with purely backward, purely forward or static models")
    end
    if m.maximum_endo_lead == 0 && m.maximum_endo_lag > 0
        success = sim1_period_by_period!(sm, endo, exo, steadystate, periods, o, :backward)
        return success, compute_maxerror(sm, endo, exo, steadystate, periods), missing
    elseif m.maximum_endo_lag == 0 && m.maximum_endo_lead > 0
        success = sim1_period_by_period!(sm, endo, exo, steadystate, periods, o, :forward)
        return success, compute_maxerror(sm, endo, exo, steadystate, periods), missing
    elseif m.maximum_endo_lag == 0 && m.maximum_endo_lead == 0
        success = sim1_period_by_period!(sm, endo, exo, steadystate, periods, o, :static)
        return success, compute_maxerror(sm, endo, exo, steadystate, periods), missing
    end
    if o.stack_solve_algo == 7
        if o.linear_approximation
            success, err = sim1_linear!(sm, endo, exo, steadystate, exo_steadystate, periods, o, context; controlled)
        else
            success, err = solve_stacked_problem!(sm, endo, exo, steadystate, periods, o; controlled)
        end
        return success, err, missing
    elseif o.linear_approximation
        success, err = sim1_linear!(sm, endo, exo, steadystate, exo_steadystate, periods, o, context; controlled)
        return success, err, missing
    end
    success, err, iter = sim1!(sm, endo, exo, steadystate, periods, o; controlled)
    return success, err, iter
end

#
# perfect_foresight_solver.m
#

mutable struct HomotopyState
    endo_simul::Matrix{Float64}
    exo_simul::Matrix{Float64}
    steady_state::Vector{Float64}
    exo_steady_state::Vector{Float64}
    controlled::ControlledPaths    # with the values of the scenario (its share of the shocks)
end
HomotopyState(endo_simul, exo_simul, steady_state, exo_steady_state) =
    HomotopyState(endo_simul, exo_simul, steady_state, exo_steady_state, ControlledPeriod[])

PartialSimulation72(st::HomotopyState, share) =
    PartialSimulation72(copy(st.endo_simul), copy(st.exo_simul), copy(st.steady_state), copy(st.exo_steady_state), share)

function create_scenario!(context, o, setup, share, shareorig, endoorig, exoorig, endobase, exobase,
                          initperiods, lastperiods, recompute, st::HomotopyState)
    exo = exoorig .* (share / shareorig) .+ exobase .* (1 - share / shareorig)
    if !isempty(o.homotopy_exclude_varexo)
        names = get_exogenous(context.symboltable)
        for v in o.homotopy_exclude_varexo
            j = findfirst(==(v), names)
            isnothing(j) && error("perfect_foresight_solver: the variable list homotopy_exclude_varexo must only contain exogenous variable names.")
            exo[:, j] .= exoorig[:, j]
        end
    end
    saved_exo = st.exo_simul    # guess values of the exogenous variables left free by controlled paths
    st.exo_simul = exo
    endo = st.endo_simul
    endo[:, initperiods] .= (share / shareorig) .* endoorig[:, initperiods] .+ (1 - share / shareorig) .* endobase[:, initperiods]
    steady_success = true
    if recompute
        saved = endo[:, lastperiods]
        for j in lastperiods
            ok = true
            try
                endo[:, j] .= evaluate_steady_state!(context, endo[:, j], exo[j, :], context.work.params,
                                                     check_flag = !setup.endval_steady_nocheck,
                                                     tolf = o.steady_tolf, tolx = o.steady_tolx,
                                                     maxit = o.steady_maxit, solve_algo = o.steady_solve_algo)
            catch e
                e isa DynareSteadyStateError || rethrow()
                ok = false
            end
            if !ok
                guess = isempty(setup.initial_steady_state) ? setup.steady_state : setup.initial_steady_state
                try
                    endo[:, j] .= evaluate_steady_state!(context, guess, exo[j, :], context.work.params,
                                                         check_flag = !setup.endval_steady_nocheck,
                                                         tolf = o.steady_tolf, tolx = o.steady_tolx,
                                                         maxit = o.steady_maxit, solve_algo = o.steady_solve_algo)
                catch e
                    e isa DynareSteadyStateError || rethrow()
                    endo[:, lastperiods] .= saved
                    steady_success = false
                    break
                end
            end
        end
        st.steady_state = endo[:, end]
        st.exo_steady_state = exo[end, :]
    else
        endo[:, lastperiods] .= (share / shareorig) .* endoorig[:, lastperiods] .+ (1 - share / shareorig) .* endobase[:, lastperiods]
    end
    ml = length(initperiods)
    st.controlled = [ControlledPeriod(cp.exogenize_id, cp.endogenize_id,
                                      cp.values .* share .+ endobase[cp.exogenize_id, p] .* (1 - share), cp.learnt_in)
                     for (p, cp) in enumerate(setup.controlled_paths)]
    for (p, cp) in enumerate(setup.controlled_paths), j in cp.endogenize_id
        exo[ml+p, j] = saved_exo[ml+p, j]
    end
    return steady_success
end

function homotopy_loop!(context, o, setup, max_share, shareorig, endoorig, exoorig, endobase, exobase,
                        initperiods, simperiods, lastperiods, recompute, st::HomotopyState)
    m = context.models[1]
    ml = m.maximum_lag
    periods = setup.periods
    completed_share = 0.0
    step = min(o.homotopy_initial_step_size, max_share)
    success_counter = 0
    iteration = 0
    maxerror = NaN
    solver_iter = missing
    st.endo_simul = copy(endoorig)
    st.exo_simul = copy(exoorig)
    table = String[]
    while step > o.homotopy_min_step_size
        iteration += 1
        saved_endo = copy(st.endo_simul)
        saved_exo = copy(st.exo_simul)
        new_share = completed_share + step
        if new_share > max_share
            new_share = max_share
            step = new_share - completed_share
        end
        steady_success = create_scenario!(context, o, setup, new_share, shareorig, endoorig, exoorig,
                                          endobase, exobase, initperiods, lastperiods, recompute, st)
        success = false
        shocks_left_out = false
        if steady_success
            if completed_share == 0 && !(iteration == 1 && new_share == shareorig)
                if m.maximum_lead > 0
                    st.endo_simul[:, simperiods] .= st.endo_simul[:, lastperiods[1]]
                else
                    st.endo_simul[:, simperiods] .= endobase[:, simperiods]
                end
                if !isempty(setup.controlled_paths)
                    # MATLAB: the guess of the exogenous variables left free is the base scenario, but the line replaces
                    # every exogenous variable, so that this simulation is without the other shocks (Dynare 7.2,
                    # perfect_foresight_solver.m, homotopy_loop). Reproduced; the steps that follow have the shocks
                    shocks_left_out = any(st.exo_simul[ml+p, j] != exobase[ml+p, j] && !(j in cp.endogenize_id)
                                          for (p, cp) in enumerate(setup.controlled_paths), j in axes(exobase, 2))
                    st.exo_simul[simperiods, :] .= exobase[simperiods, :]
                end
            end
            success, maxerror, solver_iter = pf_solver_core!(context, st.endo_simul, st.exo_simul,
                                                             st.steady_state, st.exo_steady_state,
                                                             periods, o; controlled = st.controlled)
        else
            maxerror = NaN
            solver_iter = missing
        end
        if shocks_left_out && success && new_share >= max_share
            @warn "perfect_foresight_solver: with perfect_foresight_controlled_paths, a homotopy that reaches its largest share in its first successful step leaves out the shocks on the exogenous variables that are not endogenized (a fault of Dynare 7.2, reproduced): the simulation holds the controlled paths and the terminal condition only. A smaller homotopy_initial_step_size avoids it."
        end
        if o.no_homotopy || (iteration == 1 && success && new_share == 1)
            success && (completed_share = new_share)
            break
        end
        if success
            push!(table, @sprintf("%i \t | %1.5f \t | %s \t | %e", iteration, new_share, "succeeded", maxerror))
            completed_share = new_share
            completed_share >= max_share && break
            success_counter += 1
            if o.homotopy_step_size_increase_success_count > 0 &&
                success_counter >= o.homotopy_step_size_increase_success_count
                success_counter = 0
                step *= 2
            end
        else
            st.endo_simul = saved_endo
            st.exo_simul = saved_exo
            success_counter = 0
            step /= 2
            push!(table, @sprintf("%i \t | %1.5f \t | %s \t | %e", iteration, new_share,
                                  steady_success ? "failed" : "failed (in endval steady)", maxerror))
        end
    end
    if o.display && !isempty(table)
        println("\nEntering the homotopy method iterations...")
        println("\nIter. \t | Share \t | Status \t | Max. residual")
        println("+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++")
        foreach(println, table)
    end
    return completed_share, iteration, maxerror, solver_iter
end

"""
    perfect_foresight_solver!(context, field)

`perfect_foresight_solver` command (`perfect_foresight_solver.m`, Dynare 7.2): Newton's method
on the stacked system with MATLAB's homotopy on the share of the shocks when the direct solve
fails. The results are in `deterministic_simulation(context)` and, as before, in
`context.results.model_results[1].simulations`. A failed simulation prints "Failed to solve
perfect foresight model" and records `status = false`, as MATLAB. A second `perfect_foresight_solver` without a new
`perfect_foresight_setup` starts from the paths that the first one left (in MATLAB, `oo_.endo_simul` and `oo_.exo_simul`).
"""
function perfect_foresight_solver!(context::Context, field::Dict{String,Any})
    field = merge(field, Dict{String,Any}("options" => persistent_noprint!(context, get(field, "options", Dict{String,Any}()))))
    if !isempty(context.work.scenario)
        # conditional scenarios of the scenario! interface: former Dynare.jl code
        isempty(controlled_path_list(context)) && isempty(shock_path_blocks(context)) ||
            error("perfect_foresight_solver: a perfect_foresight_controlled_paths or shock_paths block and scenario! can't be used together")
        options = PerfectForesightOptions(context, field)
        return _perfect_foresight!(context, options)
    end
    o = pf_solver_options(persistent_solver_options!(context, get(field, "options", Dict{String,Any}())))
    haskey(context.workspaces, :perfect_foresight_setup) ||
        error("PERFECT_FORESIGHT_SOLVER: 'oo_.endo_simul' has wrong size. Did you run 'perfect_foresight_setup' ?")
    # after an earlier perfect_foresight_solver on the same setup, the state it left
    setup = get(context.workspaces, :perfect_foresight_state,
                context.workspaces[:perfect_foresight_setup])::PerfectForesightSetup72
    return perfect_foresight_solver_72!(context, setup, o)
end

function perfect_foresight_solver_72!(context::Context, setup::PerfectForesightSetup72,
                                      o::PerfectForesightSolverOptions72;
                                      store::Bool = true, previous = nothing)
    controlled = !isempty(setup.controlled_paths)
    check_homotopy_exclude_varexo(context, setup.controlled_paths, o.homotopy_exclude_varexo)
    ensure_model_functions!(context)
    m = context.models[1]
    ml = m.maximum_lag
    mlead = m.maximum_lead
    periods = setup.periods
    initperiods = 1:ml
    simperiods = ml .+ (1:periods)
    lastperiods = ml + periods .+ (1:mlead)
    ncol = ml + periods + mlead
    if isempty(setup.initial_steady_state)
        endobase = repeat(setup.steady_state, 1, ncol)
        exobase = repeat(transpose(setup.exo_steady_state), ncol, 1)
    else
        endobase = repeat(setup.initial_steady_state, 1, ncol)
        exobase = repeat(transpose(setup.initial_exo_steady_state), ncol, 1)
    end
    if setup.endval_steady || !isempty(shock_path_blocks(context))
        recompute = true
    elseif !isempty(setup.initial_steady_state)
        recompute = true
        for j in lastperiods
            r = static_residuals(context, setup.endo_simul[:, j], setup.exo_simul[j, :], context.work.params)
            if !(maximum(abs, r; init = 0.0) <= o.steady_tolf)
                recompute = false
                break
            end
        end
    else
        recompute = false
    end
    # the share that endoorig and exoorig correspond to: all of the shocks, or, in the expectation-errors solver after a
    # marginal linearization, that of the partial simulation `partial` of the informational period before
    function original_paths(partial)
        isnothing(partial) && return 1.0, copy(setup.endo_simul), copy(setup.exo_simul)
        share = partial.homotopy_completion_share
        exo = share .* setup.exo_simul .+ (1 - share) .* exobase
        for (p, cp) in enumerate(setup.controlled_paths), j in cp.endogenize_id
            exo[ml+p, j] = partial.exo_simul[ml+p, j]
        end
        return share, copy(partial.endo_simul), exo
    end
    shareorig, endoorig, exoorig = original_paths(isnothing(previous) ? nothing : previous.sim1)
    st = HomotopyState(copy(endoorig), copy(exoorig), copy(setup.steady_state), copy(setup.exo_steady_state))
    completed_share, iteration, maxerror, solver_iter =
        homotopy_loop!(context, o, setup, o.homotopy_max_completion_share, shareorig, endoorig, exoorig,
                       endobase, exobase, initperiods, simperiods, lastperiods, recompute, st)
    linearization = false
    marginal = false
    sim1 = nothing
    sim2 = nothing
    if completed_share == 1
        endo_simul = st.endo_simul
        exo_simul = controlled ? st.exo_simul : copy(setup.exo_simul)
        steady_state = recompute ? st.steady_state : setup.steady_state
        o.display && println("Perfect foresight solution found.\n")
        status = true
    elseif o.homotopy_linearization_fallback && completed_share > 0
        sim1 = PartialSimulation72(st, completed_share)
        endo_simul = endobase .+ (st.endo_simul .- endobase) ./ completed_share
        exo_simul = controlled ? exobase .+ (st.exo_simul .- exobase) ./ completed_share : copy(setup.exo_simul)
        steady_state = recompute ? endo_simul[:, end] : setup.steady_state
        maxerror = compute_maxerror(StackedModel(context), endo_simul, exo_simul, steady_state, periods)
        o.display && @printf("Perfect foresight solution found for %.1f%% of the shock, then extrapolation was performed using linearization\n\n", completed_share * 100)
        status = true
        linearization = true
    elseif o.homotopy_marginal_linearization_fallback > 0 && completed_share > o.homotopy_marginal_linearization_fallback
        sim1 = PartialSimulation72(st, completed_share)
        extra_share = completed_share - o.homotopy_marginal_linearization_fallback
        o.display && @printf("Only %.1f%% of the shock could be simulated. Since marginal linearization was requested as a fallback,\nnow running an extra simulation for %.1f%% of the shock.\n\n", completed_share * 100, extra_share * 100)
        shareorig, endoorig, exoorig = original_paths(isnothing(previous) ? nothing : previous.sim2)
        st2 = HomotopyState(copy(st.endo_simul), copy(st.exo_simul), copy(st.steady_state), copy(st.exo_steady_state))
        extra_success = create_scenario!(context, o, setup, extra_share, shareorig, endoorig, exoorig, endobase,
                                         exobase, initperiods, lastperiods, recompute, st2)
        if extra_success
            extra_success, _, _ = pf_solver_core!(context, st2.endo_simul, st2.exo_simul, st2.steady_state,
                                                  st2.exo_steady_state, periods, o; controlled = st2.controlled)
        end
        if !extra_success
            st2 = HomotopyState(copy(endoorig), copy(exoorig), copy(setup.steady_state), copy(setup.exo_steady_state))
            extra_completed, _, _, _ = homotopy_loop!(context, o, setup, extra_share, shareorig, endoorig, exoorig,
                                                      endobase, exobase, initperiods, simperiods, lastperiods,
                                                      recompute, st2)
            extra_success = (extra_completed == extra_share)
        end
        if extra_success
            sim2 = PartialSimulation72(st2, extra_share)
            extrapolate(x1, x2) = x1 .+ (x1 .- x2) .* (1 - completed_share) ./ o.homotopy_marginal_linearization_fallback
            endo_simul = extrapolate(st.endo_simul, st2.endo_simul)
            exo_simul = controlled ? extrapolate(st.exo_simul, st2.exo_simul) : copy(setup.exo_simul)
            steady_state = recompute ? endo_simul[:, end] : setup.steady_state
            maxerror = compute_maxerror(StackedModel(context), endo_simul, exo_simul, steady_state, periods)
            o.display && @printf("Perfect foresight solution found for %.1f%% of the shock, then extrapolation\nwas performed using marginal linearization.\n\n", completed_share * 100)
            marginal = true
        else
            endo_simul = st.endo_simul
            exo_simul = st.exo_simul
            steady_state = st.steady_state
            @printf("perfect_foresight_solver: marginal linearization failed, unable to\nfind solution for %.1f%% of the shock.\nTry to modify the value of homotopy_marginal_linearization_fallback option.\n\n", extra_share * 100)
        end
        status = extra_success
    else
        endo_simul = st.endo_simul
        exo_simul = st.exo_simul
        steady_state = st.steady_state
        println("Failed to solve perfect foresight model\n")
        status = false
    end
    results = DeterministicSimulationResults(status, maxerror, solver_iter, iteration, completed_share,
                                             linearization, marginal, endo_simul, exo_simul,
                                             steady_state, setup.controlled_paths, sim1, sim2)
    if store
        context.workspaces[:deterministic_simulation] = results
        # MATLAB's oo_.endo_simul, exo_simul, steady_state and exo_steady_state, from which another
        # perfect_foresight_solver starts (the last solution is its guess; after a failure, the partial simulation)
        context.workspaces[:perfect_foresight_state] =
            PerfectForesightSetup72(periods, setup.first_simulation_period, copy(endo_simul), copy(exo_simul), copy(steady_state),
                                    copy(status ? setup.exo_steady_state : st.exo_steady_state), setup.initial_steady_state,
                                    setup.initial_exo_steady_state, setup.endval_steady, setup.endval_steady_nocheck,
                                    setup.controlled_paths)
        if status && recompute
            trends = context.results.model_results[1].trends
            if context.modfileinfo.has_endval
                trends.endogenous_terminal_steady_state = copy(steady_state)
            else
                trends.endogenous_steady_state = copy(steady_state)
            end
        end
        store_simulation!(context, endo_simul, exo_simul, periods, ml)
    end
    return results
end

# the simulation in context.results.model_results[1].simulations (rows: periods 1-ml to periods+mlead)
function store_simulation!(context::Context, endo_simul, exo_simul, periods, ml; name = "Sim1")
    endogenous_names = get_endogenous(context.symboltable)
    exogenous_names = get_exogenous(context.symboltable)
    m = context.models[1]
    data = hcat(transpose(endo_simul), exo_simul)
    nrows = size(data, 1)
    push!(context.results.model_results[1].simulations,
          Simulation(Undated(1), Undated(periods), name, "",
                     AxisArrayTable(data, Undated(1 - ml):Undated(nrows - ml),
                                    vcat([Symbol(s) for s in endogenous_names],
                                         [Symbol("AUX_ENDO_$i") for i in 1:(m.endogenous_nbr - length(endogenous_names))],
                                         [Symbol(s) for s in exogenous_names]))))
end

"""
    simul!(context, field)

The deprecated `simul` command: `perfect_foresight_setup` followed by
`perfect_foresight_solver` with the same options (MATLAB 7.2 prints a deprecation warning).
"""
function simul!(context::Context, field::Dict{String,Any})
    @warn "The 'simul' command is deprecated and may be removed in a future version of Dynare. Use 'perfect_foresight_setup' and 'perfect_foresight_solver' instead."
    options = get(field, "options", Dict{String,Any}())
    setup_options = Dict{String,Any}(k => v for (k, v) in options if k in PF_SETUP_OPTIONS)
    solver_options = Dict{String,Any}(k => v for (k, v) in options if !(k in PF_SETUP_OPTIONS))
    perfect_foresight_setup!(context, Dict{String,Any}("options" => setup_options))
    perfect_foresight_solver!(context, Dict{String,Any}("options" => solver_options))
end

#
# Perfect foresight with expectation errors. Ported from
# matlab/perfect-foresight-models/perfect_foresight_with_expectation_errors_setup.m and
# perfect_foresight_with_expectation_errors_solver.m (Dynare 7.2).
#

"""
    PfweeSetup

State left by `perfect_foresight_with_expectation_errors_setup` (MATLAB's `oo_.pfwee`):
`shocks_info[exo, real period, informational period]` and `terminal_info[exo, informational
period]`, the expected paths of the exogenous variables as known in each informational period,
with the initial guess (`setup.endo_simul`, `setup.exo_simul`), and `controlled_paths[informational
period][real period]`, the controlled paths as known in each informational period
(`oo_.pfwee.controlled_paths_by_period`).
"""
struct PfweeSetup
    setup::PerfectForesightSetup72
    shocks_info::Array{Float64,3}
    terminal_info::Matrix{Float64}
    last_simulation_period::Any
    controlled_paths::Vector{ControlledPaths}
end

const PFWEE_SETUP_OPTIONS = ("periods", "datafile", "simul.first_simulation_period",
                             "simul.last_simulation_period", "simul.endval_steady_nocheck")

"""
    pf_simulation_periods(options) -> (periods, first_simulation_period, last_simulation_period)

`get_simulation_periods.m` (Dynare 7.2): the number of periods from `periods` or from the dates
`first_simulation_period` and `last_simulation_period` (JSON keys `simul.*`); a date not given is
`nothing`.
"""
function pf_simulation_periods(options::AbstractDict)
    periods = Int(get(options, "periods", 0))
    first_period = haskey(options, "simul.first_simulation_period") ?
        simulation_date(options["simul.first_simulation_period"]) : nothing
    last_period = haskey(options, "simul.last_simulation_period") ?
        simulation_date(options["simul.last_simulation_period"]) : nothing
    if periods > 0
        if !isnothing(first_period) && !isnothing(last_period)
            periods == date_difference(last_period, first_period) + 1 ||
                error("Options first_simulation_period, last_simulation_period and periods are inconsistent")
        elseif !isnothing(first_period)
            last_period = shift_date(first_period, periods - 1)
        elseif !isnothing(last_period)
            first_period = shift_date(last_period, -(periods - 1))
        end
    else
        (isnothing(first_period) || isnothing(last_period)) &&
            error("Options first_simulation_period and last_simulation_period must be set when periods is not provided")
        periods = date_difference(last_period, first_period) + 1
    end
    return periods, first_period, last_period
end

"""
    learnt_in_value(v)

The `learnt_in` option of a `shocks`, `mshocks` or `endval` block in the preprocessor's JSON: an
integer, or a date (`"dates('2020Q3')"`) returned as an ExtendedDates period.
"""
learnt_in_value(v::Integer) = Int(v)
learnt_in_value(v) = simulation_date(v)

# a period (integer, or date with first_simulation_period) as an index of the simulation periods
pfwee_index(p::Integer, first_period) = Int(p)
pfwee_index(p, first_period) = date_difference(p, first_period) + 1

"""
    read_pfwee_datafile(file, exo_names, periods) -> (shocks_info, terminal_info)

The `datafile` of `perfect_foresight_with_expectation_errors_setup`, as MATLAB reads it
(`csvread(file, 1, 1)`): the first line names the exogenous variable of every column, the
second line gives the informational period of the column, then one line per period and a last
line with the terminal condition; the first column is ignored (labels). Column `i` of
informational period `p` fills `shocks_info[exo, p:end, p]` and `terminal_info[exo, p]`; the rest
stays NaN, as in MATLAB. Empty cells are 0 (`csvread`).
"""
function read_pfwee_datafile(file::AbstractString, exo_names::Vector{String}, periods::Int)
    lines = filter(!isempty, strip.(readlines(file)))
    header = strip.(split(lines[1], ','))[2:end]
    raw = [begin
               cells = strip.(split(l, ','))[2:end]
               [isempty(c) ? 0.0 : parse(Float64, c) for c in cells]
           end for l in lines[2:end]]
    size(raw, 1) - 2 == periods ||
        error("perfect_foresight_with_expectation_errors_setup: the number of rows in $file does not match the periods setting")
    nx = length(exo_names)
    shocks_info = fill(NaN, nx, periods, periods)
    terminal_info = fill(NaN, nx, periods)
    for i in eachindex(header)
        length(raw[1]) == length(header) ||
            error("perfect_foresight_with_expectation_errors_setup: first line malformed in $file")
        exo_id = findfirst(==(header[i]), exo_names)
        exo_id === nothing && error("perfect_foresight_with_expectation_errors_setup: unknown exogenous variable $(header[i]) in $file")
        period_id = Int(raw[1][i])
        for t in period_id:periods
            shocks_info[exo_id, t, period_id] = raw[1+t][i]
        end
        terminal_info[exo_id, period_id] = raw[end][i]
    end
    return shocks_info, terminal_info
end

"""
    perfect_foresight_with_expectation_errors_setup!(context, field)

`perfect_foresight_with_expectation_errors_setup` (Dynare 7.2): `oo_.pfwee.shocks_info` and
`terminal_info` from the `shocks`/`mshocks` blocks (`learnt_in = 1`), the `shocks(learnt_in=...)`
and `endval(learnt_in=...)` blocks (integer or date periods and `learnt_in`, with
`first_simulation_period`/`last_simulation_period`), or from the CSV `datafile`; the initial
guess (`oo_.endo_simul`: the initial steady state or `histval` in the lag column, the steady
state elsewhere) and `oo_.exo_simul` (the steady state, the initial one in the lag row).
Options: `periods`, `first_simulation_period`, `last_simulation_period`, `datafile`,
`endval_steady_nocheck`. The `perfect_foresight_controlled_paths` blocks give the controlled paths known in
each informational period (`controlled_paths_by_period`), also with `datafile`. The `shock_paths` blocks take the
place of the blocks above (`shock_paths_information`); with `datafile` only their controlled paths are used.
"""
function perfect_foresight_with_expectation_errors_setup!(context::Context, field::Dict{String,Any})
    options = get(field, "options", Dict{String,Any}())
    for k in keys(options)
        k in PFWEE_SETUP_OPTIONS ||
            error("perfect_foresight_with_expectation_errors_setup: option $k is not supported by Dynare.jl")
    end
    context.models[1].exogenous_deterministic_nbr == 0 ||
        error("perfect_foresight_with_expectation_errors_setup: models with varexo_det are not supported by Dynare.jl yet")
    context.modfileinfo.has_initval_file &&
        error("perfect_foresight_with_expectation_errors_setup: cannot be used in conjunction with initval_file")
    periods, first_period, last_period = pf_simulation_periods(options)
    m = context.models[1]
    n = m.endogenous_nbr
    nx = m.exogenous_nbr
    ml = m.maximum_lag
    mlead = m.maximum_lead
    trends = context.results.model_results[1].trends
    ss, xss = current_steady_state(context)
    if context.modfileinfo.has_endval
        initial_ss = isempty(trends.endogenous_steady_state) ? zeros(n) : Vector{Float64}(trends.endogenous_steady_state)
        initial_xss = isempty(trends.exogenous_steady_state) ? zeros(nx) : Vector{Float64}(trends.exogenous_steady_state)
    else
        initial_ss = Float64[]
        initial_xss = Float64[]
    end
    shocks = deterministic_shocks(context)
    det_shocks = filter(s -> s.learnt_in == 1 && s.learnt_type == :level, shocks)
    learnt_shocks = filter(s -> !(s.learnt_in == 1 && s.learnt_type == :level), shocks)
    learnt_endval = get(context.workspaces, :learnt_endval, Tuple{Any,Int,Symbol,Float64}[])
    datafile = String(get(options, "datafile", ""))
    if !isempty(datafile) && !isfile(datafile)
        candidate = joinpath(dirname(context.modfileinfo.modfilepath), datafile)
        isfile(candidate) && (datafile = candidate)
    end
    if !isempty(datafile) && isfile(datafile)
        any(b -> !isempty(b.entries), shock_path_blocks(context)) &&
            @warn "perfect_foresight_with_expectation_errors_setup: since you passed the datafile option, the shocks on exogenous variables of the shock_paths blocks will be ignored"
        if !isempty(shocks) || !isempty(initial_ss) || !isempty(learnt_endval)
            @warn "perfect_foresight_with_expectation_errors_setup: since you passed the datafile option, the contents of shocks and endval blocks will be ignored"
        end
        shocks_info, terminal_info = read_pfwee_datafile(datafile, get_exogenous(context.symboltable), periods)
    else
        if isempty(learnt_shocks) && isempty(learnt_endval) && all(b -> isequal(b.learnt_in, 1), shock_path_blocks(context)) &&
            all(c -> isequal(c.learnt_in, 1), controlled_path_list(context))
            @warn "perfect_foresight_with_expectation_errors_setup: there is no shocks(learnt_in=...), endval(learnt_in=...), shock_paths(learnt_in=...) or perfect_foresight_controlled_paths(learnt_in=...) block, and you did not pass the datafile option, so there is no point in using this command"
        end
        isdate(p) = !(p isa Integer)
        if (any(s -> any(isdate, s.periods) || isdate(s.learnt_in), shocks) ||
            any(e -> isdate(e[1]), learnt_endval) || any(b -> b.contains_date, shock_path_blocks(context))) && isnothing(first_period)
            error("perfect_foresight_with_expectations_error_setup: at least one periods statement, or learnt_in option, or learnt_in() namespace in shock_paths block is specified using a date but neither first_simulation_period nor last_simulation_period option was passed")
        end
        shocks_info = fill(NaN, nx, periods, periods)
        terminal_info = fill(NaN, nx, periods)
        terminal_info[:, 1] .= xss
        shocks_info[:, :, 1] .= xss
        for s in det_shocks
            prds = [pfwee_index(p, first_period) for p in s.periods]
            if s.type == :level
                shocks_info[s.exo_id, prds, 1] .= s.value
            elseif s.type == :multiply_steady_state
                shocks_info[s.exo_id, prds, 1] .= xss[s.exo_id] * s.value
            else
                isempty(initial_xss) &&
                    error("Option relative_to_initval of mshocks block cannot be used without an endval block")
                shocks_info[s.exo_id, prds, 1] .= initial_xss[s.exo_id] * s.value
            end
        end
        for p in 1:periods
            if p > 1
                terminal_info[:, p] .= terminal_info[:, p-1]
                shocks_info[:, :, p] .= shocks_info[:, :, p-1]
            end
            for (learnt_in, exo_id, type, value) in learnt_endval
                pfwee_index(learnt_in, first_period) == p || continue
                if type == :level
                    terminal_info[exo_id, p] = value
                elseif type == :add
                    terminal_info[exo_id, p] = terminal_info[exo_id, p-1] + value
                elseif type == :multiply
                    terminal_info[exo_id, p] = terminal_info[exo_id, p-1] * value
                else
                    error("Unknown type in M_.learnt_endval")
                end
                shocks_info[exo_id, p:end, p] .= terminal_info[exo_id, p]
            end
            for s in learnt_shocks
                pfwee_index(s.learnt_in, first_period) == p || continue
                prds = [pfwee_index(q, first_period) for q in s.periods]
                if s.learnt_type == :level
                    shocks_info[s.exo_id, prds, p] .= s.value
                elseif s.learnt_type == :add
                    shocks_info[s.exo_id, prds, p] .= shocks_info[s.exo_id, prds, p-1] .+ s.value
                elseif s.learnt_type == :multiply
                    shocks_info[s.exo_id, prds, p] .= shocks_info[s.exo_id, prds, p-1] .* s.value
                elseif s.learnt_type == :multiply_steady_state
                    shocks_info[s.exo_id, prds, p] .= terminal_info[s.exo_id, p] * s.value
                else
                    error("Unknown type in M_.learnt_shocks")
                end
            end
        end
        # the shock_paths blocks replace the other ones (the preprocessor refuses a file with both)
        if !isempty(shock_path_blocks(context))
            shocks_info, terminal_info = shock_paths_information(context, periods, first_period, xss)
        end
    end
    controlled = [controlled_paths_by_period(context, periods, first_period; info_period = p) for p in 1:periods]
    # initial guess and exogenous paths
    hv = endo_histval(context)
    if isempty(hv)
        endo_simul = repeat(ss, 1, ml + periods + mlead)
        isempty(initial_ss) || (endo_simul[:, 1:ml] .= initial_ss)
    else
        isempty(initial_ss) || error("histval and endval cannot be used simultaneously")
        endo_simul = hcat(hv, repeat(ss, 1, periods + mlead))
    end
    exo_simul = repeat(transpose(xss), ml + periods + mlead, 1)
    isempty(initial_xss) || (exo_simul[1:ml, :] .= transpose(initial_xss))
    setup = PerfectForesightSetup72(periods, first_period, endo_simul, exo_simul, ss, xss, initial_ss,
                                    initial_xss, false, get(options, "simul.endval_steady_nocheck", false) == true)
    # MATLAB tests the option itself (options_.simul.last_simulation_period), not the date
    # get_simulation_periods derives from first_simulation_period and periods
    pfwee = PfweeSetup(setup, shocks_info, terminal_info,
                       haskey(options, "simul.last_simulation_period") ? last_period : nothing, controlled)
    context.workspaces[:pfwee] = pfwee
    return pfwee
end

"""
    perfect_foresight_with_expectation_errors_solver!(context, field)

`perfect_foresight_with_expectation_errors_solver` (Dynare 7.2): one perfect foresight problem per
informational period in which the information changes, from the paths found so far, with the
expected shocks and terminal condition of that period (`endval_steady` is forced: the terminal
steady state is recomputed); the first period of each solution is kept. Accepts the options of
`perfect_foresight_solver` and `constant_simulation_length` (every problem has `periods`
periods: the paths get longer). The homotopy completion share of period 1 is the maximum share of
the next periods; after a period solved by `homotopy_marginal_linearization_fallback`, the two partial
simulations of that period are the starting points of the next ones. `constant_simulation_length` can't be used
with controlled paths.
"""
function perfect_foresight_with_expectation_errors_solver!(context::Context, field::Dict{String,Any})
    options = persistent_noprint!(context, get(field, "options", Dict{String,Any}()))
    constant_length = get(options, "pfwee.constant_simulation_length", false) == true
    delete!(options, "pfwee.constant_simulation_length")
    o = pf_solver_options(persistent_solver_options!(context, options))
    haskey(context.workspaces, :pfwee) ||
        error("perfect_foresight_with_expectation_errors_solver: run perfect_foresight_with_expectation_errors_setup first")
    pfwee = context.workspaces[:pfwee]::PfweeSetup
    constant_length && !isnothing(pfwee.last_simulation_period) &&
        error("Options constant_simulation_length and last_simulation_period cannot be used together")
    constant_length && any(c -> any(!isempty, c), pfwee.controlled_paths) &&
        error("Options constant_simulation_length is incompatible with perfect_foresight_controlled_paths or shock_paths+exogenize block")
    s0 = pfwee.setup
    m = context.models[1]
    nx = m.exogenous_nbr
    ml = m.maximum_lag
    mlead = m.maximum_lead
    periods = s0.periods
    endo_simul = copy(s0.endo_simul)
    exo_simul = copy(s0.exo_simul)
    initial_ss = isempty(s0.initial_steady_state) ? copy(s0.steady_state) : copy(s0.initial_steady_state)
    initial_xss = isempty(s0.initial_exo_steady_state) ? copy(s0.exo_steady_state) : copy(s0.initial_exo_steady_state)
    steady_state = copy(s0.steady_state)
    info_period = 1
    increment = 0
    share1 = 1.0
    res = nothing
    # the controlled paths from period p on, as known in the informational period `info` (none: empty)
    known_from(info, p) = (c = pfwee.controlled_paths[info]; isempty(c) ? c : c[p:end])
    while info_period <= periods
        o.display && println("perfect_foresight_with_expectations_errors_solver: computing solution for information available at period $info_period")
        xss = pfwee.terminal_info[:, info_period]
        if constant_length && increment > 0
            endo_simul = hcat(endo_simul, repeat(steady_state, 1, increment))
            exo_simul = vcat(exo_simul, fill(NaN, increment, nx))
        end
        sim_length = constant_length ? periods : periods - info_period + 1
        endo = endo_simul[:, info_period:end]
        exo = exo_simul[info_period:end, :]
        exo[ml .+ (1:periods-info_period+1), :] .= transpose(pfwee.shocks_info[:, info_period:end, info_period])
        exo[ml+periods-info_period+2:end, :] .= transpose(xss)
        previous = nothing
        if info_period > 1 && share1 < 1 && o.homotopy_marginal_linearization_fallback > 0
            constant_length &&
                error("perfect_foresight_with_expectation_errors_solver: homotopy_marginal_linearization_fallback with an incomplete homotopy share can't be used with constant_simulation_length after the first informational period")
            from_increment(sim) = PartialSimulation72(sim.endo_simul[:, increment+1:end], sim.exo_simul[increment+1:end, :],
                                                      sim.steady_state, sim.exo_steady_state, sim.homotopy_completion_share)
            previous = (sim1 = from_increment(res.sim1), sim2 = from_increment(res.sim2))
        end
        controlled = known_from(info_period, info_period)
        all(isempty, controlled) && (controlled = ControlledPeriod[])
        setup = PerfectForesightSetup72(sim_length, nothing, endo, exo, steady_state, xss, initial_ss,
                                        initial_xss, mlead > 0, s0.endval_steady_nocheck, controlled)
        res = perfect_foresight_solver_72!(context, setup, o; store = false, previous)
        res.status ||
            error("perfect_foresight_with_expectation_errors_solver: failed to compute solution for information available at period $info_period")
        if info_period == 1
            share1 = res.homotopy_completion_share
            o.homotopy_max_completion_share = share1
        elseif res.homotopy_completion_share != share1
            error("perfect_foresight_solver_with_expectation_errors: could not find a solution for information available at period $info_period with the same homotopy completion share as period 1; a possible solution is to retry the simulation with homotopy_max_completion_share=$(floor(res.homotopy_completion_share*1000)/1000)")
        end
        endo_simul[:, info_period:end] .= res.endo_simul
        exo_simul[info_period:end, :] .= res.exo_simul
        steady_state = copy(res.steady_state)
        increment = 1
        while info_period + increment <= periods &&
              isequal_nan_strict(pfwee.terminal_info[:, info_period], pfwee.terminal_info[:, info_period+increment]) &&
              isequal_nan_strict(pfwee.shocks_info[:, info_period+increment:end, info_period],
                                 pfwee.shocks_info[:, info_period+increment:end, info_period+increment]) &&
              known_from(info_period, info_period + increment) == known_from(info_period + increment, info_period + increment)
            increment += 1
        end
        info_period += increment
    end
    nsim = size(endo_simul, 2) - ml - mlead
    results = DeterministicSimulationResults(res.status, res.error, res.iterations, res.homotopy_iterations,
                                             res.homotopy_completion_share, res.homotopy_linearization,
                                             res.homotopy_marginal_linearization, endo_simul, exo_simul,
                                             steady_state, res.controlled_paths_by_period, res.sim1, res.sim2)
    context.workspaces[:deterministic_simulation] = results
    store_simulation!(context, endo_simul, exo_simul, nsim, ml)
    return results
end

# MATLAB's all(a == b): false as soon as a NaN is compared
isequal_nan_strict(a, b) = all(a .== b)
