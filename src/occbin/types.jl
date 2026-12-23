# OccBin types, included before dynare_containers.jl because Work and ModelResults hold them.
# Ported from Dynare 7.2's matlab/+occbin/ (Dynare Team, GPL-3+).

"One `occbin_constraints` entry. `switch_parameter` is the index of `occbin_<name>_bind`."
struct OccbinConstraint
    name::String
    bind::String
    relax::String
    switch_parameter::Int
end

"Regime history of one shock period: for each constraint, the regime sequence and its start periods."
struct OccbinRegime
    regime::Vector{Vector{Bool}}
    regimestart::Vector{Vector{Int}}
end
# value equality, as MATLAB's isequal on regime structures
Base.:(==)(a::OccbinRegime, b::OccbinRegime) = a.regime == b.regime && a.regimestart == b.regimestart
"The reference regime (no constraint binds) for `nc` constraints."
occbin_base_regime(nc::Int) = OccbinRegime([[false] for _ in 1:nc], [[1] for _ in 1:nc])

"""
Options of the OccBin solver: `options_.occbin.simul` in MATLAB, with the defaults of
matlab/+occbin/set_default_options.m (Dynare 7.2).
"""
Base.@kwdef mutable struct OccbinSimulOptions
    algo_truncation::Int = 1
    check_ahead_periods::Int = 200
    curb_retrench::Bool = false
    debug::Bool = false
    endo_init::Vector{Float64} = Float64[]
    exo_pos::Vector{Int} = Int[]
    init_binding_indicator::Matrix{Bool} = Matrix{Bool}(undef, 0, 0)
    init_regime::Vector{OccbinRegime} = OccbinRegime[]
    max_check_ahead_periods::Float64 = Inf
    maxit::Int = 30
    periodic_solution::Bool = false
    periodic_solution_strict::Bool = true
    periodic_solution_threshold::Int = 1
    periods::Int = 100
    piecewise_only::Bool = false
    SHOCKS::Matrix{Float64} = zeros(1, 0)
end

"A `shocks(surprise)` entry: shock `exo_id` takes `value` in `periods`."
struct OccbinSurpriseShock
    exo_id::Int
    periods::UnitRange{Int}
    value::Float64
end

"""
Options of the OccBin smoother (`options_.occbin.smoother`, matlab/+occbin/set_default_options.m,
Dynare 7.2, with its defaults). `occbin_setup` sets those that matlab/+occbin/setup.m copies:
`smoother_periods`, `smoother_maxit`, `smoother_check_ahead_periods`, `smoother_curb_retrench`,
`smoother_periodic_solution`, `smoother_debug`, `smoother_inversion_filter` (the IVF smoother
instead of the piecewise Kalman smoother); the others keep MATLAB's defaults.
"""
Base.@kwdef mutable struct OccbinSmootherOptions
    max_number_of_iterations::Int = 10   # iterations of DSGE_smoother.m's loop
    maxit::Int = 30                      # of the solver
    periods::Int = 3
    check_ahead_periods::Int = 200
    max_check_ahead_periods::Float64 = Inf
    curb_retrench::Bool = false
    periodic_solution::Bool = false
    first_period_occbin_update::Int = 1
    linear_smoother::Bool = true
    fast::Bool = false
    debug::Bool = false
    inversion_filter::Bool = false       # smoother_inversion_filter
    kalman_tol::Float64 = 1e-10          # options_.kalman_tol
    plot::Bool = true                    # options_.occbin.smoother.plot (src/occbin/smoother_plots.jl)
end

"What the `occbin_constraints`, `shocks(surprise)` and `occbin_setup` statements declared."
mutable struct OccbinSetup
    constraints::Vector{OccbinConstraint}
    difference::Any   # compiled constraint function, see make_occbin_difference
    simul::OccbinSimulOptions
    surprise_shocks::Vector{OccbinSurpriseShock}
    # the likelihood of estimation: the inversion filter (likelihood_inversion_filter) if true,
    # else the piecewise Kalman filter (MATLAB's default)
    inversion_filter::Bool
    # options of the OccBin smoother (options_.occbin.smoother)
    smoother::OccbinSmootherOptions
    # options of occbin_write_regimes (options_.occbin.write_regimes: type, filename, periods),
    # which persist from one call to the next as in MATLAB
    write_regimes::Dict{String, Any}
    # Dynare.jl only (not a MATLAB option): the PKF likelihood rejects a log likelihood above
    # OCCBIN_LIKELIHOOD_TRAP_THRESHOLD in absolute value, as the local patch of
    # dsge_likelihood.m does; false: stock Dynare 7.2 (see set_occbin_likelihood_trap!)
    likelihood_trap::Bool
end
OccbinSetup() = OccbinSetup(OccbinConstraint[], nothing, OccbinSimulOptions(), OccbinSurpriseShock[], false,
                            OccbinSmootherOptions(), Dict{String, Any}(), true)

"""
Options of the root-finder that matches the observed variables in the inversion filter
(`options_.occbin.solver`, matlab/+occbin/set_default_options.m, Dynare 7.2: `solve_algo = 3`,
csolve).
"""
Base.@kwdef struct OccbinSolverOptions
    maxit::Int = 10
    solve_tolf::Float64 = 1e-5
    solve_tolx::Float64 = 1e-10
end

"""
Output of the OccBin solver, as matlab/+occbin/solve_*_constraint(s).m return it: paths in
deviations from the steady state, and for each shock period the transition matrix `T`, shock
impact `R` and constant `C` of the piecewise solution.
"""
struct OccbinSolution
    piecewise::Matrix{Float64}
    linear::Matrix{Float64}
    regime_history::Vector{OccbinRegime}
    T::Array{Float64, 3}
    R::Array{Float64, 3}
    C::Matrix{Float64}
    error_flag::Int
end

"""
Results of `occbin_solver` (`oo_.occbin.simul` in MATLAB): `piecewise` and `linear` are in levels
(periods × endogenous variables, declaration order); `solution` holds the solver output in
deviations from `ys`.
"""
struct OccbinSimulResults
    piecewise::Matrix{Float64}
    linear::Matrix{Float64}
    ys::Vector{Float64}
    exo_pos::Vector{Int}
    shocks_sequence::Matrix{Float64}
    solution::OccbinSolution
end

"""
OccBin-specific results of the OccBin smoother (`oo_.occbin.smoother` and
`oo_.occbin.linear_smoother` in MATLAB, matlab/+occbin/DSGE_smoother.m, Dynare 7.2). The smoothed,
updated and filtered variables and shocks are in the estimation's `SmootherResults`
(`results.estimation.smoother`), as for linear models.

- `regime_history`: the regime of each period 1..T+1 (`oo_.occbin.smoother.regime_history`).
- `realtime_regime_history`: the regimes of the first pass, found by the OccBin Kalman update.
- `regime_history_iter`: one regime history per iteration of the smoother's loop, the realtime
  one first and the last simulated one last (`regime_history_iter`; MATLAB's iteration count is
  its length minus one).
- `error_flag`, `warning_flag`: MATLAB's codes (error 321: a simulation did not converge, 322:
  the realtime pass failed and the iterations did not converge; warning 320: converged to other
  regimes than the realtime ones, 321: the regimes cycle, 322: results of the realtime pass,
  323: fast algorithm). With `error_flag != 0` the estimation stores no smoother results.
- `linear_smoother`: the `SmootherResults` of the linear smoother (`oo_.occbin.linear_smoother`).
- `initial_state_uncertainty`: Var(y_0 | all data) (`oo_.Smoother.Init_State_uncertainty`), or
  `nothing` without `smoothed_state_uncertainty`.
- `stored`: MATLAB's condition for storing `oo_.occbin.smoother.etahat` and the other results and for
  the smoother's plots (DSGE_smoother.m line 577: the regimes no longer change, or cycle, or
  `smoother_debug` with more than one iteration, and `error_flag == 0`); false for the inversion filter.
"""
mutable struct OccbinSmootherResults
    regime_history::Vector{OccbinRegime}
    realtime_regime_history::Vector{OccbinRegime}
    regime_history_iter::Vector{Vector{OccbinRegime}}
    error_flag::Int
    warning_flag::Int
    linear_smoother::Any
    initial_state_uncertainty::Union{Nothing, Matrix{Float64}}
    stored::Bool
end
OccbinSmootherResults(regime_history, realtime_regime_history, regime_history_iter, error_flag, warning_flag,
                      linear_smoother, initial_state_uncertainty) =
    OccbinSmootherResults(regime_history, realtime_regime_history, regime_history_iter, error_flag, warning_flag,
                          linear_smoother, initial_state_uncertainty, false)

"""
One panel of an `occbin_graph` figure (matlab/+occbin/graph.m, Dynare 7.2): the variable `name`
(`kind` `:endogenous` or `:exogenous`, `index` its position in the declaration order), the
piecewise-linear path (for a shock, its surprise-shock sequence padded with zeros) and the linear
path (`nothing` for a shock: MATLAB draws none), plotted against periods `1:length(piecewise)`
with a dashed zero line, on the axis limits `xlims`, `ylims` that MATLAB sets.
"""
struct OccbinGraphPanel
    name::String
    kind::Symbol
    index::Int
    piecewise::Vector{Float64}
    linear::Union{Nothing, Vector{Float64}}
    xlims::Tuple{Float64, Float64}
    ylims::Tuple{Float64, Float64}
end

"""
One `occbin_graph` figure: its name, the subplot grid `nrows` × `ncols` of pltorg.m (MATLAB's
`subplot(nr, nc, k)`, `lr`, `lc` on the last figure), the panels in subplot order, the legend of
the first panel, and the file name without extension (`<model>/graphs/<model>_occbin_<k>`).
"""
struct OccbinGraphFigure
    name::String
    nrows::Int
    ncols::Int
    panels::Vector{OccbinGraphPanel}
    legend::Vector{String}
    filename::String
end

"""
What one `occbin_graph` command drew: `steady_state` is false with `noconstant` (endogenous
paths in deviations from the steady state), the figures, and the files written (none with the
`nograph` keyword of `Dynare.occbin_graph!`).
"""
struct OccbinGraphResults
    steady_state::Bool
    figures::Vector{OccbinGraphFigure}
    files::Vector{String}
end

mutable struct OccbinResults
    simul::Union{Nothing, OccbinSimulResults}
    smoother::Union{Nothing, OccbinSmootherResults}
    # one entry per occbin_graph command, in order (MATLAB stores nothing)
    graphs::Vector{OccbinGraphResults}
end
OccbinResults() = OccbinResults(nothing, nothing, OccbinGraphResults[])
