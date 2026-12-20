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

"What the `occbin_constraints`, `shocks(surprise)` and `occbin_setup` statements declared."
mutable struct OccbinSetup
    constraints::Vector{OccbinConstraint}
    difference::Any   # compiled constraint function, see make_occbin_difference
    simul::OccbinSimulOptions
    surprise_shocks::Vector{OccbinSurpriseShock}
    # the likelihood of estimation: the inversion filter (likelihood_inversion_filter) if true,
    # else the piecewise Kalman filter (MATLAB's default)
    inversion_filter::Bool
end
OccbinSetup() = OccbinSetup(OccbinConstraint[], nothing, OccbinSimulOptions(), OccbinSurpriseShock[], false)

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

mutable struct OccbinResults
    simul::Union{Nothing, OccbinSimulResults}
end
OccbinResults() = OccbinResults(nothing)
