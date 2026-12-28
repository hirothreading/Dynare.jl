# Parity test: the block perfect_foresight_controlled_paths (perfect_foresight_solver and
# perfect_foresight_with_expectation_errors_solver) against MATLAB Dynare 7.2 (stock files). Cases: cases.txt; fixtures:
# fixtures.csv, info.csv, written by make_fixtures.m (run_matlab.sh). What each case is for: README.md.
using Dynare
using Dynare.Printf: @printf
using Test
include(joinpath(@__DIR__, "..", "preprocessor_binary.jl"))   # PP_72

const CP_DIR = @__DIR__
const CP_TOL = 1e-9     # |Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)

cp_lines(file) = [l for l in eachline(joinpath(CP_DIR, file)) if !startswith(l, "# ") && !isempty(strip(l))]

# (name, base, defines, lines) of cases.txt
const CP_CASES = let cases = NamedTuple[]
    for l in eachline(joinpath(CP_DIR, "cases.txt"))
        if startswith(l, "### ")
            name, base, defines = String.(split(l[5:end], ','))
            push!(cases, (; name, base, defines = String.(split(defines)), lines = String[]))
        elseif !startswith(l, "# ")
            push!(cases[end].lines, l)
        end
    end
    cases
end
const CP_FX = Dict((String(f[1]), String(f[2]), String(f[3])) => parse.(Float64, f[4:end])
                   for f in (split(l, ',') for l in cp_lines("fixtures.csv")))
const CP_INFO = Dict((String(f[1]), String(f[2])) => String(f[3])
                     for f in (split(l, ','; limit = 3) for l in cp_lines("info.csv")))

cp_names(case, object) = [k[3] for k in keys(CP_FX) if k[1] == case && k[2] == object]
cp_gap(x::Real, y::Real) = isequal(x, y) || x == y ? 0.0 : (g = abs(x - y)/max(1.0, abs(y)); isnan(g) ? Inf : g)
cp_gap(x, y) = length(x) == length(y) ? maximum(cp_gap(a, b) for (a, b) in zip(x, y); init = 0.0) : Inf

# runs a case in a temporary folder; returns the context or the exception ([] when the preprocessor fails)
function cp_run(name, base, defines, lines)
    return mktempdir() do tmp
        write(joinpath(tmp, name * ".mod"), read(joinpath(CP_DIR, base * ".mod"), String) * "\n" * join(lines, "\n") * "\n")
        cd(tmp) do
            try
                redirect_stdout(() -> dynare(name * ".mod", defines..., "stoponerror"), devnull)
            catch e
                e
            end
        end
    end
end
cp_run(c) = cp_run(c.name, c.base, c.defines, c.lines)

# the row of an endogenous variable (MATLAB's names of the auxiliary variables are in the symbol table's order after the others)
cp_index(context, v) = context.symboltable[v].orderintype

# the largest gap between the rows of a matrix (variables x periods) and MATLAB's rows of `object`
function cp_path_gap(context, x, case, object)
    vars = cp_names(case, object)
    @test length(vars) == size(x, 1)
    return maximum(cp_gap(x[cp_index(context, v), :], CP_FX[(case, object, v)]) for v in vars; init = 0.0)
end

# the controlled paths as a Dict "period:endo:exo" => [value, learnt_in]
function cp_controlled(context, controlled, prefix = "")
    endo = Dynare.get_endogenous(context.symboltable)
    exo = Dynare.get_exogenous(context.symboltable)
    return Dict("$prefix$p:$(endo[i]):$(exo[j])" => [v, l] for (p, c) in enumerate(controlled)
                for (i, j, v, l) in zip(c.exogenize_id, c.endogenize_id, c.values, c.learnt_in))
end
cp_same(d, case, object) = Set(keys(d)) == Set(cp_names(case, object)) &&
    all(cp_gap(v, CP_FX[(case, object, k)]) <= 1e-15 for (k, v) in d)

# MATLAB stops on a fault of its own code (README.md), Dynare.jl solves the problem: the case that has the same solution in MATLAB
const CP_MATLAB_FAULTS = Dict(
    "nk_period_zero_shock" => "nk_period_one_shock",    # but for the exogenous variable in period 0, which is not in the model
    "nk_one_simulation_period" => "nk_one_simulation_period_ssa1",
    "ee_last_period" => "ee_last_period_ssa1",
    "nk_linear_approximation_last" => "nk_linear_last_ssa1",
    "nk_linear_last" => "nk_linear_last_ssa1",
    "rbc_tight" => "rbc_ssa1")
# what Dynare.jl's message must contain where MATLAB stops too
const CP_ERRORS = Dict(
    "nk_linear_approximation_ssa7" => "The combination of the linear or linear_approximation option, stack_solve_algo=7 and",
    "nk_lmmcp" => "is not available for mixed-complementarity problems",
    "nk_ssa7_sa10" => "is not available for mixed-complementarity problems",
    "nk_terminal_period" => "The endogenous_terminal_period option not available with perfect_foresight_controlled_paths",
    "nk_exclude_free" => "Exogenous e_r cannot be in the homotopy_exclude_varexo option",    # MATLAB names e_a
    "nk_exclude_free_second" => "Exogenous e_r cannot be in the homotopy_exclude_varexo option",
    "nk_extended_path" => "extended_path: command is not compatible with perfect_foresight_controlled_paths block",
    "model_backward" => "not available with purely backward, purely forward or static models",
    "model_forward" => "not available with purely backward, purely forward or static models",
    "nk_shock_on_free" => "Exogenous variable e_r is present in both the shocks and the perfect_foresight_controlled_paths in period 3",
    "nk_exogenized_twice" => "variable r is exogenized two times in period 4",
    "nk_endogenized_twice" => "variable e_r is endogenized two times in period 4",
    "nk_same_pair_twice" => "variable r is exogenized two times in period 4",
    "nk_beyond_periods" => "variable r is exogenized in period 21, outside the simulation (periods 1 to 20)",
    "nk_dates_no_first_period" => "neither first_simulation_period nor last_simulation_period option was passed",
    "ee_periods_before_learnt_in" => "the periods are inconsistent with the learnt_in value",
    "ee_dates_before_learnt_in" => "the periods are inconsistent with the learnt_in value",
    "ee_shock_on_free" => "Exogenous variable e_r is present in both the shocks and the perfect_foresight_controlled_paths in period 5",
    "ee_learnt_shock_on_free" => "Exogenous variable e_r is present in both the shocks(learnt_in=2) and the",
    "ee_second_learnt_shock_on_free" => "Exogenous variable e_r is present in both the shocks(learnt_in=4) and the",
    "ee_constant_length" => "Options constant_simulation_length is incompatible with perfect_foresight_controlled_paths")
# the terminal steady state (steady_solve_algo = 13, MATLAB's MEX file block_trust_region) isn't found by Dynare.jl's solver from the
# start values of the endval block; the cases growth_* are the same with the steady state in closed form
const CP_STEADY_STATE = ("suite_homotopy_lin", "suite_homotopy_marglin", "suite_ee_homotopy_lin", "suite_ee_homotopy_marglin")

function cp_check(case, context)
    sim = Dynare.deterministic_simulation(context)
    @test sim isa Dynare.DeterministicSimulationResults
    status = CP_INFO[(case, "status")] == "1"
    @test sim.status == status
    @test sim.homotopy_iterations == parse(Int, CP_INFO[(case, "homotopy_iterations")])
    @test sim.homotopy_completion_share == parse(Float64, CP_INFO[(case, "homotopy_completion_share")])
    iterations = get(CP_INFO, (case, "iterations"), "")
    endo = cp_path_gap(context, sim.endo_simul, case, "endo_simul")
    exo = cp_path_gap(context, permutedims(sim.exo_simul), case, "exo_simul")
    ss = cp_path_gap(context, reshape(sim.steady_state, :, 1), case, "steady_state")
    err = cp_gap(sim.error, CP_FX[(case, "error", "max")][1])
    @printf("  %-34s endo %.1e, exo %.1e, steady state %.1e, error %.1e (%.1e), iterations %s (%s), status %d\n", case, endo, exo, ss,
            err, sim.error, sim.iterations, iterations, sim.status)
    @test max(endo, exo, ss) <= CP_TOL
    if case == "rbc_no_effect"
        # a failure: the residual after 50 steps on a singular system, where MATLAB's A\b still returns finite numbers for a part of
        # the unknowns and Dynare.jl's step is 0
        @test_broken err <= CP_TOL
    else
        @test err <= CP_TOL
    end
    # the preprocessor's JSON doesn't tell a model(linear): Dynare.jl runs Newton's method, MATLAB solves in one step
    linear = iterations == "" && !ismissing(sim.iterations)
    @test linear || isequal(sim.iterations, iterations == "" ? missing : parse(Int, iterations))
    @test cp_same(cp_controlled(context, sim.controlled_paths_by_period), case, "controlled")
    for (name, partial) in (("sim1", sim.sim1), ("sim2", sim.sim2))
        if isnothing(partial)
            @test isempty(cp_names(case, name * "_endo"))
        else
            @test partial.homotopy_completion_share == CP_FX[(case, name * "_share", "share")][1]
            @test cp_path_gap(context, partial.endo_simul, case, name * "_endo") <= CP_TOL
            @test cp_path_gap(context, permutedims(partial.exo_simul), case, name * "_exo") <= CP_TOL
        end
    end
    if haskey(CP_INFO, (case, "pfwee_changes"))
        known = context.workspaces[:pfwee].controlled_paths
        changes = filter(i -> i == 1 || known[i] != known[i-1], eachindex(known))
        @test changes == parse.(Int, split(CP_INFO[(case, "pfwee_changes")]))
        @test cp_same(merge(Dict{String,Vector{Float64}}(), (cp_controlled(context, known[i], "$i:") for i in changes)...), case, "pfwee")
    end
end

@testset verbose = true "perfect_foresight_controlled_paths (MATLAB Dynare 7.2)" begin
    @testset "$(c.name)" for c in CP_CASES
        case = c.name
        failed = CP_INFO[(case, "failed")] == "1"
        r = cp_run(c)
        message = r isa Exception ? sprint(showerror, r) : ""
        controlled = any(l -> startswith(l, "perfect_foresight_controlled_paths"), c.lines)
        if !PP_72 && controlled && any(l -> startswith(l, "perfect_foresight_with_expectation_errors_setup"), c.lines)
            # the pinned preprocessor drops the option learnt_in of the block: an error, not a wrong simulation
            @test occursin("the preprocessor in use does not pass on the option learnt_in", message)
            failed || @test_broken r isa Dynare.Context
        elseif failed && CP_INFO[(case, "message")] == "Dynare: preprocessing failed"
            # dynare() returns [] when the preprocessor fails; the pinned one accepts nk_learnt_in_plain_setup, an error later
            @test !(r isa Dynare.Context)
        elseif case in CP_STEADY_STATE
            @test CP_INFO[(case, "status")] == "1"
            @test_broken r isa Dynare.Context && Dynare.deterministic_simulation(r).status
        elseif case == "nk_no_effect_linear"
            # the free exogenous variable has no effect on the controlled variable: the system is singular. MATLAB reports a success
            # with a residual of 1.9; Dynare.jl a failure
            @test CP_INFO[(case, "status")] == "1" && CP_FX[(case, "error", "max")][1] > 1
            @test r isa Dynare.Context && !Dynare.deterministic_simulation(r).status
        elseif case == "rbc_tolf_tiny"
            # MATLAB stops (lin_solve.m's scalar 0); no solution at this tolerance in Dynare.jl
            @test failed && r isa Dynare.Context && !Dynare.deterministic_simulation(r).status
        elseif case == "nk_linear_ssa7"
            # MATLAB refuses a model(linear) here; Dynare.jl doesn't know that the model is linear (not in the JSON) and solves it
            @test failed
            @test cp_path_gap(r, Dynare.deterministic_simulation(r).endo_simul, "nk_range", "endo_simul") <= CP_TOL
        elseif haskey(CP_MATLAB_FAULTS, case)
            @test failed && r isa Dynare.Context
            r isa Dynare.Context || (println("  $case: ", first(message, 400)); continue)
            sim = Dynare.deterministic_simulation(r)
            same = CP_MATLAB_FAULTS[case]
            ml = r.models[1].maximum_lag
            exo = maximum(cp_gap(sim.exo_simul[ml+1:end, cp_index(r, v)], CP_FX[(same, "exo_simul", v)][ml+1:end])
                          for v in cp_names(same, "exo_simul"))
            endo = cp_path_gap(r, sim.endo_simul, same, "endo_simul")
            @printf("  %-34s endo %.1e, exo %.1e (against %s)\n", case, endo, exo, same)
            @test sim.status
            @test max(endo, exo) <= CP_TOL
        elseif failed
            @test occursin(CP_ERRORS[case], message)
        else
            @test r isa Dynare.Context
            r isa Dynare.Context || (println("  $case: ", first(message, 400)); continue)
            cp_check(case, r)
        end
    end
end
