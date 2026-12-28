# Parity test: the block shock_paths (perfect_foresight_setup, perfect_foresight_solver and
# perfect_foresight_with_expectation_errors_setup/_solver) against MATLAB Dynare 7.2 (stock files). Cases: cases.txt; fixtures:
# fixtures.csv, info.csv, written by make_fixtures.m (run_matlab.sh). What each case is for: README.md.
# The preprocessor of DynarePreprocessor_jll doesn't know the block: with it, only the errors are tested (also in test_preprocessor.jl).
using Dynare
using Dynare.Printf: @printf
using Test
include(joinpath(@__DIR__, "..", "preprocessor_binary.jl"))   # PP_72

const SP_DIR = @__DIR__
const SP_TOL = 1e-9     # |Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)

sp_lines(file) = [l for l in eachline(joinpath(SP_DIR, file)) if !startswith(l, "# ") && !isempty(strip(l))]

# (name, base, defines, lines) of cases.txt
const SP_CASES = let cases = NamedTuple[]
    for l in eachline(joinpath(SP_DIR, "cases.txt"))
        if startswith(l, "### ")
            name, base, defines = String.(split(l[5:end], ','))
            push!(cases, (; name, base, defines = ["-D" * d for d in split(defines)], lines = String[]))
        elseif !startswith(l, "# ")
            push!(cases[end].lines, l)
        end
    end
    cases
end
const SP_FX = Dict((String(f[1]), String(f[2]), String(f[3])) => parse.(Float64, f[4:end])
                   for f in (split(l, ',') for l in sp_lines("fixtures.csv")))
const SP_INFO = Dict((String(f[1]), String(f[2])) => String(f[3])
                     for f in (split(l, ','; limit = 3) for l in sp_lines("info.csv")))

sp_names(case, object) = [k[3] for k in keys(SP_FX) if k[1] == case && k[2] == object]
sp_gap(x::Real, y::Real) = isequal(x, y) || x == y ? 0.0 : (g = abs(x - y)/max(1.0, abs(y)); isnan(g) ? Inf : g)
sp_gap(x, y) = length(x) == length(y) ? maximum(sp_gap(a, b) for (a, b) in zip(x, y); init = 0.0) : Inf

# runs a .mod text in a temporary folder; returns the context or the exception ([] when the preprocessor fails)
function sp_run(name, text, defines = String[])
    return mktempdir() do tmp
        write(joinpath(tmp, name * ".mod"), text)
        cd(tmp) do
            try
                redirect_stdout(() -> dynare(name * ".mod", defines..., "stoponerror"), devnull)
            catch e
                e
            end
        end
    end
end
sp_base(base) = read(joinpath(SP_DIR, base * ".mod"), String) * "\n"
sp_run(c::NamedTuple) = sp_run(c.name, sp_base(c.base) * join(c.lines, "\n") * "\n", c.defines)
sp_message(r) = r isa Exception ? sprint(showerror, r) : ""

sp_index(context, v) = context.symboltable[v].orderintype

# the largest gap between the rows of a matrix (variables x periods) and MATLAB's rows of `object`
function sp_path_gap(context, x, case, object)
    vars = sp_names(case, object)
    @test length(vars) == size(x, 1)
    return maximum(sp_gap(x[sp_index(context, v), :], SP_FX[(case, object, v)]) for v in vars; init = 0.0)
end

# the controlled paths as a Dict "period:endo:exo" => [value, learnt_in]
function sp_controlled(context, controlled, prefix = "")
    endo = Dynare.get_endogenous(context.symboltable)
    exo = Dynare.get_exogenous(context.symboltable)
    return Dict("$prefix$p:$(endo[i]):$(exo[j])" => [v, l] for (p, c) in enumerate(controlled)
                for (i, j, v, l) in zip(c.exogenize_id, c.endogenize_id, c.values, c.learnt_in))
end
sp_same(d, case, object) = Set(keys(d)) == Set(sp_names(case, object)) &&
    all(sp_gap(v, SP_FX[(case, object, k)]) <= 1e-15 for (k, v) in d)

# the values of the block are arithmetic on the same numbers: equal to MATLAB's, but for the cases with the mathematical functions of
# each language's library (in the block, or in a steady state that it reads: 1e-14, some units in the last place) and for the exogenous
# variables that a controlled path leaves free (solved for)
const SP_FUNCTIONS = ("pf_expressions", "pf_second_setup")
sp_exo_tolerance(case) = !isempty(sp_names(case, "controlled")) || !isempty(sp_names(case, "pfwee")) ? SP_TOL :
                         case in SP_FUNCTIONS ? 1e-14 : 0.0

# MATLAB stops on a fault of its own code (README.md), Dynare.jl solves the problem: the case that has the same solution in MATLAB
const SP_MATLAB_FAULTS = Dict("ee_integer_and_date_block" => "ee_integer_and_date_block_reference")
# what Dynare.jl's message must contain where MATLAB stops too
const SP_NO_DATES = "the shock_paths block contains dates but neither first_simulation_period nor last_simulation_period option was passed"
const SP_ERRORS = Dict(
    "pf_first_period_lag" => "refers in period 1 to the value of x in period 0, outside the simulation",
    "pf_dates_error" => SP_NO_DATES,
    "pf_dates_controlled_error" => SP_NO_DATES,
    "pf_histval_end" => "histval and endval cannot be used simultaneously",
    "pf_controlled_two_blocks" => "variable c is exogenized two times in period 3",
    "backward_end" => "can't be used in a purely backward or static model",
    "ee_prev_in_first_period" => "refers to the information of period 0, which is before the first period",
    "ee_reference_to_later_information" => "refers to the information of period 6, which is not known in period 3",
    "ee_reference_before_first_period" => "refers to the information of period 0, which is before the first period",
    "ee_lead_beyond_the_end" => "refers in period 41 to the value of x in period 42, outside the simulation",
    "ee_dates_error" => "or learnt_in() namespace in shock_paths block is specified using a date but neither",
    "ee_controlled_before_learnt_in" => "the periods are inconsistent with the learnt_in value")
# the preprocessor's messages
const SP_PREPROCESSOR_ERRORS = Dict(
    "pf_learnt_in_no_ee" => "block can only be used in conjunction with the 'perfect_foresight_with_expectation_errors_setup'",
    "pf_with_shocks" => "the 'shock_paths' block cannot be used in conjunction with either 'shocks'",
    "pf_with_endval" => "the 'shock_paths' block cannot be used in conjunction with either 'shocks'",
    "pf_options_comma" => "syntax error, unexpected COMMA")

function sp_check(case, context)
    exo_steady = Dynare.current_steady_state(context)[2]
    if !haskey(SP_INFO, (case, "status"))
        # the setup only
        setup = context.workspaces[:perfect_foresight_setup]
        @test sp_path_gap(context, setup.endo_simul, case, "endo_simul") == 0
        @test sp_path_gap(context, permutedims(setup.exo_simul), case, "exo_simul") == 0
        @test sp_path_gap(context, setup.steady_state, case, "steady_state") == 0
        @test sp_path_gap(context, setup.exo_steady_state, case, "exo_steady_state") == 0
        @test sp_path_gap(context, setup.initial_steady_state, case, "initial_steady_state") == 0
        @test sp_path_gap(context, setup.initial_exo_steady_state, case, "initial_exo_steady_state") == 0
        @test exo_steady == setup.exo_steady_state
        return
    end
    sim = Dynare.deterministic_simulation(context)
    @test sim isa Dynare.DeterministicSimulationResults
    @test sim.status == (SP_INFO[(case, "status")] == "1")
    @test sim.homotopy_iterations == parse(Int, SP_INFO[(case, "homotopy_iterations")])
    @test sim.homotopy_completion_share == parse(Float64, SP_INFO[(case, "homotopy_completion_share")])
    iterations = get(SP_INFO, (case, "iterations"), "")
    endo = sp_path_gap(context, sim.endo_simul, case, "endo_simul")
    exo = sp_path_gap(context, permutedims(sim.exo_simul), case, "exo_simul")
    ss = sp_path_gap(context, reshape(sim.steady_state, :, 1), case, "steady_state")
    err = sp_gap(sim.error, SP_FX[(case, "error", "max")][1])
    @printf("  %-36s endo %.1e, exo %.1e, steady state %.1e, error %.1e (%.1e), iterations %s (%s), status %d\n", case, endo, exo, ss,
            err, sim.error, sim.iterations, iterations, sim.status)
    @test max(endo, ss) <= SP_TOL
    @test exo <= sp_exo_tolerance(case)
    @test err <= SP_TOL
    # the preprocessor's JSON doesn't tell a model(linear): Dynare.jl runs Newton's method, MATLAB solves in one step
    linear = iterations == "" && !ismissing(sim.iterations)
    @test linear || isequal(sim.iterations, iterations == "" ? missing : parse(Int, iterations))
    @test sp_same(sp_controlled(context, sim.controlled_paths_by_period), case, "controlled")
    for (name, partial) in (("sim1", sim.sim1), ("sim2", sim.sim2))
        if isnothing(partial)
            @test isempty(sp_names(case, name * "_endo"))
        else
            @test partial.homotopy_completion_share == SP_FX[(case, name * "_share", "share")][1]
            @test sp_path_gap(context, partial.endo_simul, case, name * "_endo") <= SP_TOL
            @test sp_path_gap(context, permutedims(partial.exo_simul), case, name * "_exo") <= SP_TOL
        end
    end
    if haskey(SP_INFO, (case, "pfwee_changes"))
        pfwee = context.workspaces[:pfwee]
        known = pfwee.controlled_paths
        changes = filter(i -> i == 1 || known[i] != known[i-1], eachindex(known))
        @test changes == parse.(Int, split(SP_INFO[(case, "pfwee_changes")]))
        @test sp_same(merge(Dict{String,Vector{Float64}}(), (sp_controlled(context, known[i], "$i:") for i in changes)...), case, "pfwee")
        s, t = pfwee.shocks_info, pfwee.terminal_info
        changes = filter(i -> i == 1 || !isequal(s[:, :, i], s[:, :, i-1]) || !isequal(t[:, i], t[:, i-1]), axes(t, 2))
        @test changes == parse.(Int, split(SP_INFO[(case, "info_changes")]))
        for i in changes, v in Dynare.get_exogenous(context.symboltable)
            @test s[sp_index(context, v), :, i] == SP_FX[(case, "shocks_info", "$i:$v")]
            @test t[sp_index(context, v), i] == SP_FX[(case, "terminal_info", "$i:$v")][1]
        end
    else
        # the values that MATLAB's oo_ holds after the commands (with a permanent shock, those of an endval block)
        @test sp_gap(exo_steady, [SP_FX[(case, "exo_steady_state", v)][1] for v in Dynare.get_exogenous(context.symboltable)]) == 0
        setup = context.workspaces[:perfect_foresight_setup]
        if isempty(sp_names(case, "initial_steady_state"))
            @test isempty(setup.initial_steady_state)
        else
            @test sp_path_gap(context, setup.initial_steady_state, case, "initial_steady_state") <= SP_TOL
            @test sp_path_gap(context, setup.initial_exo_steady_state, case, "initial_exo_steady_state") == 0
        end
    end
end

if PP_72
    @testset verbose = true "shock_paths (MATLAB Dynare 7.2)" begin
        @testset "$(c.name)" for c in SP_CASES
            case = c.name
            failed = SP_INFO[(case, "failed")] == "1"
            r = sp_run(c)
            message = sp_message(r)
            if failed && SP_INFO[(case, "message")] == "Dynare: preprocessing failed"
                @test r == []
                @test occursin(SP_PREPROCESSOR_ERRORS[case], pp_last_error_message())
            elseif haskey(SP_MATLAB_FAULTS, case)
                @test failed && r isa Dynare.Context
                r isa Dynare.Context || (println("  $case: ", first(message, 400)); continue)
                sim = Dynare.deterministic_simulation(r)
                same = SP_MATLAB_FAULTS[case]
                @test sim.status
                @test sp_path_gap(r, permutedims(sim.exo_simul), same, "exo_simul") == 0
                @test sp_path_gap(r, sim.endo_simul, same, "endo_simul") <= SP_TOL
            elseif failed
                @test occursin(SP_ERRORS[case], message)
                occursin(SP_ERRORS[case], message) || println("  $case: ", first(message, 400))
            else
                @test r isa Dynare.Context
                r isa Dynare.Context || (println("  $case: ", first(message, 400)); continue)
                sp_check(case, r)
            end
        end
    end
else
    @testset "shock_paths with the preprocessor of DynarePreprocessor_jll: errors" begin
        # the block begins with exogenize: passed on as MATLAB lines
        for name in ("suite_ramst_controlled", "sw_rate_path")
            c = only(filter(c -> c.name == name, SP_CASES))
            lines = filter(l -> !startswith(l, "  var "), c.lines)
            r = sp_run((; c..., lines))
            @test occursin("the block shock_paths is not known to the preprocessor in use", sp_message(r))
            @test occursin("environment variable DYNARE_PREPROCESSOR", sp_message(r))
        end
        # a line that begins with var: the preprocessor stops
        @test sp_run(only(filter(c -> c.name == "pf_one_period", SP_CASES))) == []
    end
end
