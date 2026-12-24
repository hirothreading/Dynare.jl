# Parity test against MATLAB Dynare 7.2: the option noprint persists from one command to the next (MATLAB's options_.noprint).
# Dynare.jl: persistent_noprint!, current_noprint (src/small_commands.jl). Cases, fixtures and how to regenerate them: README.md.
using Dynare
using CSV
using Test

const NP_DIR = @__DIR__
const NP_INPUTS = [joinpath(NP_DIR, "shocks.inc"), joinpath(NP_DIR, "..", "priors_shocks", "ps_model.inc"),
                   joinpath(NP_DIR, "..", "prior_bounds", "pb_model.inc"), joinpath(NP_DIR, "..", "covariance_checks", "cc_data.csv")]
const NP_ROWS = [(case = r.case, index = r.index, command = ismissing(r.command) ? "" : r.command, quantity = r.quantity,
                  value = ismissing(r.value) ? "" : r.value)
                 for r in CSV.File(joinpath(NP_DIR, "fixtures.csv"); comment = "#", stringtype = String, types = Dict(:value => String))]
# the line that the output of each command always has in Dynare.jl when it prints (MATLAB's lines: make_fixtures.m)
const NP_LINES = Dict("steady" => "Steady state", "check" => "EIGENVALUES", "stoch_simul" => "MODEL SUMMARY",
                      "perfect_foresight_solver" => "Perfect foresight solution found", "simul" => "Perfect foresight solution found",
                      "perfect_foresight_with_expectation_errors_solver" => "computing solution for information available at period",
                      "estimation" => "MCMC Inefficiency factors per block")
# MATLAB's print_info.m raises no error with noprint: the command returns without results and the run goes on. Dynare.jl raises it
const NP_ERRORS = ("error_steady_noprint", "error_stoch_simul_noprint", "error_estimation_noprint")

function np_cases()
    cases = NamedTuple[]
    for l in eachline(joinpath(NP_DIR, "cases.txt"))
        if startswith(l, "===")
            name, _, model = strip.(split(l[4:end], '|'))
            push!(cases, (name = String(name), model = String(model), lines = String[]))
        elseif !startswith(l, "#") && !isempty(strip(l))
            push!(cases[end].lines, l)
        end
    end
    return cases
end

# the .mod file of a case, with a mark after each command, as make_fixtures.m's mod_file, and its commands
function np_mod_file(model, lines)
    text = model == "sw" ? ["@#include \"ps_model.inc\"", "@#include \"shocks.inc\""] : model == "small" ? ["@#include \"pb_model.inc\""] : String[]
    commands = String[]
    block = false
    for s in lines
        first = match(r"^[\w\.]+", s).match
        if block || first in ("var", "varexo", "model", "initval", "shocks", "estimated_params")
            first in ("model", "initval", "shocks", "estimated_params") && (block = true)
            s == "end;" && (block = false)
            push!(text, s)
            continue
        end
        isempty(commands) && push!(text, "println(\"@@MARK 0\");")
        push!(text, s)
        push!(commands, first)
        push!(text, "println(\"@@MARK $(length(commands))\");")
    end
    return join(text, "\n") * "\n", commands
end

# (context or nothing, output, error message)
function np_run(name, text)
    mktempdir() do tmp
        foreach(f -> cp(f, joinpath(tmp, basename(f))), NP_INPUTS)
        file = joinpath(tmp, name * ".mod")
        write(file, text)
        out = joinpath(tmp, "out.txt")
        context, msg = open(out, "w") do io
            redirect_stdout(io) do
                try
                    # the tables are printed with @info
                    Base.CoreLogging.with_logger(() -> cd(() -> dynare(file, "stoponerror"), tmp), Base.CoreLogging.SimpleLogger(stdout)), ""
                catch e
                    nothing, sprint(showerror, e)
                end
            end
        end
        return context, read(out, String), msg
    end
end

@testset "noprint from one command to the next (MATLAB Dynare 7.2)" begin
    @testset "$(case.name)" for case in np_cases()
        value(index, quantity) = only(r.value for r in NP_ROWS if r.case == case.name && r.index == index && r.quantity == quantity)
        text, commands = np_mod_file(case.model, case.lines)
        context, out, msg = np_run("np_" * case.name, text)
        status = context === nothing ? "error" : "ok"
        parts = split(out, r"@@MARK \d+\n")
        if case.name in NP_ERRORS
            @test_broken status == value(0, "status")
            @test length(parts) - 2 == parse(Int, value(0, "passed")) - 1
            continue
        end
        @test status == value(0, "status")
        status == "ok" || value(0, "status") == "error" || println("  $(case.name): $(first(msg, 400))")
        @test length(parts) - 2 == parse(Int, value(0, "passed"))
        status == "ok" || continue
        for (k, command) in enumerate(commands)
            haskey(NP_LINES, command) || continue
            printed = occursin(NP_LINES[command], parts[k+1])
            printed == (value(k, "printed") == "1") || println("  $(case.name), command $k ($command): printed $printed\n", first(parts[k+1], 500))
            @test printed == (value(k, "printed") == "1")
        end
        @test Dynare.current_noprint(context) == (value(length(commands), "noprint") == "1")
    end
end
