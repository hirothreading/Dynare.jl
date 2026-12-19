# Diagnostic driver (baseline only, not a test change). Runs the unmodified test code
# unit by unit, each in its own testset, so one failure doesn't hide the rest.
# Run from test/ with the test environment active.
using Pardiso
using Dynare
using PATHSolver
using Test

lines(f, r) = join(readlines(f)[r], "\n")
units = [
    ("test_steadystate.jl", read("test_steadystate.jl", String)),
    ("test_scenario.jl", read("test_scenario.jl", String)),
    ("test_deterministic_trends.jl", read("test_deterministic_trends.jl", String)),
    ("sparsegrids L4 irbc N=2 NewtonRaphson", lines("test_sparsegrids.jl", 1:4)),
    ("sparsegrids L5 irbc N=2 TrustRegion", lines("test_sparsegrids.jl", 5:5)),
    ("sparsegrids L6 irbc_irr NLsolver", lines("test_sparsegrids.jl", 6:6)),
    ("sparsegrids L7 irbc_irr PATHSolver", lines("test_sparsegrids.jl", 7:7)),
    ("runtests L14-31 example1 + irf", lines("runtests.jl", 14:31)),
    ("runtests L32 example2", lines("runtests.jl", 32:32)),
    ("runtests L35 example3ss", lines("runtests.jl", 35:35)),
    ("runtests L36 example3ss_analytical", lines("runtests.jl", 36:36)),
    ("runtests L37 example3ss_partial", lines("runtests.jl", 37:37)),
    ("runtests L38 example3report", lines("runtests.jl", 38:38)),
    ("runtests L39 cgg_ramsey", lines("runtests.jl", 39:39)),
    ("runtests L42-55 example1pf + simulation", lines("runtests.jl", 42:55)),
    ("runtests L57-58 example1pf_endval", lines("runtests.jl", 57:58)),
    ("runtests L59 neoclassical1", lines("runtests.jl", 59:59)),
    ("runtests L60 neoclassical5", lines("runtests.jl", 60:60)),
    ("runtests L61-63 irbc2a", lines("runtests.jl", 61:63)),
]

summary = Tuple{String,Int,Int,Int,Int,Float64}[]
for (name, code) in units
    println("\n######## UNIT: $name")
    t0 = time()
    ts = try
        @testset "$name" begin
            include_string(Main, code, name)
        end
    catch e
        e isa Test.TestSetException || println("unexpected: ", e)
        e isa Test.TestSetException ? e : nothing
    end
    dt = time() - t0
    if ts isa Test.DefaultTestSet
        r = Test.get_test_counts(ts)
        push!(summary, (name, r.passes + r.cumulative_passes, r.fails + r.cumulative_fails,
                        r.errors + r.cumulative_errors, r.broken + r.cumulative_broken, dt))
    elseif ts isa Test.TestSetException
        push!(summary, (name, ts.pass, ts.fail, ts.error, ts.broken, dt))
    else
        push!(summary, (name, -1, -1, -1, -1, dt))
    end
    # The native-statement handler hides the real error behind "Unrecognized statement";
    # recover it for the first sparse-grid case.
    if startswith(name, "sparsegrids L4") && summary[end][4] > 0
        println("\n######## real error behind 'Unrecognized statement native' (sparsegrids L4):")
        try
            Dynare.dynare_parse_eval("(grid, ws) = sparsegridapproximation(scaleCorrExclude=[\"lambda\"], method=NewtonRaphson(), tol_ti=0.0005)", Dynare.context)
            println("no error when called directly")
        catch e
            showerror(stdout, e, catch_backtrace()); println()
        end
    end
end

println("\n######## SUMMARY (unit | pass | fail | error | broken | seconds)")
for s in summary
    println(join((s[1], s[2], s[3], s[4], s[5], round(s[6], digits=1)), " | "))
end
