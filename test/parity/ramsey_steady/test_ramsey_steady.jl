# Parity test: the steady state of models with ramsey_model (declared and auxiliary variables, Lagrange multipliers)
# and their first-order decision rules, against MATLAB Dynare 7.2 (stock files). Cases: cases.csv; fixtures:
# fixtures.csv and info.csv, written by make_fixtures.m (run_matlab.sh). What each case is for: README.md.
# The .mod files run through dynare() in a temporary folder.
using Dynare
using Dynare.Printf: @printf
using Test

const RS_DIR = @__DIR__
const RS_TOL = 1e-9     # |Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)

rs_data_lines(file) = [l for l in eachline(joinpath(RS_DIR, file)) if !startswith(l, "#") && !isempty(strip(l))]

const RS_CASES = Dict(String(f[1]) => (modfile = String(f[2]), defines = String.(split(f[3])))
                      for f in (split(l, ',') for l in rs_data_lines("cases.csv")[2:end]))
const RS_FX = Dict((String(f[1]), String(f[2]), String(f[3])) => parse.(Float64, f[4:end])
                   for f in (split(l, ',') for l in rs_data_lines("fixtures.csv")))
const RS_INFO = Dict((String(f[1]), String(f[2])) => String(f[3])
                     for f in (split(l, ','; limit = 3) for l in rs_data_lines("info.csv")))

rs_names(case, object) = sort!([k[3] for k in keys(RS_FX) if k[1] == case && k[2] == object])
rs_gap(a, b) = length(a) == length(b) ? maximum(abs(x - y) / max(1.0, abs(y)) for (x, y) in zip(a, b); init = 0.0) : Inf

# runs a case in a temporary folder; returns the context or the exception
function rs_run(case)
    c = RS_CASES[case]
    return cd(mktempdir()) do
        cp(joinpath(RS_DIR, c.modfile * ".mod"), case * ".mod")
        try
            dynare(case * ".mod", c.defines..., "stoponerror")
        catch e
            e
        end
    end
end

# the largest gap of the steady state (`object`: steady_state after steady, dr_ys after stoch_simul) with the
# fixtures of `ref`, which must be about the same variables
function rs_steady_state_gap(context, ref, object)
    st = context.symboltable
    ys = context.results.model_results[1].trends.endogenous_steady_state
    names = rs_names(ref, object)
    @test length(names) == length(ys) == parse(Int, split(RS_INFO[(ref, "sizes")])[4])
    gaps = [rs_gap(ys[st[v].orderintype], RS_FX[(ref, object, v)][1]) for v in names]
    return maximum(gaps), names[argmax(gaps)]
end

# solve_algo = 0 is MATLAB's fsolve (Optimization Toolbox), for which Dynare.jl runs trust_region.m: the solution is
# the same but the last iterate is not (gap 5.4e-9 on the M4)
const RS_BROKEN = ("opt_algo0",)

function rs_check(case; ref = case)
    @testset "$case" begin
        context = rs_run(case)
        @test context isa Dynare.Context
        if !(context isa Dynare.Context)
            println("  $case: ", first(sprint(showerror, context), 300))
        else
            st = context.symboltable
            simul = !isempty(rs_names(ref, "dr_ys"))
            object = simul ? "dr_ys" : "steady_state"
            gap, worst = rs_steady_state_gap(context, ref, object)
            pgap = maximum(rs_gap(context.work.params[st[v].orderintype], RS_FX[(ref, "param", v)][1]) for v in rs_names(ref, "param"))
            @printf("  %-28s %-12s gap %.2e (%s), parameters %.2e", case, object, gap, worst, pgap)
            broken = case in RS_BROKEN
            @test gap <= RS_TOL broken = broken
            @test pgap <= RS_TOL
            if simul
                lre = context.results.model_results[1].linearrationalexpectations
                m = context.models[1]
                states = split(RS_INFO[(ref, "states")])
                @test length(states) == length(m.i_bkwrd_b)
                cols = [findfirst(==(st[String(s)].orderintype), m.i_bkwrd_b) for s in states]
                rows = [(v, st[v].orderintype) for v in rs_names(ref, "ghx")]
                gx = maximum(rs_gap(lre.g1_1[i, cols], RS_FX[(ref, "ghx", v)]) for (v, i) in rows)
                gu = maximum(rs_gap(lre.g1_2[i, :], RS_FX[(ref, "ghu", v)]) for (v, i) in rows)
                @printf(", ghx %.2e, ghu %.2e", gx, gu)
                @test gx <= RS_TOL broken = broken
                @test gu <= RS_TOL broken = broken
            end
            println()
        end
    end
end

# MATLAB fails: so does Dynare.jl, with MATLAB's info code and the beginning of its message
function rs_check_failure(case)
    @testset "$case" begin
        @test RS_INFO[(case, "failed")] == "1"
        e = rs_run(case)
        println("  ", rpad(case, 28), " ", e isa Exception ? first(sprint(showerror, e), 110) : "no error")
        @test e isa Exception
        code = RS_INFO[(case, "info")]
        if code == "NaN"
            # an error of a routine, not an info code
            @test e isa ErrorException
        else
            @test e isa Dynare.DynareSteadyStateError
            if e isa Dynare.DynareSteadyStateError
                @test string(e.info) == code
                # the fixture's message has spaces for commas
                @test startswith(replace(RS_INFO[(case, "message")], r"\s+" => " "),
                                 first(replace(e.message, r"[\s,]+" => " "), 50))
            end
        end
    end
end

const RS_FAILING = sort!([k[1] for (k, v) in RS_INFO if k[2] == "failed" && v == "1"])
# where Dynare.jl gives a steady state and MATLAB stops (README.md, "Differences from MATLAB"): case => the case
# of the same model whose MATLAB steady state it must be
const RS_JULIA_ONLY = Dict("fail_partial_block_1" => "nk_complete_block",
                           "fail_partial_block_3" => "nk_complete_block",
                           "fail_growth2_order" => "opt_growth2_tight",
                           "fail_growth2_order_initval" => "opt_growth2_initval_tight")

@testset verbose = true "Ramsey steady state (MATLAB Dynare 7.2)" begin
    @testset "steady state and decision rules" begin
        for case in sort!(collect(keys(RS_CASES)))
            RS_INFO[(case, "failed")] == "0" && rs_check(case)
        end
    end
    @testset "failures" begin
        for case in RS_FAILING
            haskey(RS_JULIA_ONLY, case) || rs_check_failure(case)
        end
    end
    @testset "MATLAB stops, Dynare.jl solves" begin
        for (case, ref) in sort!(collect(RS_JULIA_ONLY))
            @test RS_INFO[(case, "failed")] == "1"
            rs_check(case; ref = ref)
        end
    end
    @testset "unknown instruments option" begin
        field = Dict{String,Any}("options" => Dict{String,Any}("no_such_option" => 1))
        @test_throws ErrorException Dynare.ramsey_model!(rs_run("cgg"), field)
    end
end
