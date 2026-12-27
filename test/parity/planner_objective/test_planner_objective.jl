# Parity test: evaluate_planner_objective (orders 1 and 2, linear-quadratic, perfect foresight) and ramsey_policy, against
# MATLAB Dynare 7.2 (stock files). Cases: cases.csv; fixtures: fixtures.csv, info.csv, printed.txt, written by
# make_fixtures.m (run_matlab.sh). What each case is for: README.md. The .mod files run through dynare() in a temporary
# folder.
using Dynare
using Dynare.Printf: @printf
using Test
include(joinpath(@__DIR__, "..", "preprocessor_binary.jl"))   # PP_72

const PO_DIR = @__DIR__
const PO_TOL = 1e-9     # |Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)

po_data_lines(file) = [l for l in eachline(joinpath(PO_DIR, file)) if !startswith(l, "# ") && !isempty(strip(l))]

const PO_CASE_LIST = [(String(f[1]), String(f[2]), String.(split(f[3]))) for f in (split(l, ',') for l in po_data_lines("cases.csv")[2:end])]
const PO_CASES = Dict(c[1] => (modfile = c[2], defines = c[3]) for c in PO_CASE_LIST)
const PO_FX = Dict((String(f[1]), String(f[2]), String(f[3])) => parse.(Float64, f[4:end])
                   for f in (split(l, ',') for l in po_data_lines("fixtures.csv")))
const PO_INFO = Dict((String(f[1]), String(f[2])) => String(f[3])
                     for f in (split(l, ','; limit = 3) for l in po_data_lines("info.csv")))
const PO_PRINTED = let d = Dict{String, Vector{String}}(), case = ""
    for l in eachline(joinpath(PO_DIR, "printed.txt"))
        if startswith(l, "##### ")
            case = String(l[7:end])
            d[case] = String[]
        elseif !startswith(l, "# ")
            push!(d[case], l)
        end
    end
    d
end

po_names(case, object) = sort!([k[3] for k in keys(PO_FX) if k[1] == case && k[2] == object])
# equal infinite values, and NaN on both sides, are a match
po_gap(x::Real, y::Real) = isequal(x, y) || x == y ? 0.0 : (g = abs(x - y)/max(1.0, abs(y)); isnan(g) ? Inf : g)
po_gap(x, y) = length(x) == length(y) ? maximum(po_gap(a, b) for (a, b) in zip(x, y); init = 0.0) : Inf

# runs a case in a temporary folder; returns the context or the exception, and what it prints
function po_run(case; modfile = PO_CASES[case].modfile, defines = PO_CASES[case].defines, edit = identity)
    return mktempdir() do tmp
        write(joinpath(tmp, case * ".mod"), edit(read(joinpath(PO_DIR, modfile * ".mod"), String)))
        cd(tmp) do
            try
                redirect_stdout(() -> dynare(case * ".mod", defines..., "stoponerror"), devnull)
            catch e
                e
            end
        end
    end
end

po_results(context) = context.results.model_results[1]
function po_welfare(v)
    w = v.conditional
    w isa NamedTuple || return Dict("unconditional" => v.unconditional, "conditional" => w)
    return Dict("unconditional" => v.unconditional,
                "conditional.steady_initial_multiplier" => w.steady_initial_multiplier,
                "conditional.zero_initial_multiplier" => w.zero_initial_multiplier)
end

# the largest gap of the welfare values `v` with the fixtures of `ref`
function po_welfare_gap(v, ref; fields = po_names(ref, "welfare"))
    w = po_welfare(v)
    @test sort!(collect(keys(w))) == po_names(ref, "welfare")
    return maximum(po_gap(get(w, k, NaN), PO_FX[(ref, "welfare", k)][1]) for k in fields)
end

# printed lines: the text without the numbers, and the numbers
const PO_NUMBER = r"-?(\d+\.\d+|Inf|NaN)"
po_text(lines) = [replace(rstrip(l), PO_NUMBER => "#", r"\s+" => " ") for l in lines]
po_numbers(lines) = [parse(Float64, m.match) for l in lines for m in eachmatch(PO_NUMBER, l)]

# calls the command again on the context and returns the lines it prints
function po_printed(context)
    file = tempname()
    open(io -> redirect_stdout(() -> Dynare.evaluate_planner_objective!(context, Dict{String, Any}()), io), file, "w")
    lines = readlines(file)
    rm(file)
    return lines
end

# cases with a random draw in MATLAB (the first shocks of the simulation enter the conditional welfare): they are given to
# Dynare.jl
const PO_DRAWS = ("ex_periods_o1", "ex_periods_o2", "osr_o1")
function po_check(case; ref = case)
    @testset "$case" begin
        context = po_run(case)
        @test context isa Dynare.Context
        if !(context isa Dynare.Context)
            println("  $case: ", first(sprint(showerror, context), 300))
            return
        end
        st = context.symboltable
        r = po_results(context)
        if case in PO_DRAWS
            ss = r.stoch_simul
            ss.exo_simul[1, :] .= [PO_FX[(ref, "exo_first", x)][1] for x in Dynare.get_exogenous(st)]
            # the value stored by the command is not touched by the function
            r.planner_objective_value = Dynare.evaluate_planner_objective(context)
        end
        fields = po_names(ref, "welfare")
        if case in PO_THRESHOLD
            fields = filter(!=("unconditional"), fields)
            # a genuine discrepancy (CLAUDE.md section 5), recorded in PORTING_STATUS.md
            u = po_welfare_gap(r.planner_objective_value, ref; fields = ["unconditional"])
            println("  $case: unconditional welfare, gap $u")
            if case in PO_THRESHOLD_AS_MATLAB
                @test u <= PO_TOL
            else
                @test_broken u <= PO_TOL
            end
        end
        gap = po_welfare_gap(r.planner_objective_value, ref; fields)
        params = [context.work.params[st[v].orderintype] for v in po_names(ref, "param")]
        pgap = po_gap(params, [PO_FX[(ref, "param", v)][1] for v in po_names(ref, "param")])
        @test pgap <= PO_TOL
        ygap = 0.0
        ogap = 0.0
        if !isempty(po_names(ref, "dr_ys"))
            dr = r.stoch_simul.dr
            ygap = maximum(po_gap(dr.ys[st[v].orderintype], PO_FX[(ref, "dr_ys", v)][1]) for v in po_names(ref, "dr_ys"))
            @test ygap <= PO_TOL
            # the objective and its derivatives at MATLAB's steady state
            ys = zeros(length(dr.ys))
            for v in po_names(ref, "dr_ys")
                ys[st[v].orderintype] = PO_FX[(ref, "dr_ys", v)][1]
            end
            order = parse(Int, PO_INFO[(ref, "order")])
            @test r.stoch_simul.options_order == order
            U, Uy, Uyy = Dynare.planner_objective_derivatives(Dynare.planner_objective(context), ys, context.work.params, order)
            n = length(ys)
            g1 = zeros(1, n)
            for v in po_names(ref, "objective_g1")
                g1[1, st[v].orderintype] = PO_FX[(ref, "objective_g1", v)][1]
            end
            ogap = max(po_gap(U, PO_FX[(ref, "objective", "U")][1]), po_gap(Uy, g1))
            if order == 2
                g2 = zeros(1, n*n)
                for p in po_names(ref, "objective_g2")
                    i, j = (st[String(v)].orderintype for v in split(p, ':'))
                    g2[1, (i-1)*n+j] = g2[1, (j-1)*n+i] = PO_FX[(ref, "objective_g2", p)][1]
                end
                ogap = max(ogap, po_gap(Uyy, g2))
            end
            @test ogap <= PO_TOL
        else
            # perfect foresight: the path, and the recursion on MATLAB's own path
            sim = Dynare.deterministic_simulation(context)
            path = zeros(size(sim.endo_simul))
            for v in po_names(ref, "endo_simul")
                path[st[v].orderintype, :] .= PO_FX[(ref, "endo_simul", v)]
            end
            ygap = po_gap(sim.endo_simul, path)
            sim.endo_simul .= path
            ogap = po_welfare_gap(Dynare.evaluate_planner_objective(context), ref)
            @test ogap <= PO_TOL
        end
        @printf("  %-26s welfare %.2e, steady state or path %.2e, objective or recursion %.2e\n", case, gap, ygap, ogap)
        @test gap <= PO_TOL
        if ref == case && !(case in PO_THRESHOLD)
            printed = po_printed(context)
            @test po_text(printed) == po_text(PO_PRINTED[case])
            # 8 decimals are printed
            @test po_gap(po_numbers(printed), po_numbers(PO_PRINTED[case])) <= 2e-8
        end
    end
end

# where Dynare.jl gives the intended value and MATLAB another one, or stops (README.md, "Differences from MATLAB"):
# case => the case of the same model whose MATLAB values it must give
const PO_JULIA_ONLY = Dict("two_det_range_wrong" => "two_det_range_right", "two_det_range_stop" => "two_det_range_ok",
                           "lq_quartic_o2" => "lq_quartic_nonlinear_o2")
# models without any lead or lag: Dynare.jl can't build their Model (assemble_lead_lag_incidence_0 doesn't exist), whatever
# the command
const PO_NOT_SUPPORTED = ("no_state_lq_o1", "no_state_lq_o2", "no_state_o1", "no_state_o2")
# the unconditional welfare depends on which variables count as nonstationary (their NaN moments are replaced by 1e7), and
# here the test of th_autocovariances.m, abs(ghx*u) < 1e-11, is decided by rounding: at gali64_lq_1 the largest of the
# numbers that should be 0 is 5e-12 in MATLAB (nothing nonstationary) and 1.02e-11 in Dynare.jl on the M4 (README.md)
# ex_qz_edge_o2: the root 0.95 is the limit 2 - qz_criterium itself
const PO_THRESHOLD = ("gali64_lq_1", "gali64_lq_3", "ex_qz_edge_o2")
# where the rounding falls as in MATLAB: ex_qz_edge_o2 on the Mac Pro (x86_64) under Julia 1.13 (measured 2026-12-27: gap 0
# there; 3.8e7 on the M4 under Julia 1.12 and on the Mac Pro under Julia 1.10). The two Gali cases miss everywhere, by
# 5.9e-9 to 1837 (the value is ill conditioned even when no variable changes side).
const PO_THRESHOLD_AS_MATLAB = Sys.ARCH == :x86_64 && VERSION >= v"1.11" ? ("ex_qz_edge_o2",) : ()

@testset verbose = true "evaluate_planner_objective and ramsey_policy (MATLAB Dynare 7.2)" begin
    @testset "welfare values" begin
        for (case, _, _) in PO_CASE_LIST
            (PO_INFO[(case, "failed")] == "1" || haskey(PO_JULIA_ONLY, case) || case in PO_NOT_SUPPORTED) && continue
            po_check(case)
        end
    end
    @testset "MATLAB stops" begin
        for (case, _, _) in PO_CASE_LIST
            (PO_INFO[(case, "failed")] == "0" || haskey(PO_JULIA_ONLY, case) || case in PO_NOT_SUPPORTED) && continue
            @testset "$case" begin
                e = po_run(case)
                println("  ", rpad(case, 26), " ", e isa Exception ? first(sprint(showerror, e), 120) : "no error")
                @test e isa Exception
                if e isa Dynare.DynareSteadyStateError
                    clean(s) = first(replace(s, r"[\s,]+" => " "), 50)
                    @test startswith(clean(PO_INFO[(case, "message")]), clean(e.message))
                end
            end
        end
    end
    @testset "MATLAB takes another shock or stops, Dynare.jl gives the intended value" begin
        for (case, ref) in sort!(collect(PO_JULIA_ONLY))
            po_check(case; ref = ref)
        end
        # MATLAB's value is another one
        k = "conditional.steady_initial_multiplier"
        @test po_gap(PO_FX[("two_det_range_wrong", "welfare", k)], PO_FX[("two_det_range_right", "welfare", k)]) > 1e-3
        @test PO_INFO[("two_det_range_stop", "failed")] == PO_INFO[("lq_quartic_o2", "failed")] == "1"
    end
    @testset "models without lead or lag" begin
        for case in PO_NOT_SUPPORTED
            e = po_run(case)
            if PO_INFO[(case, "failed")] == "0"
                @test_broken e isa Dynare.Context
            else
                # MATLAB's error is about order 2
                @test_broken e isa ErrorException
            end
        end
    end
    @testset "ramsey_policy is the three commands" begin
        warnings, policy = Test.collect_test_logs(() -> po_run("policy_block_o2"))
        @test any(l -> occursin("'ramsey_policy' statement is deprecated", string(l.message)), warnings)
        three = po_run("ex_block_o2")
        a = po_results(policy)
        # without the steady command, whose solution the other file starts from
        @test po_gap(a.planner_objective_value.unconditional, po_results(three).planner_objective_value.unconditional) <= PO_TOL
        @test a.stoch_simul.theoretical_moments.var_list == ["c", "n"]
        @test policy.modfileinfo.ramsey_instruments == ["r"]
        bad(options) = Dynare.ramsey_policy!(policy, Dict{String, Any}("options" => options))
        @test_throws "no_such_option" bad(Dict{String, Any}("order" => 1, "no_such_option" => 1))
    end
    @testset "order 3" begin
        e = po_run("order3"; modfile = "ramsey_ex", defines = ["-DBLOCK=1", "-DORDER=3"])
        @test e isa ErrorException && occursin("order = 3 is not supported by Dynare.jl yet", e.msg)
        # whatever stoch_simul supports
        context = po_run("ex_block_o2")
        po_results(context).stoch_simul.options_order = 4
        @test_throws "order = 4 is not supported" Dynare.evaluate_planner_objective(context)
    end
    @testset "options, noprint, errors" begin
        context = po_run("ex_block_o2")
        evaluate(options) = Dynare.evaluate_planner_objective!(context, Dict{String, Any}("options" => options))
        @test_throws "option no_such_option is not supported" evaluate(Dict{String, Any}("no_such_option" => 1))
        context.workspaces[:noprint] = true
        @test isempty(po_printed(context))
        delete!(context.workspaces, :stoch_simul_state)
        @test_throws "requires decision rules" Dynare.evaluate_planner_objective(context)
        delete!(context.workspaces, :planner_objective)
        @test_throws "there is no planner_objective" Dynare.evaluate_planner_objective(context)
        # before a stoch_simul: MATLAB's error
        early(s) = replace(s, "steady;\n@#if OPTS == 0" => "steady;\nevaluate_planner_objective;\n@#if OPTS == 0")
        e = po_run("early"; modfile = "ramsey_ex", defines = ["-DBLOCK=1"], edit = early)
        @test e isa ErrorException && occursin("requires decision rules", e.msg)
    end
    @testset "the objective's expressions" begin
        st = Dynare.SymbolTable("pi" => Dynare.DynareSymbol("pi", "pi", Dynare.Endogenous, 1),
                                "c" => Dynare.DynareSymbol("c", "c", Dynare.Endogenous, 2),
                                "a" => Dynare.DynareSymbol("a", "a", Dynare.Parameter, 1))
        # U = a*pi^2*c + normcdf(c, 0, 1), with a temporary term at each order, in the formats of the two preprocessors
        json(g1, g2) = Dict{String, Any}(
            "temporary_terms_" => Any[Dict("temporary_term" => "T1", "value" => "pi^2")],
            "temporary_terms_jacobian" => Any[Dict("temporary_term" => "T2", "value" => "2*pi")],
            "temporary_terms_hessian" => Any[Dict("temporary_term" => "T3", "value" => "a*T2")],
            "external_functions_temporary_terms_" => Any[],
            "residuals" => Any[Dict("residual" => Dict("lhs" => "a*T1*c+normcdf(c,0,1)", "rhs" => "0"))],
            "jacobian" => Dict("entries" => g1), "hessian" => Dict("entries" => g2))
        pdf = "exp((-(c*c))/2)/2.506628274631"
        new = json(Any[Dict("indices" => [1, 1], "val" => "a*c*T2"), Dict("indices" => [1, 2], "val" => "a*T1+$pdf")],
                   Any[Dict("indices" => [1, 1, 1], "val" => "2*a*c"), Dict("indices" => [1, 1, 2], "val" => "T3"),
                       Dict("indices" => [1, 2, 2], "val" => "(-c)*$pdf")])
        pinned = json(Any[Dict("row" => 1, "col" => 1, "val" => "a*c*T2"), Dict("row" => 1, "col" => 2, "val" => "a*T1+$pdf")],
                      Any[Dict("row" => 1, "col" => [1], "val" => "2*a*c"), Dict("row" => 1, "col" => [2, 3], "val" => "T3"),
                          Dict("row" => 1, "col" => [4], "val" => "(-c)*$pdf")])
        y, a = [0.3, 0.7], 1.7
        f(y) = a*y[1]^2*y[2] + Dynare.normcdf(y[2])
        h = 1e-4
        e(i) = [Float64(i == 1), Float64(i == 2)]
        d1 = [(f(y + h*e(i)) - f(y - h*e(i)))/(2h) for i in 1:2]
        d2 = [(f(y + h*(e(i)+e(j))) - f(y + h*(e(i)-e(j))) - f(y - h*(e(i)-e(j))) + f(y - h*(e(i)+e(j))))/(4h^2) for j in 1:2, i in 1:2]
        for j in (new, pinned)
            U, Uy, Uyy = Dynare.planner_objective_derivatives(Dynare.read_planner_objective(j, st, 2), y, [a], 2)
            @test U ≈ f(y)
            @test vec(Uy) ≈ d1 atol = 1e-7
            @test reshape(Uyy, 2, 2) ≈ d2 atol = 1e-6
        end
        # second derivatives that the preprocessor left out (the 7.2 binary, for a model solved at order 1)
        o = Dynare.read_planner_objective(json(new["jacobian"]["entries"], Any[]), st, 2)
        @test Dynare.planner_objective_derivatives(o, y, [a], 1)[1] ≈ f(y)
        @test_throws "needs the second derivatives" Dynare.planner_objective_derivatives(o, y, [a], 2)
        # a linear objective has none
        linear = json(Any[Dict("indices" => [1, 1], "val" => "a")], Any[])
        @test iszero(Dynare.planner_objective_derivatives(Dynare.read_planner_objective(linear, st, 2), y, [a], 2)[3])
        @test_throws "neither an endogenous variable nor a parameter" Dynare.objective_expression("zz", st, Dict{Symbol, Int}())
        @test_throws "the function gammafn is not supported" Dynare.objective_expression("gammafn(c)", st, Dict{Symbol, Int}())
    end
end
