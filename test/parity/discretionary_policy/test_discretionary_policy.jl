# Parity test: discretionary_policy (optimal policy under discretion, Dennis 2007) against MATLAB Dynare 7.2 (stock files):
# the rule, the moments, IRFs and simulation of stoch_simul, the welfare of evaluate_planner_objective. Cases: cases.csv;
# fixtures: fixtures.csv, info.csv, printed.txt (make_fixtures.m) and engine.csv (make_engine_fixtures.m), both through
# run_matlab.sh. What each case is for: README.md. The .mod files run through dynare() in a temporary folder.
using Dynare
using Dynare.Printf: @printf
using Test
include(joinpath(@__DIR__, "..", "preprocessor_binary.jl"))   # PP_72, pp_last_error_message

const DP_DIR = @__DIR__
const DP_TOL = 1e-9     # |Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)

dp_data_lines(file) = [l for l in eachline(joinpath(DP_DIR, file)) if !startswith(l, "# ") && !isempty(strip(l))]

const DP_CASE_LIST = [(String(f[1]), String(f[2]), String.(split(f[3]))) for f in (split(l, ',') for l in dp_data_lines("cases.csv")[2:end])]
const DP_CASES = Dict(c[1] => (modfile = c[2], defines = c[3]) for c in DP_CASE_LIST)
const DP_FX = let d = Dict{String, Dict{Tuple{String, String}, Vector{Float64}}}()
    for l in dp_data_lines("fixtures.csv")
        f = split(l, ',')
        get!(d, String(f[1]), Dict{Tuple{String, String}, Vector{Float64}}())[(String(f[2]), String(f[3]))] = parse.(Float64, f[4:end])
    end
    d
end
const DP_INFO = Dict((String(f[1]), String(f[2])) => String(f[3])
                     for f in (split(l, ','; limit = 3) for l in dp_data_lines("info.csv")))
const DP_PRINTED = let d = Dict{String, Vector{String}}(), case = ""
    for l in eachline(joinpath(DP_DIR, "printed.txt"))
        if startswith(l, "##### ")
            case = String(l[7:end])
            d[case] = String[]
        elseif !startswith(l, "# ")
            push!(d[case], l)
        end
    end
    d
end

# equal infinite values, and NaN on both sides, are a match
dp_gap(x::Real, y::Real) = isequal(x, y) || x == y ? 0.0 : (g = abs(x - y)/max(1.0, abs(y)); isnan(g) ? Inf : g)
dp_gap(x, y) = length(x) == length(y) ? maximum(dp_gap(a, b) for (a, b) in zip(x, y); init = 0.0) : Inf

# runs a case in a temporary folder; returns the context or the exception ([] when the preprocessor stops)
function dp_run(case; modfile = DP_CASES[case].modfile, defines = DP_CASES[case].defines, edit = identity)
    return mktempdir() do tmp
        write(joinpath(tmp, case * ".mod"), edit(read(joinpath(DP_DIR, modfile * ".mod"), String)))
        cd(tmp) do
            try
                redirect_stdout(() -> dynare(case * ".mod", defines..., "stoponerror"), devnull)
            catch e
                e
            end
        end
    end
end

dp_results(context) = context.results.model_results[1]

# the results of a context under the names of fixtures.csv
function dp_values(context)
    st = context.symboltable
    r = dp_results(context)
    ss = r.stoch_simul
    dr = ss.dr
    endo, exo = String.(Dynare.get_endogenous(st)), String.(Dynare.get_exogenous(st))
    v = Dict{Tuple{String, String}, Any}()
    for (i, x) in enumerate(endo)
        k = dr.inv_order_var[i]
        v[("dr_ys", x)] = dr.ys[i]
        v[("steady", x)] = r.trends.endogenous_steady_state[i]
        for (j, s) in enumerate(dr.state_var)
            v[("ghx", "$x:$(endo[s])")] = dr.ghx[k, j]
        end
        for (j, e) in enumerate(exo)
            v[("ghu", "$x:$e")] = dr.ghu[k, j]
        end
        isempty(ss.endo_simul) || (v[("endo_simul", x)] = ss.endo_simul[i, :])
    end
    for (i, p) in enumerate(String.(Dynare.get_parameter(st)))
        v[("param", p)] = context.work.params[i]
    end
    m = isempty(ss.simulated_moments.mean) ? ss.theoretical_moments : ss.simulated_moments
    for (i, x) in enumerate(m.var_list)
        v[("mean", x)] = m.mean[i]
        v[("var", x)] = m.var[i, :]
        isempty(m.variance_decomposition) || (v[("vardec", x)] = m.variance_decomposition[i, :])
        c = m.conditional_variance_decomposition
        for s in axes(c, 2)
            isempty(c) || (v[("condvardec", "$x:$s")] = c[i, s, :])
        end
        isempty(m.contemporaneous_correlation) || (v[("corr", x)] = m.contemporaneous_correlation[i, :])
        for (s, a) in enumerate(m.autocorr)
            v[("autocorr$s", x)] = a[i, :]
        end
    end
    endo_names, exo_names = Dynare.irf_names(context)
    for (e, table) in r.irfs, (j, x) in enumerate(propertynames(table))
        v[("irf", "$(endo[findfirst(==(x), endo_names)])_$(exo[findfirst(==(e), exo_names)])")] = Matrix(table)[:, j]
    end
    w = r.planner_objective_value
    v[("welfare", "unconditional")] = w.unconditional
    v[("welfare", "conditional")] = w.conditional
    return v
end

# printed lines: the text without the numbers, and the numbers
const DP_NUMBER = r"-?(\d+\.\d+|Inf|NaN)"
dp_text(lines) = [replace(rstrip(l), DP_NUMBER => "#", r"\s+" => " ") for l in lines]
dp_numbers(lines) = [parse(Float64, m.match) for l in lines for m in eachmatch(DP_NUMBER, l)]

function dp_captured(f)
    file = tempname()
    open(io -> redirect_stdout(f, io), file, "w")
    lines = readlines(file)
    rm(file)
    return lines
end

const DP_OBJECTS = ("dr_ys", "steady", "ghx", "ghu", "param", "mean", "var", "vardec", "condvardec", "corr", "autocorr", "irf", "endo_simul", "welfare")

# compares the results `v` with the MATLAB values of `ref`; `skip(object, name)` for what is checked elsewhere
function dp_compare(case, v; ref = case, skip = (o, n) -> false)
    fx = DP_FX[ref]
    gaps = Dict{String, Float64}()
    for ((object, name), y) in fx
        startswith(object, "exo_") && continue
        skip(object, name) && continue
        # oo_.irfs keeps what an earlier command left there: only the variables of the last one
        object == "irf" && !any(x -> startswith(name, x * "_"), split(DP_INFO[(ref, "var_list")])) && continue
        @test haskey(v, (object, name))
        o = startswith(object, "autocorr") ? "autocorr" : object
        @test o in DP_OBJECTS
        gaps[o] = max(get(gaps, o, 0.0), dp_gap(get(v, (object, name), NaN), y))
    end
    worst = argmax(gaps)
    @printf("  %-28s %d objects, largest gap %.2e (%s)\n", case, length(gaps), gaps[worst], worst)
    for o in DP_OBJECTS
        haskey(gaps, o) || continue
        gaps[o] <= DP_TOL || println("    $case: $o, gap $(gaps[o])")
        if case == "dennis_twice_irf" && o == "irf"
            # MATLAB's options_.irf of the first command (10) holds for the second; in Dynare.jl the options of stoch_simul
            # don't, so it computes the default 40 periods
            @test_broken gaps[o] <= DP_TOL
            continue
        end
        @test gaps[o] <= DP_TOL
    end
    return gaps
end

function dp_check(case; ref = case, skip = (o, n) -> false)
    @testset "$case" begin
        context = dp_run(case)
        @test context isa Dynare.Context
        if !(context isa Dynare.Context)
            println("  $case: ", context isa Exception ? first(sprint(showerror, context), 300) : pp_last_error_message())
            return
        end
        endo = Dynare.get_endogenous(context.symboltable)
        state = context.workspaces[:discretionary_policy]
        if ref == case
            @test state.eq_nbr == parse(Int, DP_INFO[(case, "eq_nbr")])
            @test length(endo) == parse(Int, DP_INFO[(case, "endo_nbr")])
            @test join(endo[state.instruments], ' ') == DP_INFO[(case, "instruments")]
        end
        ss = dp_results(context).stoch_simul
        if haskey(DP_FX[ref], ("exo_simul", Dynare.get_exogenous(context.symboltable)[1]))
            # the command again, from the start and with MATLAB's draws
            draws = reduce(hcat, [DP_FX[ref][("exo_simul", x)] for x in Dynare.get_exogenous(context.symboltable)])
            state.H = zeros(0, 0)
            options = Dict{String, Any}("instruments" => ["i"], "irf" => 0, "periods" => size(draws, 1), "drop" => 20, "nograph" => true)
            redirect_stdout(devnull) do
                Dynare.discretionary_policy!(context, Dict{String, Any}("options" => options); exo_simul = draws)
            end
        end
        dp_compare(case, dp_values(context); ref = ref, skip = skip)
        @test ss.order == 1 && ss.dr.order == 1
        if ref == case && haskey(DP_PRINTED, case)
            context.workspaces[:noprint] = false
            printed = dp_captured(() -> Dynare.evaluate_planner_objective!(context, Dict{String, Any}()))
            @test dp_text(printed) == dp_text(DP_PRINTED[case])
            # 8 decimals are printed
            @test dp_gap(dp_numbers(printed), dp_numbers(DP_PRINTED[case])) <= 2e-8
        end
    end
end

# where MATLAB gives another rule, or stops, and Dynare.jl gives the intended one (README.md, "Differences from MATLAB"):
# case => the case whose MATLAB values it must give
const DP_JULIA_ONLY = Dict("one_eq_lag1_second" => "one_eq_lag1_extra", "one_eq_lag2_second" => "one_eq_lag2_extra",
                           "one_eq_lag12" => "one_eq_lag12_extra", "nonlinear_evaluate" => "nonlinear_order1_evaluate")
# an option that Dynare 7.2 added: DynarePreprocessor_jll's binary rejects it
const DP_NEW_OPTIONS = PP_72 ? () : ("gali3_nonlinear_latex",)
# plain_13 of engine.csv: the iterations neither converge nor diverge, and the rounding differences between the programs grow from
# 1e-16 to 1e-2 in about 2000 iterations; MATLAB meets a NaN at iteration 2164 (info 63), Dynare.jl reaches maxit = 3000 (info 61)
const DP_CHAOTIC = ("plain_13",)
dp_clean(s) = replace(s, r"[\s,]+" => " ", "meeds" => "needs")

@testset verbose = true "discretionary_policy (MATLAB Dynare 7.2)" begin
    @testset "the solver on random problems" begin
        engine = Dict{String, Dict{String, Any}}()
        for l in dp_data_lines("engine.csv")
            f = split(l, ',')
            d = get!(engine, String(f[1]), Dict{String, Any}())
            d[String(f[2])] = f[2] == "message" ? String(f[3]) : reshape(parse.(Float64, f[5:end]), parse(Int, f[3]), parse(Int, f[4]))
        end
        @test length(engine) == 98
        codes = Dict{Int, Int}()
        for kind in unique(first.(split.(keys(engine), '_')))
            worst = 0.0
            @testset "$kind" begin
                for (case, d) in engine
                    startswith(case, kind * "_") || continue
                    H, G, info = Dynare.discretionary_policy_engine(d["AAlag"], d["AA0"], d["AAlead"], d["BB"], d["bigw"],
                        Int.(vec(d["instr_id"])), only(d["beta"]), Int(only(d["maxit"])), only(d["tol"]), only(d["qz_criterium"]), d["H00"])
                    # MATLAB stops without a code when both Sylvester solvers fail (pydynare's #320)
                    expected = haskey(d, "message") ? 2 : Int(d["retcode"][1])
                    haskey(d, "message") && @test occursin("Output argument \"H\"", d["message"])
                    if case in DP_CHAOTIC
                        # both programs fail, at another iteration
                        @test info != 0
                        @test_broken info == expected
                        continue
                    end
                    @test info == expected
                    codes[info] = get(codes, info, 0) + 1
                    if expected == 0 && info == 0
                        g = max(dp_gap(H, d["H"]), dp_gap(G, d["G"]))
                        worst = max(worst, g)
                        g <= DP_TOL || println("    $case: gap $g")
                        @test g <= DP_TOL
                    end
                end
            end
            @printf("  engine, %-12s largest gap %.2e\n", kind, worst)
        end
        println("  engine: info => number of problems ", sort!(collect(codes)))
        @test Set(keys(codes)) == Set([0, 2, 61, 63])
    end
    @testset "the command" begin
        for (case, _, _) in DP_CASE_LIST
            (DP_INFO[(case, "failed")] == "1" || haskey(DP_JULIA_ONLY, case) || case in DP_NEW_OPTIONS) && continue
            dp_check(case)
        end
        for case in DP_NEW_OPTIONS
            @test !(dp_run(case) isa Dynare.Context)
            @test occursin("PLANNER_DISCOUNT_LATEX_NAME", pp_last_error_message())
        end
    end
    @testset "MATLAB stops" begin
        for (case, _, _) in DP_CASE_LIST
            (DP_INFO[(case, "failed")] == "0" || haskey(DP_JULIA_ONLY, case)) && continue
            @testset "$case" begin
                e = dp_run(case)
                message = DP_INFO[(case, "message")]
                if message == "Dynare: preprocessing failed"
                    @test !(e isa Dynare.Context)
                    println("  ", rpad(case, 28), " ", first(replace(pp_last_error_message(), r"\s+" => " "), 200))
                    @test !isempty(pp_last_error_message())
                else
                    println("  ", rpad(case, 28), " ", e isa Exception ? first(sprint(showerror, e), 120) : "no error")
                    @test e isa Exception
                    text = e isa Dynare.DynareSteadyStateError ? e.message : e isa ErrorException ? e.msg : ""
                    if case == "dennis_check"
                        # an index out of bounds in MATLAB
                        @test text == "check: not supported by Dynare.jl in a model with discretionary_policy"
                    elseif case == "nonlinear_stoch_simul"
                        # MATLAB solves at order 1 and stops in the display of the rule at order 2
                        @test text == "discretionary_policy: only linear-quadratic problems can be solved"
                    elseif case == "dennis_infinite_weight"
                        # an output argument that isn't set in MATLAB
                        @test startswith(text, "Discretionary policy: the Sylvester equation")
                    else
                        @test startswith(dp_clean(text), dp_clean(message))
                    end
                end
            end
        end
    end
    @testset "MATLAB gives another rule or stops, Dynare.jl gives the intended values" begin
        for (case, ref) in sort!(collect(DP_JULIA_ONLY))
            # the variable v of the second equation, which changes nothing, is in the MATLAB reference only
            extra(o, n) = endswith(ref, "extra") && (n == "v" || startswith(n, "v:") || startswith(n, "v_") || endswith(n, ":v") ||
                                                     o in ("var", "corr") || startswith(o, "autocorr"))
            dp_check(case; ref = ref, skip = extra)
        end
        for case in ("one_eq_lag1_second", "one_eq_lag2_second", "one_eq_lag12")
            # MATLAB's rule is another one
            a, b = DP_FX[case], DP_FX[DP_JULIA_ONLY[case]]
            @test maximum(dp_gap(a[k], b[k]) for k in keys(a) if k[1] == "ghu") > 1e-3
        end
        @test DP_INFO[("nonlinear_evaluate", "message")] == "Unrecognized field name \"ghxx\"."
    end
    @testset "options and errors" begin
        context = dp_run("dennis")
        field(options...; kw...) = Dict{String, Any}("options" => Dict{String, Any}("instruments" => ["i"], "nograph" => true, "irf" => 0, options...))
        command(options...) = redirect_stdout(() -> Dynare.discretionary_policy!(context, field(options...)), devnull)
        @test_throws "is unknown" command("no_such_option" => 1)
        # the messages of discretionary_policy_initialization.m that the preprocessor's checks hide
        message(e) = dp_clean(e.msg)
        for (kind, options) in ("loglinear" => ("loglinear" => true,), "unknown_instrument" => ("instruments" => ["nope"],))
            e = try command(options...) catch e; e end
            @test e isa ErrorException && message(e) == DP_INFO[("initialization", kind)]
        end
        # MATLAB's own test of the order can't fail (pydynare's #322): it solves at order 1. The preprocessor stops before.
        @test DP_INFO[("initialization", "order2_gap")] == "0"
        @test_throws "order > 1 is not yet implemented" command("order" => 2)
        @test_throws "nonstationary" command("nonstationary" => true)
        # discretionary_tol and maxit hold for the next calls, as the last solution
        state = context.workspaces[:discretionary_policy]
        H = copy(state.H)
        command("discretionary_tol" => 1e-5, "dp.maxit" => 200)
        @test state.tol == 1e-5 && state.maxit == 200
        command()
        @test state.tol == 1e-5 && state.maxit == 200
        @test state.H != H && dp_gap(state.H, H) < 1e-5
        # noprint
        @test !isempty(dp_captured(() -> Dynare.discretionary_policy!(context, field())))
        @test isempty(dp_captured(() -> Dynare.discretionary_policy!(context, field("noprint" => true))))
        # the other solvers of the first-order solution stop
        @test_throws "not supported by Dynare.jl in a model with discretionary_policy" Dynare.compute_stoch_simul!(context,
            Dynare.DynamicWs(context), Dynare.ComputeStochSimulWs(context), context.work.params, Dynare.StochSimulOptions())
        # stoch_simul before the command: MATLAB has no instruments yet (no field instr_id)
        early(s) = replace(s, "@#if RESID\n" => "stoch_simul(order = 1, irf = 0);\n@#if RESID\n")
        e = dp_run("early"; modfile = "dennis", defines = String[], edit = early)
        @test e isa ErrorException && occursin("must come after that command", e.msg)
        # deterministic exogenous variables
        det(s) = replace(s, "varexo g u e;" => "varexo g u e;\nvarexo_det d;", "+kappa*y+u\n" => "+kappa*y+u+d\n")
        e = dp_run("det"; modfile = "dennis", defines = String[], edit = det)
        @test e isa ErrorException && occursin("varexo_det is not supported", e.msg)
        # estimation
        est(s) = s * "varobs y;\nestimated_params;\nkappa, normal_pdf, 0.3, 0.1;\nend;\nestimation(datafile = nofile);\n"
        e = dp_run("estim"; modfile = "dennis", defines = String[], edit = est)
        @test e isa ErrorException && occursin("estimation: not supported by Dynare.jl in a model with discretionary_policy", e.msg)
        # steady: neither the start values nor zero solve the model with a nonzero shock
        shock(s) = replace(s, "y = 0.1;\n" => "u = 0.5;\n")
        e = dp_run("steady_shock"; modfile = "dennis", defines = ["-DSTEADY=2"], edit = shock)
        @test e isa ErrorException && occursin("fewer equations than variables", e.msg)
        # resid prints one line per equation
        lines = dp_captured(() -> Dynare.resid!(dp_run("dennis")))
        @test count(startswith("Equation number"), lines) == 4
    end
end
