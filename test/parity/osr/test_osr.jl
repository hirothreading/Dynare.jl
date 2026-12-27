# Parity test: osr (optimal simple rules) with optim_weights and with a planner_objective, osr_params, osr_params_bounds,
# against MATLAB Dynare 7.2 (stock files). Cases: cases.txt; fixtures: fixtures.csv, traces.csv, points.csv, info.csv
# (make_fixtures.m, run by run_matlab.sh). What is compared, and why some searches can't agree to 1e-9: README.md.
# The .mod files run through dynare() in a temporary folder.
using Dynare
using Dynare.Printf: @printf
using LinearAlgebra
using Test
include(joinpath(@__DIR__, "..", "preprocessor_binary.jl"))   # PP_72, pp_last_error_message
include(joinpath(@__DIR__, "..", "measured_noise.jl"))        # the criterion for ill-conditioned points

const OSR_DIR = @__DIR__
const OSR_TOL = 1e-9     # |Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)

osr_lines(file) = [l for l in eachline(joinpath(OSR_DIR, file)) if !startswith(l, "#") && !isempty(strip(l))]

const OSR_CASE_LIST = [NamedTuple{(:name, :model, :defines, :flags, :commands)}(Tuple(String.(split(l, '|')))) for l in osr_lines("cases.txt")]
const OSR_FX = let d = Dict{String, Dict{Tuple{String, String}, Vector{Float64}}}()
    for l in osr_lines("fixtures.csv")
        f = split(l, ',')
        get!(d, String(f[1]), Dict{Tuple{String, String}, Vector{Float64}}())[(String(f[2]), String(f[3]))] = parse.(Float64, f[4:end])
    end
    d
end
const OSR_INFO = Dict((String(f[1]), String(f[2])) => String(f[3]) for f in (split(l, ','; limit = 3) for l in osr_lines("info.csv")))
# (case, run) => evaluations (info1, info4, value with the penalty, x)
const OSR_TRACES = let d = Dict{Tuple{String, Int}, Vector{@NamedTuple{info1::Int, info4::Float64, value::Float64, x::Vector{Float64}}}}()
    for l in osr_lines("traces.csv")
        f = split(l, ',')
        v = parse.(Float64, f[4:end])
        push!(get!(d, (String(f[1]), parse(Int, f[2])), []), (info1 = Int(v[1]), info4 = v[2], value = v[3], x = v[4:end]))
    end
    d
end
# case => point => quantity => values
const OSR_POINTS = let d = Dict{String, Dict{Int, Dict{String, Vector{Float64}}}}()
    for l in osr_lines("points.csv")
        f = split(l, ',')
        get!(get!(d, String(f[1]), Dict()), parse(Int, f[2]), Dict())[String(f[3])] = parse.(Float64, f[4:end])
    end
    d
end

# How far MATLAB's own searches and replays move (make_noise.m): (case, object, name) => moves; (case, run) => evaluation => moves
# (evaluation 0: the optimum)
const OSR_NOISE = Dict((String(f[1]), String(f[2]), String(f[3])) => parse.(Float64, f[4:end])
                       for f in (split(l, ',') for l in osr_lines("noise.csv")) if f[2] != "noise_status")
const OSR_NOISE_REPLAYS = let d = Dict{Tuple{String, Int}, Dict{Int, Vector{Float64}}}()
    for l in osr_lines("noise_replays.csv")
        f = split(l, ',')
        f[3] == "noise_status" && continue
        get!(d, (String(f[1]), parse(Int, f[2])), Dict())[parse(Int, f[3])] = parse.(Float64, f[4:end])
    end
    d
end
const OSR_NOISE_STATUS = Dict(String(split(l, ",noise_status,")[1]) => String(split(l, ",noise_status,")[2])
                              for l in vcat(osr_lines("noise.csv"), osr_lines("noise_replays.csv")) if occursin(",noise_status,", l))

# equal infinite values, and NaN on both sides, are a match
osr_gap(x::Real, y::Real) = isequal(x, y) || x == y ? 0.0 : (g = abs(x - y)/max(1.0, abs(y)); isnan(g) ? Inf : g)
osr_gap(x, y) = length(x) == length(y) ? maximum(osr_gap(a, b) for (a, b) in zip(x, y); init = 0.0) : Inf
osr_quiet(f) = redirect_stdout(f, devnull)

# runs a case in a temporary folder, then f(context, statements) there; returns the exception ([] when the preprocessor stops)
# if the case stops
function osr_run(f, case; edit = identity)
    return mktempdir() do tmp
        model = read(joinpath(OSR_DIR, case.model * ".mod"), String)
        write(joinpath(tmp, case.name * ".mod"), edit(model * "\n" * case.commands * "\n"))
        cd(tmp) do
            context = try
                osr_quiet(() -> dynare(case.name * ".mod", split(case.defines)..., "stoponerror"))
            catch e
                e
            end
            context isa Dynare.Context || return context
            return f(context, Dynare.parseJSON(case.name)["statements"])
        end
    end
end
osr_run(case; kw...) = osr_run((context, statements) -> context, case; kw...)
osr_case(name) = only(c for c in OSR_CASE_LIST if c.name == name)

osr_results(context) = context.results.model_results[1]

# the state left by the commands, under the names of fixtures.csv
function osr_values(context)
    st = context.symboltable
    r = osr_results(context)
    dr = r.stoch_simul.dr
    endo, exo = String.(Dynare.get_endogenous(st)), String.(Dynare.get_exogenous(st))
    v = Dict{Tuple{String, String}, Any}()
    for (i, x) in enumerate(endo)
        k = dr.inv_order_var[i]
        v[("dr_ys", x)] = dr.ys[i]
        for (j, s) in enumerate(dr.state_var)
            v[("ghx", "$x:$(endo[s])")] = dr.ghx[k, j]
        end
        for (j, e) in enumerate(exo)
            v[("ghu", "$x:$e")] = dr.ghu[k, j]
        end
    end
    for (i, p) in enumerate(String.(Dynare.get_parameter(st)))
        v[("param", p)] = context.work.params[i]
    end
    m = r.stoch_simul.theoretical_moments
    for (i, x) in enumerate(m.var_list)
        v[("mean", x)] = m.mean[i]
        v[("var", x)] = m.var[i, :]
        v[("variance", x)] = m.var[i, i]
        for (s, a) in enumerate(m.autocorr)
            v[("autocorr$s", x)] = a[i, :]
        end
        c = m.conditional_variance_decomposition
        for s in axes(c, 2)
            isempty(c) || (v[("condvardec", "$x:$s")] = c[i, s, :])
        end
    end
    endo_names, exo_names = Dynare.irf_names(context)
    for (e, table) in r.irfs, (j, x) in enumerate(propertynames(table))
        v[("irf", "$(endo[findfirst(==(x), endo_names)])_$(exo[findfirst(==(e), exo_names)])")] = Matrix(table)[:, j]
    end
    v[("welfare", "unconditional")] = r.planner_objective_value.unconditional
    v[("welfare", "conditional")] = r.planner_objective_value.conditional
    for (p, x) in pairs(r.osr.optim_params)
        v[("optim_param", String(p))] = x
    end
    v[("osr", "objective_function")] = r.osr.objective_function
    v[("osr", "error_indicator")] = r.osr.error_indicator
    return v
end

# largest gap of each kind of result with MATLAB's
function osr_state_gaps(case, v)
    gaps = Dict{String, Float64}()
    for ((object, name), y) in OSR_FX[case]
        startswith(object, "run") && continue
        object == "osr" && name in ("iterations", "funcCount", "exitflag") && continue
        # the pinned preprocessor doesn't add this parameter for osr with optim_weights
        !PP_72 && name == "optimal_policy_discount_factor" && continue
        @test haskey(v, (object, name))
        o = replace(object, r"\d+$" => "")
        gaps[o] = max(get(gaps, o, 0.0), osr_gap(get(v, (object, name), NaN), y))
    end
    return gaps
end

# the statements of the file again, each osr with MATLAB's optimum in the place of the search (of a search by CMA-ES only the
# optimum of the last command is in the fixtures)
function osr_at_matlab_optimum!(context, statements, case)
    run = 0
    osr_quiet() do
        for statement in statements
            if statement["statementName"] == "osr"
                run += 1
                x = case in OSR_CMAES ? [only(OSR_FX[case][("optim_param", p)]) for p in split(OSR_INFO[(case, "osr_params")])] :
                    OSR_FX[case][("run$run", "x")]
                at_optimum(f, x0, options; rng) = Dynare.CsminwelResult(f(x)[1], x, Float64[], zeros(0, 0), 0, 1, 0, "MATLAB's optimum")
                Dynare.osr!(context, statement; minimize = at_optimum)
            else
                Dynare.parse_statements!(context, Any[statement])
            end
        end
    end
    return context
end

# MATLAB's csminwel, replayed: Julia's gets MATLAB's value at each point that it asks for
function osr_replay(case, run; rng)
    trace = OSR_TRACES[(case, run)]
    fx(q) = OSR_FX[case][("run$run", q)]
    points = Vector{Float64}[]
    f = function (x)
        push!(points, copy(x))
        k = length(points)
        # (the values have the penalty of the points without solution)
        return k <= length(trace) ? trace[k].value : NaN, 0, 0.0, Float64[]
    end
    options = Dynare.CsminwelOptions(H0 = Matrix(Diagonal(fx("H0_diagonal"))), crit = only(fx("crit")), nit = Int(only(fx("nit"))),
                                     epsilon = only(fx("epsilon")))
    return Dynare.csminwel1(f, fx("x0"), options; rng = rng), points
end

# cases that the preprocessor of Dynare 7.2 accepts and the pinned one doesn't
const OSR_RUN_CASES = [c for c in OSR_CASE_LIST if PP_72 || !occursin('7', c.flags)]
osr_failed(name) = OSR_INFO[(name, "failed")] == "1"
# CMA-ES: its searches with MATLAB's draws are in ../cmaes_commands. Here only its results, with the draws of Dynare.jl
const OSR_CMAES = ("installed_example_algo_9", "bounds_algo_9")
# two unit roots: MATLAB gives a finite variance to a nonstationary variable (README.md, "Differences from MATLAB")
const OSR_MATLAB_FAULT = "two_unit_roots_weighted"
# (case, point) where MATLAB's penalty isn't reproduced: the numerical solver stops at another point without solution, in
# complex numbers (pi_star = -1)
const OSR_PENALTY_BROKEN = (("taylor_steady_numerical", 11),)
# (case, point) with a second root above the limit of qz_criterium, where the fault of OSR_MATLAB_FAULT changes vx
const OSR_FAULTY_VX = (("qz_criterium", 9),)

# Ill conditioned: the searches of csminwel that make steps. The gradient is a difference of two values of the objective divided
# by 1e-6, and the search amplifies its rounding errors: MATLAB's own end moves by more than the plain tolerance when the
# parameters are nudged by 1e-13 (noise.csv). All of them are listed, those that meet the plain rule here too; they are compared
# with the measured-noise criterion (../measured_noise.jl), entry by entry. The other searches stop at the start or after
# steps that the rounding doesn't reach, and keep the plain rule.
const OSR_ILL_CONDITIONED = ("basic", "one_param", "one_param_tight", "params_order", "covariance", "covariance_only", "weight_expression",
    "suite_correctness", "suite_algo_4", "two_draws", "two_commands", "maxit", "maxit_optim", "tolf", "optim_iter2", "optim_options",
    "not_linear", "stoch_simul_before", "stoch_simul_after", "stoch_simul_options", "unit_root_free", "unit_root_zero_weight",
    "two_unit_roots_free", "not_current", "start_recovers", "union", "union_long", "taylor_weights", "taylor_weights_numerical",
    "taylor_steady_numerical", "planner_suite", "planner_o2", "planner_costpush", "planner_costpush_iter3", "planner_numerical",
    "planner_twice", "planner_lq", "planner_lq_unit_root", "planner_huge_number")
# MATLAB's result jumps under the perturbation for another reason (a discount factor of 1 - 1e-13 gives a finite welfare): not
# listed, the plain rule
const OSR_JUMPS = ("planner_no_discount",)
# The same amplification in the replays, where only the updates of the inverse Hessian are computed: moves of MATLAB's
# csminwel1.m when its start and its initial inverse Hessian are nudged by 1e-13 (noise_replays.csv)
const OSR_REPLAY_ILL_CONDITIONED = (("basic", 1), ("covariance", 1), ("planner_lq", 1), ("suite_algo_4", 1), ("suite_algo_4", 2),
    ("suite_correctness", 1), ("suite_correctness", 2))
# listed points that fail the criterion: genuine discrepancies, @test_broken
const OSR_SEARCH_BROKEN = ()
const OSR_REPLAY_BROKEN = ()
# Short searches whose number of evaluations is not MATLAB's on one set-up. On x86_64 under Julia 1.10 (OpenBLAS 0.3.23) the
# line searches of this ill-conditioned search take 133 evaluations for MATLAB's 135, with the same number of iterations and
# results inside the measured-noise bounds (gap 0.02 of the bound). MATLAB's own four nudged runs keep 135, so the criterion
# doesn't cover the count: a genuine difference there. Under Julia 1.11 and later, and on arm64, the count is MATLAB's.
const OSR_COUNTS_BROKEN = Sys.ARCH == :x86_64 && VERSION < v"1.11" ? ("taylor_steady_numerical",) : ()

osr_last_run(name) = maximum(parse(Int, o[4:end]) for (o, _) in keys(OSR_FX[name]) if startswith(o, "run"))
osr_message(e) = e isa ErrorException ? e.msg : sprint(showerror, e)
osr_clean(s) = replace(s, r"[\s,]+" => " ")

# the objective of the last osr command of a context
function osr_last_objective(context)
    order = osr_results(context).stoch_simul.options_order
    options = Dynare.stoch_simul_options(context.workspaces[:stoch_simul_state].options; order = order)
    f = Dynare.osr_objective(context, options; order = order)
    return x -> osr_quiet(() -> f(x))
end

# the results at the end of a search against the measured-noise criterion, one check for each kind of result
function osr_noise_checks(name, v)
    groups = Dict{String, NTuple{3, Vector{Float64}}}()
    for ((object, x), y) in OSR_FX[name]
        (startswith(object, "run") || x in ("iterations", "funcCount", "exitflag")) && continue
        !PP_72 && x == "optimal_policy_discount_factor" && continue
        g = get!(() -> (Float64[], Float64[], Float64[]), groups, replace(object, r"\d+$" => ""))
        value = get(v, (object, x), NaN)
        append!(g[1], value isa Number ? [value] : value)
        append!(g[2], y)
        append!(g[3], OSR_NOISE[(name, object, x)])
    end
    return Dict(o => (io = IOBuffer(); r = measured_noise_check("$name $o", g...; io = io); merge(r, (line = String(take!(io)),))) for (o, g) in groups)
end

function osr_check_search(name, context)
    fx = OSR_FX[name]
    info = osr_results(context).osr.optimization_info
    v = osr_values(context)
    gaps = osr_state_gaps(name, v)
    counts = Int[only(fx[("osr", q)]) for q in ("iterations", "funcCount")]
    @printf("  %-26s search: %3d iterations (MATLAB %3d), %4d evaluations (%4d); gaps: objective %.1e, parameters %.1e, all %.1e\n",
            name, info.iterations, counts[1], info.funcCount, counts[2], gaps["osr"], gaps["optim_param"], maximum(values(gaps)))
    checks = osr_noise_checks(name, v)
    @test OSR_NOISE_STATUS[name] == "ok"
    if name in OSR_ILL_CONDITIONED
        @test any(c -> c.listable, values(checks))
        ok = all(c -> c.ok, values(checks))
        worst = argmax(o -> checks[o].ratio, keys(checks))
        for o in unique(("osr", "optim_param", worst))
            print("    ", checks[o].line)
        end
        for (o, c) in checks
            c.ok || print("    OUTSIDE ", c.line)
        end
        name in OSR_SEARCH_BROKEN ? (@test_broken ok) : (@test ok)
    else
        @test name in OSR_JUMPS || !any(c -> c.listable, values(checks))
        @test maximum(values(gaps)) <= OSR_TOL
    end
    # a short search has MATLAB's numbers of iterations and evaluations
    if only(fx[("run$(osr_last_run(name))", "nit")]) <= 10
        name in OSR_COUNTS_BROKEN ? (@test_broken [info.iterations, info.funcCount] == counts) : (@test [info.iterations, info.funcCount] == counts)
        @test info.exitflag == only(fx[("osr", "exitflag")]) && info.message == OSR_INFO[(name, "optim_message")]
    end
    return nothing
end

function osr_check_options(name, context)
    fx(q) = OSR_FX[name][("run$(osr_last_run(name))", q)]
    state = Dynare.osr_state(context)
    n = length(state.parameters)
    options = Dynare.osr_csminwel_options(state, n)
    @test options.crit == only(fx("crit")) && options.nit == only(fx("nit")) && options.epsilon == only(fx("epsilon"))
    @test osr_gap(options.H0 === nothing ? fill(1e-4, n) : diag(options.H0), fx("H0_diagonal")) <= 1e-15
    r = osr_results(context)
    @test r.stoch_simul.options_order == parse(Int, OSR_INFO[(name, "order")])
    @test join(String.(keys(r.osr.optim_params)), ' ') == OSR_INFO[(name, "osr_params")]
    return nothing
end

function osr_check_evaluations(name, context)
    f = osr_last_objective(context)
    objective = penalty = variances = 0.0
    n = 0
    for e in get(OSR_TRACES, (name, osr_last_run(name)), [])
        loss, info1, info4, _ = f(e.x)
        @test info1 == e.info1
        e.info1 == 0 ? (objective = max(objective, osr_gap(loss, e.value))) : (penalty = max(penalty, osr_gap(info4, e.info4)))
        n += 1
    end
    for (k, p) in get(OSR_POINTS, name, Dict())
        loss, info1, info4, vx = f(p["x"])
        n += 1
        @test info1 == only(p["info1"])
        objective = max(objective, osr_gap(loss, p["loss"]))
        if (name, k) in OSR_PENALTY_BROKEN
            @test_broken osr_gap(info4, p["info4"]) <= OSR_TOL
        else
            penalty = max(penalty, osr_gap(info4, p["info4"]))
        end
        haskey(p, "vx") || continue
        if (name, k) in OSR_FAULTY_VX
            # inflation doesn't depend on one of the two roots: MATLAB takes it for stationary
            @test all(isinf, vx) && isfinite(p["vx"][1])
        else
            variances = max(variances, osr_gap(vec(vx), p["vx"]))
        end
    end
    n == 0 && return nothing
    @printf("  %-26s %4d evaluations: gaps: objective %.1e, penalty %.1e, variances %.1e\n", "", n, objective, penalty, variances)
    @test objective <= OSR_TOL
    @test penalty <= OSR_TOL
    @test variances <= OSR_TOL
    return nothing
end

@testset verbose = true "osr (MATLAB Dynare 7.2)" begin
    # the moves are MATLAB's on the machine of the fixtures
    for (noise, file) in ("noise.csv" => "fixtures.csv", "noise_replays.csv" => "traces.csv")
        @test measured_noise_machine(joinpath(OSR_DIR, noise)) == measured_noise_machine(joinpath(OSR_DIR, file)) !== nothing
    end
    @testset "csminwel replayed on MATLAB's evaluations" begin
        rng = Dynare.MatlabTwister(0)
        for (case, run) in sort!(collect(keys(OSR_TRACES)))
            # MATLAB's stream of random numbers goes on from one command of a file to the next
            run == 1 && (rng = Dynare.MatlabTwister(0))
            before = (copy(rng.mt), rng.mti)
            result, points = osr_replay(case, run; rng = rng)
            @test (before != (rng.mt, rng.mti)) == (only(OSR_FX[case][("run$run", "rand_used")]) == 1)
            fx(q) = OSR_FX[case][("run$run", q)]
            trace = OSR_TRACES[(case, run)]
            @test length(points) == length(trace) == only(fx("funcCount")) == result.fcount
            @test result.fval == only(fx("fval"))
            @test result.iterations == only(fx("iterations")) && result.retcode == only(fx("exitflag"))
            @test result.message == OSR_INFO[(case, "run$(run)_message")]
            # all the points, then the optimum
            moves = OSR_NOISE_REPLAYS[(case, run)]
            @test OSR_NOISE_STATUS["$case,$run"] == "ok"
            io = IOBuffer()
            c = measured_noise_check("replay of $case, run $run", vcat(points..., result.x), vcat((e.x for e in trace)..., fx("x")),
                                     vcat((moves[e] for e in eachindex(trace))..., moves[0]); io = io)
            # listed when a point may be (the check then applies the plain rule to the entries that may not)
            @test c.listable == ((case, run) in OSR_REPLAY_ILL_CONDITIONED)
            (c.listable || !c.ok) && print(String(take!(io)))
            (case, run) in OSR_REPLAY_BROKEN ? (@test_broken c.ok) : (@test c.ok)
        end
    end
    @testset "$(case.name)" for case in filter(c -> !(osr_failed(c.name) || c.name in OSR_CMAES || c.name == OSR_MATLAB_FAULT), OSR_RUN_CASES)
        name = case.name
        outcome = osr_run(case) do context, statements
            osr_check_search(name, context)
            osr_check_options(name, context)
            osr_at_matlab_optimum!(context, statements, name)
            gaps = osr_state_gaps(name, osr_values(context))
            worst = argmax(gaps)
            @printf("  %-26s at MATLAB's optimum: largest gap %.1e (%s)\n", "", gaps[worst], worst)
            for (o, g) in gaps
                g <= OSR_TOL || println("    $name: $o, gap $g")
                @test g <= OSR_TOL
            end
            osr_check_evaluations(name, context)
            return context
        end
        @test outcome isa Dynare.Context
        outcome isa Dynare.Context || println("  $name: ", outcome isa Exception ? first(sprint(showerror, outcome), 400) : pp_last_error_message())
    end
    @testset "a variable with one of two unit roots" begin
        # MATLAB: a finite loss, although its own stoch_simul finds the variable nonstationary. Dynare.jl: infinite, as MATLAB's
        # with one unit root (the case unit_root_weighted, the same parameters)
        fault, right = OSR_POINTS[OSR_MATLAB_FAULT], OSR_POINTS["unit_root_weighted"]
        @test only(fault[1]["loss"]) < 1 && only(right[1]["info1"]) == 174
        @test all(isnan, OSR_FX[OSR_MATLAB_FAULT][("var", "dummy_var")])
        context = osr_run(osr_case(OSR_MATLAB_FAULT))
        @test osr_results(context).osr.objective_function == 1e8 + 0.1
        @test collect(values(osr_results(context).osr.optim_params)) == OSR_FX[OSR_MATLAB_FAULT][("run1", "x0")]
        f = osr_last_objective(context)
        for (k, p) in right
            @test p["x"] == fault[k]["x"]
            loss, info1, info4, _ = f(p["x"])
            @test loss == only(p["loss"]) && info1 == only(p["info1"]) && osr_gap(info4, p["info4"]) <= OSR_TOL
        end
    end
    @testset "MATLAB stops" begin
        for case in OSR_RUN_CASES
            osr_failed(case.name) || continue
            @testset "$(case.name)" begin
                e = osr_run(case)
                message = OSR_INFO[(case.name, "message")]
                println("  ", rpad(case.name, 28), first(replace(e isa Exception ? sprint(showerror, e) : pp_last_error_message(), r"\s+" => " "), 160))
                @test !(e isa Dynare.Context)
                if message == "Dynare: preprocessing failed"
                    @test isempty(e) && !isempty(pp_last_error_message())
                elseif startswith(message, "Blanchard & Kahn")
                    # the search doesn't leave the region without solution: the stoch_simul at the end stops
                    @test e isa (occursin("indeterminacy", message) ? Dynare.UndeterminateSystemException : Dynare.UnstableSystemException)
                elseif case.name == "nan_other_parameter"
                    @test e isa Dynare.DynareSteadyStateError
                elseif case.name == "no_shock"
                    # an index out of bounds in MATLAB
                    @test occursin("does not support having no varexo", osr_message(e))
                elseif case.name == "algo_name"
                    # MATLAB looks for a function of this name
                    @test occursin("opt_algo = no_such_optimizer", osr_message(e))
                else
                    @test osr_clean(osr_message(e)) == message
                end
            end
        end
    end
    @testset "the search from a start without solution" begin
        for name in ("start_no_solution", "start_no_solution_2")
            @testset "$name" begin
                # the file without its osr command, then the command: it stops in stoch_simul, after the search
                osr_run(osr_case(name); edit = s -> replace(s, r"\bosr\([^\n]*" => "")) do context, statements
                    options = Dict{String, Any}("order" => 1, "irf" => 0, "silent_optimizer" => true)
                    @test_throws Exception osr_quiet(() -> Dynare.osr!(context, Dict{String, Any}("options" => options)))
                    r = osr_results(context).osr
                    fx(q) = OSR_FX[name][("run1", q)]
                    @test r.error_indicator == 1
                    # 1e8 plus the penalty: rounding errors of 1e8
                    @test abs(r.objective_function - only(fx("fval"))) <= 1e-7
                    @test osr_gap(collect(r.optim_params), fx("x")) <= OSR_TOL
                    @test r.optimization_info.funcCount == only(fx("funcCount")) && r.optimization_info.exitflag == only(fx("exitflag"))
                    @test r.optimization_info.message == OSR_INFO[(name, "run1_message")]
                    return context
                end
            end
        end
    end
    @testset "CMA-ES with osr_params_bounds: $name" for name in OSR_CMAES
        osr_case(name) in OSR_RUN_CASES || continue
        outcome = osr_run(osr_case(name)) do context, statements
            r = osr_results(context).osr
            fval = only(OSR_FX[name][("osr", "objective_function")])
            # other draws than MATLAB's: the same end within the stopping rule (values of the last generations within 1e-7 of each other;
            # the bound of ../cmaes)
            @printf("  %-26s search with the draws of Dynare.jl: objective %.10g (MATLAB %.10g)\n", name, r.objective_function, fval)
            @test abs(r.objective_function - fval) <= 1e-6 && r.optimization_info.exitflag == 1
            # the bound that MATLAB's optimum is at
            bound, p = name == "bounds_algo_9" ? (2.5, :gamma_inf_) : (100.0, :alpha)
            @test only(OSR_FX[name][("optim_param", String(p))]) == bound && r.optim_params[p] == bound
            osr_at_matlab_optimum!(context, statements, name)
            gaps = osr_state_gaps(name, osr_values(context))
            worst = argmax(gaps)
            @printf("  %-26s at MATLAB's optimum: largest gap %.1e (%s)\n", "", gaps[worst], worst)
            @test gaps[worst] <= OSR_TOL
            return context
        end
        @test outcome isa Dynare.Context
    end
    @testset "optimizers and options that Dynare.jl doesn't have" begin
        context = osr_run(osr_case("maxit"))
        command(options...; symbols = String[]) = osr_quiet() do
            Dynare.osr!(context, Dict{String, Any}("options" => Dict{String, Any}("order" => 1, "irf" => 0, options...), "symbol_list" => symbols))
        end
        state = Dynare.osr_state(context)
        state.maxit = nothing
        params = copy(context.work.params)
        for (a, name) in (1 => "fmincon", 2 => "simulated annealing", 3 => "fminunc", 7 => "fminsearch", 12 => "particleswarm",
                          101 => "SolvOpt", 102 => "simulannealbnd")
            @test_throws name command("osr.opt_algo" => a)
        end
        @test_throws "analytic_derivation is not supported" command("osr.opt_algo" => 4, "analytic_derivation" => true)
        @test_throws "analytic_derivation is not supported" command("analytic_derivation" => 1)
        @test_throws "analytic_derivation_mode is not supported" command("analytic_derivation_mode" => 1)
        @test_throws "is unknown" command("no_such_option" => 1)
        @test_throws "osr: optim: 'NumgradAlgorithm' = 3.0 (csminwel) is not supported" command("optim_opt" => "''NumgradAlgorithm'',3")
        @test_throws "the number of parameters of osr_params is 4" command("optim_opt" => "''InitialInverseHessian'',''eye(3)*1e-4''")
        # a command that stops leaves the parameters as they were
        @test context.work.params == params
        # analytic_derivation = false is the default
        command("analytic_derivation" => false, "optim_opt" => "''MaxIter'',1")
        @test osr_results(context).osr.error_indicator == 0 && osr_results(context).osr.optimization_info.iterations == 2
        # optim holds for the next command
        command()
        @test osr_results(context).osr.optimization_info.iterations == 2
        # nothing is printed with noprint and silent_optimizer; the iterations are without silent_optimizer
        printed(options...) = mktemp() do file, io
            field = Dict{String, Any}("options" => Dict{String, Any}("order" => 1, "irf" => 0, "nograph" => true, options...))
            redirect_stdout(() -> Dynare.osr!(context, field), io)
            flush(io)
            read(file, String)
        end
        text = printed("silent_optimizer" => false)
        @test all(s -> occursin(s, text), ("OPTIMAL SIMPLE RULE", "OSR: Initial value of the objective function: ", "Improvement on iteration 1",
                                           "Objective function : "))
        @test !occursin("Improvement on iteration", printed("silent_optimizer" => true))
        @test isempty(printed("noprint" => true))
        # the statements before osr
        @test_throws "nope is not a parameter" Dynare.osr_params!(context, Dict("symbol_list" => ["nope"]))
        @test_throws "gammax0 is not an endogenous variable" Dynare.optim_weights!(context, Dict("weights" => [Dict("name" => "gammax0", "value" => "1")]))
        # a bound of a parameter that isn't in osr_params is ignored; infinite bounds for the others
        Dynare.osr_params!(context, Dict("symbol_list" => ["gammax0", "gammac0"]))
        @test_logs (:warn, r"kappa is not in osr_params") match_mode = :any Dynare.osr_params_bounds!(context,
            Dict("bounds" => [Dict("parameter" => "gammac0", "bounds" => ["0", "2.5"]), Dict("parameter" => "kappa", "bounds" => ["0", "1"])]))
        @test state.bounds == [-Inf Inf; 0.0 2.5]
        det(s) = replace(s, "varexo y_ inf_;" => "varexo y_ inf_;\nvarexo_det d;", "+ kappa*y + inf_;" => "+ kappa*y + inf_ + d;")
        e = osr_run(osr_case("maxit"); edit = det)
        @test e isa ErrorException && occursin("varexo_det is not supported", e.msg)
        if PP_72
            osr_run(osr_case("planner_lq_unit_root")) do context, statements
                planner(options...) = osr_quiet(() -> Dynare.osr!(context, Dict{String, Any}("options" => Dict{String, Any}("irf" => 0, options...))))
                @test_throws "order = 3 is not supported" planner("order" => 3)
                @test_throws "loglinear is not supported" planner("order" => 1, "loglinear" => true)
                # huge_number is in MATLAB's options_ for the rest of the run
                @test Dynare.current_huge_number(context) == Dynare.HUGE_NUMBER
                planner("order" => 2, "huge_number" => 1000.0)
                @test Dynare.current_huge_number(context) == 1000.0
            end
            before(s) = t -> replace(t, "osr_params gammax0" => s * "osr_params gammax0")
            e = osr_run(osr_case("planner_lq"); edit = before("ramsey_model(planner_discount=0.99); "))
            @test e isa ErrorException && occursin("osr: not supported by Dynare.jl in a model with ramsey_model", e.msg)
        else
            @test isempty(osr_run(osr_case("planner_lq")))
            @test occursin("PLANNER_DISCOUNT", uppercase(pp_last_error_message()))
        end
    end
end
