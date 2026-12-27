# Parity test: Dynare's simplex optimizer (src/estimation/simplex.jl), osr with opt_algo = 8 and estimation with
# mode_compute = 8, against MATLAB Dynare 7.2 (stock files). Fixtures: make_fixtures.m, run by run_matlab.sh; what is compared,
# the tolerances and the differences from MATLAB: README.md.
using Dynare
using Dynare.Printf: @printf
using LinearAlgebra
using Test
include(joinpath(@__DIR__, "..", "preprocessor_binary.jl"))   # PP_72, pp_last_error_message
include(joinpath(@__DIR__, "..", "measured_noise.jl"))        # the criterion for ill-conditioned points

const SX_DIR = @__DIR__
const SX_TOL = 1e-9            # |Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)
const SX_TOL_ANALYTIC = 1e-12  # the same on the analytic objectives, where only the routine is compared

sx_lines(file) = [l for l in eachline(joinpath(SX_DIR, file)) if !startswith(l, "#") && !isempty(strip(l))]
sx_cases(file) = [String.(split(l, '|')) for l in sx_lines(file)]
sx_gap(x::Real, y::Real) = isequal(x, y) || x == y ? 0.0 : (g = abs(x - y)/max(1.0, abs(y)); isnan(g) ? Inf : g)
sx_gap(x, y) = length(x) == length(y) ? maximum(sx_gap(a, b) for (a, b) in zip(x, y); init = 0.0) : Inf
sx_quiet(f) = redirect_stdout(f, devnull)

# rows "key1,...,keyn,values"
function sx_table(file, n)
    d = Dict{NTuple{n, String}, Vector{Float64}}()
    for l in sx_lines(file)
        f = split(l, ',')
        d[Tuple(String.(f[1:n]))] = parse.(Float64, f[n+1:end])
    end
    return d
end
const SX_EVALUATION = @NamedTuple{info1::Int, info4::Float64, flag::Int, value::Float64, x::Vector{Float64}}
# (case, or case and run) => the evaluations in order
function sx_traces(file, n)
    d = Dict{NTuple{n, String}, Vector{SX_EVALUATION}}()
    for l in sx_lines(file)
        f = split(l, ',')
        v = parse.(Float64, f[n+2:end])
        t = get!(d, Tuple(String.(f[1:n])), SX_EVALUATION[])
        @assert parse(Int, f[n+1]) == length(t) + 1
        push!(t, (info1 = Int(v[1]), info4 = v[2], flag = Int(v[3]), value = v[4], x = v[5:end]))
    end
    return d
end
sx_info(file) = Dict((String(f[2]), String(f[3])) => String(f[4]) for f in (split(l, ','; limit = 4) for l in sx_lines(file)))

# an objective that answers with MATLAB's evaluations, whatever the point, and the points asked for
function sx_replay(trace)
    points = Vector{Float64}[]
    return function (x)
        push!(points, copy(x))
        k = length(points)
        return k <= length(trace) ? (trace[k].value, trace[k].flag != 0) : (NaN, true)
    end, points
end
function sx_traced(f)
    points = Vector{Float64}[]
    return x -> (push!(points, copy(x)); f(x)), points
end
# the largest gap between the points of a search and MATLAB's; Inf when their numbers differ
sx_path_gap(points, trace) = length(points) == length(trace) ? maximum(sx_gap(p, e.x) for (p, e) in zip(points, trace)) : Inf

#############################################################################################
# The analytic objectives of simplex_objective.m, the same operations in the same order
#############################################################################################
function sx_rosenbrock(x)
    f = 0.0
    for i in 1:length(x)-1
        a = x[i+1] - x[i]*x[i]
        b = 1 - x[i]
        f = f + 100*(a*a) + b*b
    end
    return f
end
function sx_quadratic(x)
    f = 0.0
    for i in eachindex(x)
        a = x[i] - i/4
        f = f + i*(a*a)
        i > 1 && (f = f + x[i-1]*x[i]/8)
    end
    return f
end
const SX_OBJECTIVES = Dict{String, Function}(
    "rosenbrock" => x -> (sx_rosenbrock(x), true),
    "quadratic" => x -> (sx_quadratic(x) - 5, true),
    "steps" => x -> (floor(16*sx_rosenbrock(x))/16, true),
    "mckinnon" => x -> ((x[1] <= 0 ? 360*(x[1]*x[1]) : 6*(x[1]*x[1])) + x[2] + x[2]*x[2], true),
    "wall_inf" => x -> x[1] > 1 ? (Inf, false) : (sx_quadratic(x), true),
    "wall_big" => x -> x[1] > 1 ? (1e8, true) : (sx_quadratic(x), true),
    "start_inf" => x -> x[1] > 1 ? (Inf, true) : (sx_quadratic(x), true),
    "nan_region" => x -> x[1] > 1 ? (NaN, true) : (sx_quadratic(x), true),
    "jump" => x -> (f = sx_quadratic(x[2:end]); (x[1] < 1 ? f - x[1] : f + 100 + x[1], true)),
    "steep" => x -> (foldl((f, z) -> (a = z - 1; f + 10000000*(a < 0 ? -a : a)), x; init = 0.0), true),
    "flat" => x -> (foldl((f, z) -> f + (z - 1)*(z - 1)/1000000, x; init = 0.0), true),
    "zero_wall" => x -> x[2] > 0.0001 ? (Inf, false) : (sx_quadratic(x), true))

# the options of replays.txt (fields of options_.simplex) as SimplexOptions
function sx_options(text; verbose)
    o = Dict(String(k) => parse(Float64, v) for (k, v) in split.(split(text, ';'; keepempty = false), '='))
    kw = Dict{Symbol, Any}(:verbose => verbose)
    for (key, field) in ("tolerance.x" => :tolerance_x, "tolerance.f" => :tolerance_f, "maxiter" => :maxiter, "maxfcall" => :maxfcall,
                         "maxfcallfactor" => :maxfcallfactor, "delta_factor" => :delta_factor, "max_no_improvements" => :max_no_improvements,
                         "reflection_parameter.value" => :rho, "expansion_parameter.value" => :chi,
                         "contraction_parameter.value" => :psi, "shrink_parameter.value" => :sigma)
        haskey(o, key) && (kw[field] = pop!(o, key))
    end
    # expansion_parameter without the field optim: no search along the expansion
    any(startswith("expansion_parameter"), split(text, ';')) && (kw[:optimize_expansion] = pop!(o, "expansion_parameter.optim", 0.0) != 0)
    kw[:randomize_rho] = pop!(o, "reflection_parameter.random", 0.0) != 0
    kw[:randomize_sigma] = pop!(o, "shrink_parameter.random", 0.0) != 0
    kw[:randomize_chi] = pop!(o, "expansion_parameter.random", 0.0) != 0
    # MATLAB's fault: contraction_parameter.random isn't read, only whether it exists
    kw[:randomize_psi] = pop!(o, "contraction_parameter.random", nothing) !== nothing && kw[:randomize_chi]
    @assert isempty(o)
    return Dynare.SimplexOptions(; kw...)
end

sx_printed(f) = mktemp() do file, io
    redirect_stdout(f, io)
    flush(io)
    return readlines(file)
end
const SX_OUTPUT = let d = Dict{String, Vector{String}}(), name = ""
    for l in Iterators.drop(eachline(joinpath(SX_DIR, "replay_output.txt")), 3)
        startswith(l, "=== ") ? (name = l[5:end]; d[name] = String[]) : push!(d[name], l)
    end
    d
end
# The printed lines are MATLAB's. MATLAB overwrites the number of evaluations of the previous line without clearing it, so that
# after a restart, where the number is smaller, the digits left of the old one follow it: there the beginning is compared.
function sx_same_output(julia, matlab)
    length(julia) == length(matlab) || return false
    restarted = false
    for (j, m) in zip(julia, matlab)
        restarted |= startswith(m, "(Re)Start")
        if restarted && occursin(r"^\d", m)
            fj, fm = split(j), split(m)
            fj[1] == fm[1] && startswith(fm[2], fj[2]) && fj[3:end] == fm[3:end] || return false
        else
            rstrip(j) == rstrip(m) || return false
        end
    end
    return true
end

#############################################################################################
# osr
#############################################################################################
# runs a model in a temporary folder, then f(context) there; returns the exception ([] when the preprocessor stops) if it stops
function sx_run(f, name, text, defines = String[]; files = ())
    return mktempdir() do tmp
        for file in files
            cp(file, joinpath(tmp, basename(file)))
        end
        if any(endswith("sw2007_common.inc"), files)
            common = read(joinpath(tmp, "sw2007_common.inc"), String)
            write(joinpath(tmp, "sw2007_model.inc"), split(common, r"^estimated_params;"m)[1])
        end
        write(joinpath(tmp, name * ".mod"), text)
        cd(tmp) do
            context = try
                sx_quiet(() -> dynare(name * ".mod", defines..., "stoponerror"))
            catch e
                e
            end
            return context isa Dynare.Context ? f(context) : context
        end
    end
end
sx_osr_run(f, case; edit = identity) = sx_run(f, case[1], edit(read(joinpath(SX_DIR, "..", "osr", case[2] * ".mod"), String) * "\n" * case[5] * "\n"),
                                              split(case[3]))

# the state left by the commands, under the names of osr_fixtures.csv
function sx_osr_values(context)
    st = context.symboltable
    r = context.results.model_results[1]
    dr = r.stoch_simul.dr
    endo, exo = String.(Dynare.get_endogenous(st)), String.(Dynare.get_exogenous(st))
    v = Dict{Tuple{String, String}, Float64}()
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
        v[("variance", x)] = m.var[i, i]
    end
    v[("welfare", "unconditional")] = r.planner_objective_value.unconditional
    v[("welfare", "conditional")] = r.planner_objective_value.conditional
    for (p, x) in pairs(r.osr.optim_params)
        v[("optim_param", String(p))] = x
    end
    v[("osr", "objective_function")] = r.osr.objective_function
    v[("osr", "error_indicator")] = r.osr.error_indicator
    info = r.osr.optimization_info
    v[("osr", "iterations")], v[("osr", "funcCount")], v[("osr", "exitflag")] = info.iterations, info.funcCount, info.exitflag
    return v
end

# the objective of the last osr command of a context
function sx_osr_objective(context)
    order = context.results.model_results[1].stoch_simul.options_order
    options = Dynare.stoch_simul_options(context.workspaces[:stoch_simul_state].options; order = order)
    f = Dynare.osr_objective(context, options; order = order)
    return x -> sx_quiet(() -> f(x))
end

# options_.simplex of a search: tolerance.x, tolerance.f, maxiter, maxfcallfactor, maxfcall (NaN: []), delta_factor, verbosity
sx_options_vector(o) = [o.tolerance_x, o.tolerance_f, o.maxiter, o.maxfcallfactor, something(o.maxfcall, NaN), o.delta_factor]

# Ill conditioned: the ends of these searches (measured-noise criterion, ../measured_noise.jl; osr_noise.csv). By cause:
# - the optimum of the rule is at infinity: near the end the values differ by less than the rounding errors of the objective, which
#   decide the comparisons (the taylor_rule cases without a small MaxIter: alpha ends beyond 4e4);
# - the start comes from csminwel, whose numerical gradient amplifies the rounding errors (../osr/README.md).
const SX_ILL_CONDITIONED = ("start_recovers", "taylor_weights", "taylor_numerical", "planner_suite", "planner_o2", "planner_costpush", "after_csminwel")
# Zero parameters at the start: the perturbation of the criterion makes them 1e-13, for which the first simplex has another step
# (5 per cent of the element in the place of zero_delta). MATLAB's move is a jump, not noise: the plain rule.
const SX_JUMPS = ("start_zero", "start_zero_iter", "union")
# The ends that miss the plain rule, @test_broken. start_zero: the optimum at infinity, as above (the first 494 of 644 points are
# MATLAB's; parameters 6e-2 relative). union: the steps of the zero parameters change the objective by 1e-14 or less, so that rounding
# errors decide the order of the first vertices (the first 24 of 167 points are MATLAB's; parameters 9e-3). start_zero_iter and
# union_no_zero test the same models without these causes.
const SX_BROKEN = ("start_zero", "union")

# The Hessian 40 iterations into the search on the 36 parameters, far from the mode, misses ../hessian's tolerance: 4.1e-6 on the M4.
# Its worst entry has a small scale, so that rounding differences of the objective divided by the product of the steps exceed it.
const SX_HESSIAN_BROKEN = ("sw_all_iter",)

# MATLAB's search again, with MATLAB's value at each point that the routine asks for: the same points, plain and tight tolerance
function sx_check_replay(fixtures, name, run, trace)
    fx(q) = fixtures[(name, "run$run", q)]
    o = fx("options")
    options = Dynare.SimplexOptions(tolerance_x = o[1], tolerance_f = o[2], maxiter = o[3], maxfcallfactor = o[4],
                                    maxfcall = isnan(o[5]) ? nothing : o[5], delta_factor = o[6])
    f, points = sx_replay(trace)
    r = Dynare.simplex_optimization_routine(f, fx("x0"), options)
    gap = sx_path_gap(points, trace)
    @test gap <= SX_TOL_ANALYTIC
    @test sx_gap(r.x, fx("x")) <= SX_TOL_ANALYTIC && r.fval == only(fx("fval"))
    @test [r.iterations, r.fcount, r.retcode] == [only(fx(q)) for q in ("iterations", "funcCount", "exitflag")]
    return gap
end

sx_message(e) = e isa ErrorException ? e.msg : sprint(showerror, e)
sx_clean(s) = replace(s, r"[\s,]+" => " ")
sx_last_run(fixtures, name) = maximum(parse(Int, k[2][4:end]) for k in keys(fixtures) if k[1] == name && startswith(k[2], "run"))

@testset verbose = true "simplex (MATLAB Dynare 7.2)" begin
    D = Dynare
    @testset "the routine on analytic objectives" begin
        fixtures = sx_table("replays.csv", 2)
        traces = sx_traces("replay_traces.csv", 1)
        for (name, objective, start, flags, options) in sx_cases("replays.txt")
            @testset "$name" begin
                fx(q) = fixtures[(name, q)]
                trace = traces[(name,)]
                x0 = parse.(Float64, split(start))
                @test x0 == fx("x0")
                result(r) = [r.iterations, r.fcount, r.retcode] == [only(fx(q)) for q in ("iterations", "funcCount", "exitflag")]
                # Julia's routine gets MATLAB's values
                f, points = sx_replay(trace)
                rng = D.MatlabTwister(0)
                before = (copy(rng.mt), rng.mti)
                r = nothing
                printed = sx_printed(() -> (r = D.simplex_optimization_routine(f, x0, sx_options(options; verbose = true); rng = rng)))
                @test sx_path_gap(points, trace) <= SX_TOL_ANALYTIC
                @test sx_gap(r.x, fx("x")) <= SX_TOL_ANALYTIC
                @test isequal(r.fval, only(fx("fval")))
                @test result(r)
                @test ((rng.mt, rng.mti) != before) == (only(fx("rand_used")) == 1)
                if 'o' in flags
                    @test sx_same_output(printed, SX_OUTPUT[name])
                    @test r.message == SX_OUTPUT[name][end]
                end
                # its own values
                f, own_points = sx_traced(SX_OBJECTIVES[objective])
                own = D.simplex_optimization_routine(f, x0, sx_options(options; verbose = false))
                path = sx_path_gap(own_points, trace)
                @printf("  %-30s %5d evaluations: largest gap of the points %.1e with MATLAB's values, %.1e with its own\n", name, length(trace),
                        sx_path_gap(points, trace), path)
                @test path <= SX_TOL_ANALYTIC
                @test sx_gap(own.x, fx("x")) <= SX_TOL_ANALYTIC && sx_gap(own.fval, only(fx("fval"))) <= SX_TOL_ANALYTIC
                @test result(own)
            end
        end
        @testset "a zero element without solution at its step" begin
            # MATLAB tries the same point for ever (stopped after 2000 evaluations); Dynare.jl makes the step smaller
            @test only(fixtures[("zero_wall", "evaluations")]) == 2000
            @test only(fixtures[("zero_wall", "distinct_points")]) == 3
            @test fixtures[("zero_wall", "last_point")] == [2, 0.05/200]
            r = D.simplex_optimization_routine(SX_OBJECTIVES["zero_wall"], [2.0, 0.0])
            @test r.retcode == 1 && r.x[2] <= 0.0001
        end
        @testset "a start without solution" begin
            message = only(sx_lines("replay_info.csv"))
            @test_throws last(split(message, ','; limit = 4)) sx_quiet(() -> D.simplex_optimization_routine(SX_OBJECTIVES["wall_inf"], [2.0, 0.0]))
        end
    end
    @testset "the keys of optim" begin
        parsed = D.simplex_options_from_optim("''MaxIter'',40,''TolFun'',1e-6,''TolX'',1e-3,''MaxFunEvals'',900,''MaxFunEvalFactor'',3,''InitialSimplexSize'',0.2,''verbosity'',1")
        @test sx_options_vector(parsed) == [1e-3, 1e-6, 40, 3, 900, 0.2] && parsed.verbose
        @test !D.simplex_options_from_optim("''verbosity'',0").verbose
        @test isequal(sx_options_vector(D.simplex_options_from_optim("")), sx_table("osr_fixtures.csv", 3)[("basic", "run1", "options")][1:6])
        @test_logs (:warn, "simplex: Unknown option (NumgradEpsilon)!") D.simplex_options_from_optim("''NumgradEpsilon'',1e-5")
        @test_throws "optim: the value of TolX must be a number" D.simplex_options_from_optim("''TolX'',''small''")
    end
    @testset "osr" begin
        fixtures = sx_table("osr_fixtures.csv", 3)
        traces = sx_traces("osr_traces.csv", 2)
        info = sx_info("osr_info.csv")
        noise_status = Dict(String(f[1]) => String(f[3]) for f in (split(l, ','; limit = 3) for l in sx_lines("osr_noise.csv")) if f[2] == "noise_status")
        noise = Dict((String(f[1]), String(f[2]), String(f[3])) => parse(Float64, f[4])
                     for f in (split(l, ',') for l in sx_lines("osr_noise.csv")) if f[2] != "noise_status")
        @test measured_noise_machine(joinpath(SX_DIR, "osr_noise.csv")) == measured_noise_machine(joinpath(SX_DIR, "osr_fixtures.csv")) !== nothing
        @testset "MATLAB's searches with MATLAB's values" begin
            gap = maximum(sx_check_replay(fixtures, name, run, trace) for ((name, run), trace) in sort!(collect(traces); by = first))
            @printf("  %d searches of osr, %d evaluations, with MATLAB's values: largest gap of the points %.1e\n", length(traces),
                    sum(length, values(traces)), gap)
        end
        # the pinned preprocessor rejects osr with a planner_objective
        cases = [c for c in sx_cases("cases.txt") if PP_72 || !occursin('7', c[4])]
        @testset "$(case[1])" for case in filter(c -> info[(c[1], "failed")] == "0", cases)
            name = case[1]
            last_run = sx_last_run(fixtures, name)
            run = "run$last_run"
            outcome = sx_osr_run(case) do context
                values = sx_osr_values(context)
                gaps = Dict{String, Float64}()
                groups = Dict{String, NTuple{3, Vector{Float64}}}()
                for ((c, object, x), y) in fixtures
                    (c != name || startswith(object, "run")) && continue
                    # the pinned preprocessor doesn't add this parameter for osr with optim_weights
                    !PP_72 && x == "optimal_policy_discount_factor" && continue
                    @test haskey(values, (object, x))
                    x in ("iterations", "funcCount", "exitflag") && continue
                    g = get!(() -> (Float64[], Float64[], Float64[]), groups, object)
                    push!.(g, (get(values, (object, x), NaN), only(y), noise[(name, object, x)]))
                    gaps[object] = max(get(gaps, object, 0.0), sx_gap(get(values, (object, x), NaN), only(y)))
                end
                counts = [Int(only(fixtures[(name, "osr", q)])) for q in ("iterations", "funcCount", "exitflag")]
                o = context.results.model_results[1].osr.optimization_info
                worst = argmax(gaps)
                @printf("  %-20s %4d iterations (MATLAB %4d), %4d evaluations (%4d); gaps: parameters %.1e, all %.1e (%s)\n", name, o.iterations,
                        counts[1], o.funcCount, counts[2], gaps["optim_param"], gaps[worst], worst)
                @test noise_status[name] == "ok"
                checks = Dict(object => (io = IOBuffer(); c = measured_noise_check("$name $object", g...; io = io); merge(c, (line = String(take!(io)),)))
                              for (object, g) in groups)
                if name in SX_ILL_CONDITIONED
                    @test any(c -> c.listable, Base.values(checks))
                    for (object, c) in checks
                        (object in ("osr", "optim_param") || !c.ok) && print("  ", c.line)
                        @test c.ok
                    end
                    # the counts where MATLAB's own don't move
                    for (k, q) in enumerate(("iterations", "funcCount", "exitflag"))
                        noise[(name, "osr", q)] == 0 && @test (o.iterations, o.funcCount, o.exitflag)[k] == counts[k]
                    end
                elseif name in SX_BROKEN
                    @test_broken maximum(Base.values(gaps)) <= SX_TOL
                else
                    @test name in SX_JUMPS || !any(c -> c.listable, Base.values(checks))
                    @test [o.iterations, o.funcCount, o.exitflag] == counts
                    for (object, g) in gaps
                        g <= SX_TOL || println("    $name: $object, gap $g")
                        @test g <= SX_TOL
                    end
                end
                @test o.message == info[(name, "optim_message")]
                state = D.osr_state(context)
                options = D.osr_simplex_options(state)
                matlab_options = fixtures[(name, run, "options")]
                @test isequal(sx_options_vector(options), matlab_options[1:6]) && options.verbose == (matlab_options[7] != 0)
                @test context.results.model_results[1].stoch_simul.options_order == parse(Int, info[(name, "order")])
                # the last search again, evaluation by evaluation, then the objective at MATLAB's points
                trace = get(traces, (name, "$last_run"), nothing)
                trace === nothing && return context
                f = sx_osr_objective(context)
                g, points = sx_traced(D.osr_simplex_objective(f))
                quiet = D.SimplexOptions(; (k => getfield(options, k) for k in fieldnames(D.SimplexOptions) if k != :verbose)...)
                D.simplex_optimization_routine(g, fixtures[(name, run, "x0")], quiet)
                path = sx_path_gap(points, trace)
                objective = penalty = 0.0
                for e in trace
                    loss, info1, info4, _ = f(e.x)
                    @test info1 == e.info1
                    objective = max(objective, sx_gap(loss, e.value))
                    e.info1 == 0 || (penalty = max(penalty, sx_gap(info4, e.info4)))
                end
                @printf("  %-20s last search: gaps: points %.1e, objective %.1e, penalty %.1e (%d points without solution)\n", "", path, objective,
                        penalty, count(e -> e.info1 != 0, trace))
                name in SX_ILL_CONDITIONED || name in SX_BROKEN || @test path <= SX_TOL
                @test objective <= SX_TOL
                @test penalty <= SX_TOL
                return context
            end
            @test outcome isa D.Context
            outcome isa D.Context || println("  $name: ", outcome isa Exception ? first(sprint(showerror, outcome), 400) : pp_last_error_message())
        end
        @testset "MATLAB stops: $(case[1])" for case in filter(c -> info[(c[1], "failed")] == "1", cases)
            name = case[1]
            e = sx_osr_run(identity, case)
            if name == "start_no_solution"
                # the search stays in the region without solution: the stoch_simul at the end stops
                @test e isa D.UnstableSystemException
                sx_osr_run(case; edit = s -> replace(s, r"\bosr\([^\n]*" => "")) do context
                    options = Dict{String, Any}("order" => 1, "irf" => 0, "silent_optimizer" => true, "osr.opt_algo" => 8)
                    @test_throws D.UnstableSystemException sx_quiet(() -> D.osr!(context, Dict{String, Any}("options" => options)))
                    r = context.results.model_results[1].osr
                    fx(q) = fixtures[(name, "run1", q)]
                    @test r.error_indicator == 1 && r.objective_function == only(fx("fval")) == 1e8
                    @test sx_gap(collect(r.optim_params), fx("x")) <= SX_TOL
                    @test [r.optimization_info.iterations, r.optimization_info.funcCount, r.optimization_info.exitflag] ==
                          [only(fx(q)) for q in ("iterations", "funcCount", "exitflag")]
                    return context
                end
            else
                @test e isa ErrorException && sx_clean(sx_message(e)) == info[(name, "message")]
            end
        end
        @testset "options" begin
            context = sx_osr_run(identity, only(c for c in cases if c[1] == "optim_unknown"))
            command(options...) = D.osr!(context, Dict{String, Any}("options" => Dict{String, Any}("order" => 1, "irf" => 0, "nograph" => true, options...)))
            @test_logs (:warn, "simplex: Unknown option (NumgradEpsilon)!") match_mode = :any sx_quiet(() -> command())
            @test info[("optim_unknown", "lastwarn")] == "simplex: Unknown option (NumgradEpsilon)!"
            @test_throws "osr: optim: the value of TolX must be a number" sx_quiet(() -> command("optim_opt" => "''TolX'',''small''"))
            # the iterations are printed by default, as in MATLAB
            printed(options...) = join(sx_printed(() -> command("optim_opt" => "''MaxIter'',5", options...)), "\n")
            @test occursin("Simplex initialization...", printed("silent_optimizer" => false))
            @test !occursin("Simplex initialization...", printed("silent_optimizer" => true))
            @test !occursin("Simplex initialization...", printed("silent_optimizer" => false, "optim_opt" => "''MaxIter'',5,''verbosity'',0"))
        end
    end
    @testset "estimation" begin
        fixtures = sx_table("est_fixtures.csv", 3)
        traces = sx_traces("est_traces.csv", 2)
        info = sx_info("est_info.csv")
        @testset "MATLAB's searches with MATLAB's values" begin
            gap = maximum(sx_check_replay(fixtures, name, run, trace) for ((name, run), trace) in sort!(collect(traces); by = first))
            @printf("  %d searches of estimation, %d evaluations, with MATLAB's values: largest gap of the points %.1e\n", length(traces),
                    sum(length, values(traces)), gap)
        end
        files = [joinpath(SX_DIR, "..", f...) for f in (("sw2007", "sw2007_common.inc"), ("sw2007", "usmodel_data.csv"),
                                                        ("occbin_nkm", "NKM_common.inc"), ("occbin_nkm", "nkm_data.csv"))]
        @testset "$name" for (name, model, flags, options) in sx_cases("est_cases.txt")
            fx(object, q) = fixtures[(name, object, q)]
            text = read(joinpath(SX_DIR, model * ".mod"), String) * "\n"
            # the command itself, with its output
            line = ""
            command = "estimation($options, mh_replic=0, plot_priors=0, nograph);\n"
            outcome = sx_run(name, text; files = files) do context
                write(name * "_command.mod", text * command)
                printed = sx_printed(() -> (context = dynare(name * "_command.mod", "stoponerror")))
                line = only(filter(startswith("simplex: "), printed))
                ep = context.work.estimated_parameters
                perm = D.matlab_parameter_order(ep)
                @test join(D.matlab_parameter_name.(D.get_parameter_names(ep))[perm], ' ') == info[(name, "parameters")]
                r = context.results.model_results[1].estimation
                m = match(r"^simplex: (.*) \((\d+) iterations, (\d+) evaluations; minus log posterior (.*)\)$", line)
                @test m[1] == info[(name, "optim_message")]
                counts = [parse(Int, m[2]), parse(Int, m[3])]
                gap_mode = sx_gap(r.posterior_mode[perm], fx("mode", "x"))
                gap_value = sx_gap(parse(Float64, m[4]), only(fx("mode", "fval")))
                # hessian.m after the search, with the tolerances of ../hessian and ../newrat_sw2007: the Hessian at the mode, then
                # the standard deviations and the Laplace approximation where it is positive definite (elsewhere, a point that isn't
                # a mode, its inverse means nothing and MATLAB has no Laplace approximation)
                varobs = context.work.observed_variables
                u = D.Undated(typemin(Int))
                nobs = parse(Int, something(match(r"nobs=(\d+)", options), ["230"])[1])
                Y = D.get_transposed_data!(context, String(match(r"datafile='([^']*)'", options)[1]), D.EstimationOptions().data, varobs, u, u, nobs)
                n = length(perm)
                Hm = reshape(fx("mode", "hh"), n, n)
                H = D.dynare_hessian(D.bounded_minus_log_posterior(context, Y, varobs, D.mode_search_steady_state_start(context)),
                                     copy(r.posterior_mode))[perm, perm]
                @test isfinite.(H) == isfinite.(Hm) && isnan.(H) == isnan.(Hm)
                scale = [isfinite(h) ? sqrt(abs(h)) : 1.0 for h in diag(Hm)]
                finite = isfinite.(H) .& isfinite.(Hm)
                relative = [finite[i] ? abs(H[i] - Hm[i])/(scale*scale')[i] : 0.0 for i in CartesianIndices(H)]
                gap_hessian, worst = findmax(relative)
                # the difference of the values of the objective behind the largest gap (the steps of hessian.m)
                steps = max.(abs.(fx("mode", "x")), 0.1) .* eps()^(1/6)
                behind = abs(H[worst] - Hm[worst])*prod(steps[k] for k in Tuple(worst))/abs(only(fx("mode", "fval")))
                laplace = only(fx("mode", "laplace"))
                own_laplace = r.marginal_density["LaplaceApproximation"]
                @printf("  %-12s %s\n               iterations and evaluations %s (MATLAB %d, %d); gaps: mode %.1e, value %.1e, Hessian %.1e (entry %s: relative differences of the objective of %.0e); Laplace %.6f (MATLAB %.6f)\n",
                        name, m[1], counts, only(fx("info", "iterations")), only(fx("info", "funcCount")), gap_mode, gap_value, gap_hessian, Tuple(worst), behind, own_laplace, laplace)
                @test counts == [only(fx("info", "iterations")), only(fx("info", "funcCount"))]
                @test gap_mode <= SX_TOL
                @test gap_value <= SX_TOL
                name in SX_HESSIAN_BROKEN ? (@test_broken gap_hessian <= 1e-6) : (@test gap_hessian <= 1e-6)
                @test isnan(own_laplace) == isnan(laplace)
                if !isnan(laplace)
                    std = sqrt.(diag(reshape(fx("mode", "Variance"), n, n)))
                    @test maximum(abs.(r.posterior_mode_std[perm] .- std) ./ std) <= 1e-5
                    @test abs(own_laplace - laplace) <= 1e-4
                end
                trace = get(traces, (name, "1"), nothing)
                trace === nothing && return context
                # the search again, evaluation by evaluation, then the objective at MATLAB's points
                iperm = invperm(perm)
                f = D.newrat_objective(context, Y, varobs)
                g, points = sx_traced(D.simplex_objective(x -> f(x[iperm])))
                optim = match(r"optim=\((.*)\)", options)
                D.simplex_optimization_routine(g, fixtures[(name, "run1", "x0")], D.simplex_options_from_optim(optim === nothing ? "" : optim[1]))
                path = sx_path_gap(points, trace)
                values = 0.0
                for e in trace
                    value, info1, _, _ = f(e.x[iperm])
                    @test info1 == e.info1
                    values = max(values, sx_gap(value, e.value))
                end
                @printf("  %-12s %d evaluations: gaps: points %.1e, objective %.1e (%d points without solution)\n", "", length(trace), path, values,
                        count(e -> e.info1 != 0, trace))
                @test path <= SX_TOL
                @test values <= SX_TOL
                return context
            end
            @test outcome isa D.Context
            outcome isa D.Context || println("  $name: ", outcome isa Exception ? first(sprint(showerror, outcome), 400) : pp_last_error_message())
        end
    end
end
