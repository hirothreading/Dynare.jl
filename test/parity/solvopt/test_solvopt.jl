# Parity test: SolvOpt (src/estimation/solvopt.jl), osr with opt_algo = 101 and estimation with mode_compute = 101, against MATLAB
# Dynare 7.2 (stock files). Fixtures: make_fixtures.m and make_noise.m, run by run_matlab.sh; what is compared, the tolerances and the
# differences from MATLAB: README.md.
using Dynare
using Dynare.Printf: @printf
using LinearAlgebra
using Test
include(joinpath(@__DIR__, "..", "preprocessor_binary.jl"))   # PP_72, pp_last_error_message
include(joinpath(@__DIR__, "..", "measured_noise.jl"))        # the criterion for ill-conditioned points

const SV_DIR = @__DIR__
const SV_TOL = 1e-9            # |Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)
const SV_TOL_ANALYTIC = 1e-12  # the same where only the routine is compared: the analytic objectives, MATLAB's searches with MATLAB's values

sv_lines(file) = [l for l in eachline(joinpath(SV_DIR, file)) if !startswith(l, "#") && !isempty(strip(l))]
sv_cases(file) = [String.(split(l, '|')) for l in sv_lines(file)]
sv_gap(x::Real, y::Real) = isequal(x, y) || x == y ? 0.0 : (g = abs(x - y)/max(1.0, abs(y)); isnan(g) ? Inf : g)
sv_gap(x, y) = length(x) == length(y) ? maximum(sv_gap(a, b) for (a, b) in zip(x, y); init = 0.0) : Inf
sv_quiet(f) = redirect_stdout(f, devnull)
sv_info(file) = Dict((String(f[2]), String(f[3])) => String(f[4]) for f in (split(l, ','; limit = 4) for l in sv_lines(file)))
sv_message(e) = e isa ErrorException ? e.msg : sprint(showerror, e)
sv_clean(s) = strip(replace(s, r"[\s,]+" => " "))

# rows "key1,...,keyn,values"
function sv_table(file, n)
    d = Dict{NTuple{n, String}, Vector{Float64}}()
    for l in sv_lines(file)
        f = split(l, ',')
        f[2] == "noise_status" && continue
        d[Tuple(String.(f[1:n]))] = parse.(Float64, f[n+1:end])
    end
    return d
end
# How far MATLAB's own searches move (make_noise.m), and the cases where the base run reproduces the fixtures
function sv_noise(file, fixtures, n)
    @test measured_noise_machine(joinpath(SV_DIR, file)) == measured_noise_machine(joinpath(SV_DIR, fixtures)) !== nothing
    ok = Set(String(f[1]) for f in (split(l, ',') for l in sv_lines(file)) if f[2] == "noise_status" && f[3] == "ok")
    return sv_table(file, n), ok
end
const SV_EVALUATION = @NamedTuple{info1::Int, info4::Float64, value::Float64, x::Vector{Float64}}
# (case, or case and run) => the evaluations in order
function sv_traces(file, n)
    d = Dict{NTuple{n, String}, Vector{SV_EVALUATION}}()
    for l in sv_lines(file)
        f = split(l, ',')
        v = parse.(Float64, f[n+2:end])
        t = get!(d, Tuple(String.(f[1:n])), SV_EVALUATION[])
        @assert parse(Int, f[n+1]) == length(t) + 1
        push!(t, (info1 = Int(v[1]), info4 = v[2], value = v[3], x = v[4:end]))
    end
    return d
end
# an objective that answers with MATLAB's evaluations, whatever the point, and the points asked for
function sv_replay(trace)
    points = Vector{Float64}[]
    return function (x)
        push!(points, copy(x))
        k = length(points)
        return k <= length(trace) ? trace[k].value : NaN
    end, points
end
function sv_traced(f)
    points = Vector{Float64}[]
    return x -> (push!(points, copy(x)); f(x)), points
end
# the largest gap between the points of a search and MATLAB's; Inf when their numbers differ
sv_path_gap(points, trace) = length(points) == length(trace) ? maximum(sv_gap(p, e.x) for (p, e) in zip(points, trace)) : Inf
# the number of points at the beginning that are MATLAB's within the tolerance
sv_common_path(points, trace) = something(findfirst(k -> sv_gap(points[k], trace[k].x) > SV_TOL, 1:min(length(points), length(trace))),
                                          min(length(points), length(trace)) + 1) - 1

#############################################################################################
# The analytic objectives of solvopt_objective.m, the same operations in the same order
#############################################################################################
sv_absolute(a) = a < 0 ? -a : a
function sv_rosenbrock(x)
    f = 0.0
    for i in 1:length(x)-1
        a = x[i+1] - x[i]*x[i]
        b = 1 - x[i]
        f = f + 100*(a*a) + b*b
    end
    return f
end
function sv_quadratic(x)
    f = 0.0
    for i in eachindex(x)
        a = x[i] - i/4
        f = f + i*(a*a)
        i > 1 && (f = f + x[i-1]*x[i]/8)
    end
    return f
end
function sv_scales(x)
    f, s = 0.0, 1.0
    for i in eachindex(x)
        a = x[i] - i
        f = f + s*(a*a)
        s = s*1000
    end
    return f
end
function sv_corner(x)
    f = -Inf
    for i in eachindex(x)
        f = max(f, x[i] - 1, -(x[i] - 1)*i)
    end
    return f
end
function sv_waves(x)
    f = 0.0
    for z in x
        a = z - 2*floor(z/2) - 1
        f = f + a*a*(1 + z*z/50) + z*z/100
    end
    return f
end
const SV_OBJECTIVES = Dict{String, Function}(
    "rosenbrock" => sv_rosenbrock,
    "quadratic" => x -> sv_quadratic(x) - 5,
    "scales" => sv_scales,
    "kink" => x -> foldl((f, i) -> f + i*sv_absolute(x[i] - i/2), eachindex(x); init = 0.0),
    "ravine" => x -> sv_absolute(x[1] - 1) + 1000*sv_absolute(x[2] - x[1]*x[1]),
    "corner" => sv_corner,
    "wall_inf" => x -> x[1] > 1 ? Inf : sv_quadratic(x),
    "wall_big" => x -> x[1] > 1 ? 1e8 : sv_quadratic(x),
    "wall_nan" => x -> x[1] > 1 ? NaN : sv_quadratic(x),
    "cliff" => x -> x[1] > 1 ? Inf : sv_quadratic(x[2:end]) - x[1],
    "cliff_far" => x -> x[1] > 50 ? NaN : sv_quadratic(x[2:end]) - 3*x[1],
    "waves" => sv_waves,
    "stripes" => x -> (a = x[1] - floor(x[1]); sv_quadratic(x) - (a < 0.25 ? 3.0 : 0.0)),
    "unused" => x -> sv_quadratic(x[1:end-1]),
    "plateau" => x -> (f = sv_quadratic(x[1:end-1]) + 1; a = sv_absolute(x[end]); a < 0.9 ? f - (0.9 - a) : f),
    "flat" => x -> foldl((f, z) -> (a = z - 1; f + (a*a)*(a*a)/1000000), x; init = 0.0),
    "tub" => x -> foldl((f, z) -> (a = sv_absolute(z - 1) - 0.5; a > 0 ? f + a*a : f), x; init = 0.0),
    "constant" => x -> 3.0,
    "descent" => x -> x[1] > 1000 ? -Inf : -x[1] - x[2],
    "steps" => x -> floor(16*sv_rosenbrock(x))/16)

# the options of replays.txt (fields of options_.solveopt) as SolvoptOptions
const SV_FIELDS = ("TolX" => :tolx, "TolFun" => :tolfun, "MaxIter" => :maxiter, "SpaceDilation" => :space_dilation,
                   "LBGradientStep" => :lb_gradient_step, "verbosity" => :verbosity)
function sv_options(text; kwargs...)
    o = Dict(String(k) => parse(Float64, v) for (k, v) in split.(split(text, ';'; keepempty = false), '='))
    @assert keys(o) ⊆ first.(SV_FIELDS)
    return Dynare.SolvoptOptions(; (f => o[k] for (k, f) in SV_FIELDS if haskey(o, k))..., kwargs...)
end
# in the order of the fixtures
sv_options_vector(o) = [getfield(o, f) for (k, f) in SV_FIELDS]
sv_silent(o) = Dynare.SolvoptOptions(o.tolx, o.tolfun, o.maxiter, o.space_dilation, o.lb_gradient_step, -1.0)

sv_printed(f) = mktemp() do file, io
    redirect_stdout(f, io)
    flush(io)
    return readlines(file)
end
const SV_OUTPUT = let d = Dict{String, Vector{String}}(), name = ""
    for l in Iterators.drop(eachline(joinpath(SV_DIR, "replay_output.txt")), 3)
        startswith(l, "=== ") ? (name = l[5:end]; d[name] = String[]) : push!(d[name], l)
    end
    d
end

#############################################################################################
# osr
#############################################################################################
# runs a model in a temporary folder, then f(context) there; returns the exception ([] when the preprocessor stops) if it stops
function sv_run(f, name, text, defines = String[]; files = ())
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
                sv_quiet(() -> dynare(name * ".mod", defines..., "stoponerror"))
            catch e
                e
            end
            return context isa Dynare.Context ? f(context) : context
        end
    end
end
sv_osr_run(f, case; edit = identity) = sv_run(f, case[1], edit(read(joinpath(SV_DIR, "..", "osr", case[2] * ".mod"), String) * "\n" * case[5] * "\n"),
                                              split(case[3]))

# the state left by the commands, under the names of osr_fixtures.csv
function sv_osr_values(context)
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
function sv_osr_objective(context)
    order = context.results.model_results[1].stoch_simul.options_order
    options = Dynare.stoch_simul_options(context.workspaces[:stoch_simul_state].options; order = order)
    f = Dynare.osr_objective(context, options; order = order)
    return x -> sv_quiet(() -> f(x))
end

# Ill conditioned (measured-noise criterion, ../measured_noise.jl), one cause for all: the gradients of SolvOpt are differences over steps of 2e-10, so
# that a rounding error of the value (or of a point) moves them by the error divided by 2e-10, and the search amplifies it. Every search
# that makes a step is listed, whatever it gives on one machine; the cases below stop before the first step.
const SV_NO_STEP = ("start_big", "start_inf", "start_nan", "gradient_inf", "gradient_nan", "constant", "steps", "unit_root_weighted", "start_no_solution")

# The end that misses the criterion, @test_broken: planner_costpush, whose optimum is at infinity (phi_y is 269 at MATLAB's end, 5e10 at that of one of
# its perturbed runs, 3e12 here; the loss of MATLAB's runs moves by 1.4e-3). The search ends where rounding makes the gradient zero or small.
# planner_costpush_iter tests the same model before that.
const SV_BROKEN = ("planner_costpush",)

# The Hessian after 10 iterations on the 36 parameters, far from the mode, @test_broken: the search ends at another point than MATLAB's (parameters
# 2.5e-5 apart, within the criterion), where a few of the 1296 entries differ by more than 10 times what MATLAB's 4 perturbed runs move them (2 entries on
# x86_64 under Julia 1.13 and on arm64 under Julia 1.12, with or without bounds checking, 3 on x86_64 under Julia 1.10). On arm64 under Julia 1.13 (1.13.6,
# with or without bounds checking) the search ends where all 1296 meet the criterion: no mark there.
const SV_HESSIAN_BROKEN = Sys.ARCH == :aarch64 && VERSION >= v"1.13" ? () : ("sw_all_iter",)

# the results of a search against MATLAB's: `groups[object] = (julia, matlab, move)`. An entry that MATLAB's own runs don't move keeps the
# plain rule. Prints the lines of the objects `show`, and of those that fail
function sv_check(name, groups; tolerance = SV_TOL, show = keys(groups))
    passed = Bool[]
    for (object, (j, m, move)) in groups
        name in SV_NO_STEP && (move = zero(move))
        # (equal infinite values)
        finite = [!(isinf(b) && a == b) for (a, b) in zip(j, m)]
        j, m, move = j[finite], m[finite], move[finite]
        io = IOBuffer()
        c = measured_noise_check("$name $object", j, m, move; plain = tolerance .* max.(1.0, abs.(m)), io = io)
        (object in show || !c.ok) && print(String(take!(io)))
        push!(passed, c.ok)
        name in SV_BROKEN || @test c.ok
    end
    name in SV_BROKEN && @test_broken all(passed)
end

# MATLAB's search again, with MATLAB's value at each point that the routine asks for: the same points, plain and tight tolerance
function sv_check_replay(fixtures, name, run, trace)
    fx(q) = fixtures[(name, "run$run", q)]
    o = fx("options")
    options = Dynare.SolvoptOptions(o[1], o[2], o[3], o[4], o[5], -1)
    f, points = sv_replay(trace)
    r = Dynare.solvopt(f, fx("x0"), options)
    gap = sv_path_gap(points, trace)
    gap <= SV_TOL_ANALYTIC || println("    $name, run $run: gap $gap")
    @test gap <= SV_TOL_ANALYTIC
    @test sv_gap(r.x, fx("x")) <= SV_TOL_ANALYTIC && r.fval == only(fx("fval"))
    @test [r.iterations, r.fcount, r.retcode] == [only(fx("iterations")), only(fx("funcCount")), min(only(fx("exitflag")), 1)]
    return gap
end
sv_last_run(fixtures, name) = maximum(parse(Int, k[2][4:end]) for k in keys(fixtures) if k[1] == name && startswith(k[2], "run"))

@testset verbose = true "solvopt (MATLAB Dynare 7.2)" begin
    D = Dynare
    @testset "the routine on analytic objectives" begin
        fixtures = sv_table("replays.csv", 2)
        traces = sv_traces("replay_traces.csv", 1)
        info = sv_info("replay_info.csv")
        noise, measured = sv_noise("replay_noise.csv", "replays.csv", 2)
        for (name, objective, start, flags, options) in sv_cases("replays.txt")
            @testset "$name" begin
                fx(q) = fixtures[(name, q)]
                trace = traces[(name,)]
                x0 = parse.(Float64, split(start))
                @test x0 == fx("x0")
                flag = only(fx("exitflag"))
                matlab_counts = [only(fx("iterations")), only(fx("evaluations")), min(flag, 1)]
                # Julia's routine gets MATLAB's values
                f, points = sv_replay(trace)
                r = nothing
                printed = sv_printed(() -> (r = D.solvopt(f, x0, sv_options(options))))
                gap = sv_path_gap(points, trace)
                @test gap <= SV_TOL_ANALYTIC
                @test sv_gap(r.x, fx("x")) <= SV_TOL_ANALYTIC
                @test isequal(r.fval, only(fx("fval")))
                @test [r.iterations, r.fcount, r.retcode] == matlab_counts
                @test r.message == info[(name, "message")]
                'o' in flags && @test rstrip.(printed) == rstrip.(SV_OUTPUT[name])
                # its own values
                f, own_points = sv_traced(SV_OBJECTIVES[objective])
                own = D.solvopt(f, x0, sv_silent(sv_options(options)))
                @printf("  %-20s %5d evaluations: largest gap of the points %.1e with MATLAB's values; with its own the first %d points of %d are MATLAB's\n",
                        name, length(trace), gap, sv_common_path(own_points, trace), length(own_points))
                @test name in measured
                move(q) = noise[(name, q)]
                sv_check(name, Dict("x" => (own.x, fx("x"), move("x")), "value" => ([own.fval], fx("fval"), move("fval")),
                                    "counts" => ([own.iterations, own.fcount, own.retcode], matlab_counts,
                                                 [only(move("iterations")), only(move("evaluations")), only(move("exitflag"))]));
                         tolerance = SV_TOL_ANALYTIC, show = ())
                only(move("exitflag")) == 0 && @test own.message == info[(name, "message")]
            end
        end
        @testset "one parameter" begin
            message = info[("one_param", "printed")]
            @test startswith(message, "SolvOpt error: Argument X has to be a row or column vector of dimension > 1.")
            e = try D.solvopt(x -> x[1]^2, [1.0]) catch e; e end
            @test e isa ErrorException && startswith(message, e.msg)
        end
    end
    @testset "the keys of optim" begin
        all_keys = "''TolX'',1e-3,''TolFun'',1e-4,''MaxIter'',40,''SpaceDilation'',3,''LBGradientStep'',1e-6,''verbosity'',2"
        @test sv_options_vector(D.solvopt_options_from_optim(all_keys)) == [1e-3, 1e-4, 40, 3, 1e-6, 2]
        @test D.solvopt_options_from_optim(all_keys; silent_optimizer = true).verbosity == -1
        @test sv_options_vector(D.solvopt_options_from_optim("")) == sv_table("osr_fixtures.csv", 3)[("basic", "run1", "options")]
        @test_logs (:warn, "solveopt: Unknown option (NumgradEpsilon)!") D.solvopt_options_from_optim("''NumgradEpsilon'',1e-5")
        @test_throws "estimation: optim: the value of TolX must be a number" D.solvopt_options_from_optim("''TolX'',''small''")
        # estimation prints only when asked
        @test D.estimation_solvopt_options("''MaxIter'',3").verbosity == -1 && D.estimation_solvopt_options("''verbosity'',1").verbosity == 1
    end
    @testset "osr" begin
        fixtures = sv_table("osr_fixtures.csv", 3)
        traces = sv_traces("osr_traces.csv", 2)
        info = sv_info("osr_info.csv")
        noise, measured = sv_noise("osr_noise.csv", "osr_fixtures.csv", 3)
        @testset "MATLAB's searches with MATLAB's values" begin
            gap = maximum(sv_check_replay(fixtures, name, run, trace) for ((name, run), trace) in sort!(collect(traces); by = first))
            @printf("  %d searches of osr, %d evaluations, with MATLAB's values: largest gap of the points %.1e\n", length(traces),
                    sum(length, values(traces)), gap)
        end
        # the pinned preprocessor rejects osr with a planner_objective
        cases = [c for c in sv_cases("cases.txt") if PP_72 || !occursin('7', c[4])]
        @testset "$(case[1])" for case in filter(c -> info[(c[1], "failed")] == "0", cases)
            name = case[1]
            last_run = sv_last_run(fixtures, name)
            run = "run$last_run"
            outcome = sv_osr_run(case) do context
                values = sv_osr_values(context)
                groups = Dict{String, NTuple{3, Vector{Float64}}}()
                @test name in measured
                for ((c, object, x), y) in fixtures
                    (c != name || startswith(object, "run")) && continue
                    # the pinned preprocessor doesn't add this parameter for osr with optim_weights
                    !PP_72 && x == "optimal_policy_discount_factor" && continue
                    @test haskey(values, (object, x))
                    push!.(get!(() -> (Float64[], Float64[], Float64[]), groups, object),
                           (get(values, (object, x), NaN), only(y), only(noise[(name, object, x)])))
                end
                sv_check(name, groups; show = ("optim_param", "osr"))
                o = context.results.model_results[1].osr.optimization_info
                only(noise[(name, "osr", "exitflag")]) == 0 && @test o.message == info[(name, "optim_message")]
                options = D.osr_solvopt_options(D.osr_state(context))
                @test sv_options_vector(options) == fixtures[(name, run, "options")]
                @test context.results.model_results[1].stoch_simul.options_order == parse(Int, info[(name, "order")])
                # the last search again, evaluation by evaluation, then the objective at MATLAB's points
                trace = traces[(name, "$last_run")]
                # (the parameters that an earlier command of the file has chosen: MATLAB's)
                for (i, p) in enumerate(String.(D.get_parameter(context.symboltable)))
                    haskey(fixtures, (name, "param", p)) && (context.work.params[i] = only(fixtures[(name, "param", p)]))
                end
                f = sv_osr_objective(context)
                g, points = sv_traced(f)
                D.solvopt(g, fixtures[(name, run, "x0")], sv_silent(options))
                objective = penalty = 0.0
                for e in trace
                    loss, info1, info4, _ = f(e.x)
                    @test info1 == e.info1
                    objective = max(objective, sv_gap(loss, e.value))
                    e.info1 == 0 || (penalty = max(penalty, sv_gap(info4, e.info4)))
                end
                @printf("  %-20s %3d iterations (MATLAB %d), %4d evaluations (%d), %s\n  %-20s last search: the first %d points of %d are MATLAB's; at MATLAB's points: objective %.1e, penalty %.1e (%d without solution)\n",
                        name, o.iterations, only(fixtures[(name, "osr", "iterations")]), o.funcCount, only(fixtures[(name, "osr", "funcCount")]),
                        o.message, "", sv_common_path(points, trace), length(points), objective, penalty, count(e -> e.info1 != 0, trace))
                @test objective <= SV_TOL
                @test penalty <= SV_TOL
                return context
            end
            @test outcome isa D.Context
            outcome isa D.Context || println("  $name: ", outcome isa Exception ? first(sprint(showerror, outcome), 400) : pp_last_error_message())
        end
        @testset "MATLAB stops: $(case[1])" for case in filter(c -> info[(c[1], "failed")] == "1", cases)
            name = case[1]
            e = sv_osr_run(identity, case)
            println("  ", rpad(name, 20), first(sv_clean(sv_message(e)), 150))
            if name == "start_no_solution"
                # the gradient is zero in the region without solution: no step, and the stoch_simul at the end stops
                @test e isa D.UnstableSystemException
                sv_osr_run(case; edit = s -> replace(s, r"\bosr\([^\n]*" => "")) do context
                    options = Dict{String, Any}("order" => 1, "irf" => 0, "silent_optimizer" => true, "osr.opt_algo" => 101)
                    @test_throws D.UnstableSystemException sv_quiet(() -> D.osr!(context, Dict{String, Any}("options" => options)))
                    r = context.results.model_results[1].osr
                    fx(q) = fixtures[(name, "run1", q)]
                    @test r.error_indicator == 1 && r.objective_function == only(fx("fval")) == 1e8
                    @test collect(r.optim_params) == fx("x")
                    @test [r.optimization_info.iterations, r.optimization_info.funcCount, r.optimization_info.exitflag] ==
                          [only(fx(q)) for q in ("iterations", "funcCount", "exitflag")]
                    @test r.optimization_info.message == info[(name, "run1_message")]
                    return context
                end
            elseif name == "one_param"
                # MATLAB prints the message of SolvOpt and stops at the missing results of the routine (pydynare #975)
                @test e isa ErrorException && startswith(e.msg, "SolvOpt error: Argument X has to be a row or column vector of dimension > 1.")
                @test occursin("solvopt", info[(name, "message")])
            else
                @test e isa ErrorException && sv_clean(sv_message(e)) == info[(name, "message")]
            end
        end
        @testset "options" begin
            context = sv_osr_run(identity, only(c for c in cases if c[1] == "optim_unknown"))
            command(options...) = D.osr!(context, Dict{String, Any}("options" => Dict{String, Any}("order" => 1, "irf" => 0, "nograph" => true, options...)))
            @test_logs (:warn, "solveopt: Unknown option (NumgradEpsilon)!") match_mode = :any sv_quiet(() -> command())
            @test info[("optim_unknown", "lastwarn")] == "solveopt: Unknown option (NumgradEpsilon)!"
            @test_throws "osr: optim: the value of TolX must be a number" sv_quiet(() -> command("optim_opt" => "''TolX'',''small''"))
            # the iterations are printed by default, as in MATLAB
            printed(options...) = join(sv_printed(() -> command("optim_opt" => "''MaxIter'',5", options...)), "\n")
            @test occursin("Iter.#", printed("silent_optimizer" => false))
            @test !occursin(r"Iter.#|SolvOpt", printed("silent_optimizer" => true))
            quiet = printed("silent_optimizer" => false, "optim_opt" => "''MaxIter'',5,''verbosity'',0")
            @test !occursin("Iter.#", quiet) && occursin("Iterations limit exceeded.", quiet)
        end
    end
    @testset "estimation" begin
        fixtures = sv_table("est_fixtures.csv", 3)
        traces = sv_traces("est_traces.csv", 2)
        info = sv_info("est_info.csv")
        noise, measured = sv_noise("est_noise.csv", "est_fixtures.csv", 3)
        @testset "MATLAB's searches with MATLAB's values" begin
            gap = maximum(sv_check_replay(fixtures, name, run, trace) for ((name, run), trace) in sort!(collect(traces); by = first))
            @printf("  %d searches of estimation, %d evaluations, with MATLAB's values: largest gap of the points %.1e\n", length(traces),
                    sum(length, values(traces)), gap)
        end
        files = [joinpath(SV_DIR, "..", f...) for f in (("sw2007", "sw2007_common.inc"), ("sw2007", "usmodel_data.csv"),
                                                        ("occbin_nkm", "NKM_common.inc"), ("occbin_nkm", "nkm_data.csv"))]
        @testset "$name" for (name, model, flags, options) in sv_cases("est_cases.txt")
            fx(object, q) = fixtures[(name, object, q)]
            local_model = joinpath(SV_DIR, model * ".mod")
            text = read(isfile(local_model) ? local_model : joinpath(SV_DIR, "..", "simplex", model * ".mod"), String) * "\n"
            line = ""
            outcome = sv_run(name, text; files = files) do context
                write(name * "_command.mod", text * "estimation($options, mh_replic=0, plot_priors=0, nograph);\n")
                if info[(name, "failed")] == "1"
                    # one parameter
                    e = try sv_quiet(() -> dynare(name * "_command.mod", "stoponerror")) catch e; e end
                    @test e isa ErrorException && startswith(e.msg, "SolvOpt error: Argument X has to be a row or column vector of dimension > 1.")
                    @test occursin("solvopt", info[(name, "message")])
                    return context
                end
                # the command itself, with its output
                printed = sv_printed(() -> (context = dynare(name * "_command.mod", "stoponerror")))
                line = only(filter(startswith("solvopt: "), printed))
                @test !any(startswith("Iter.#"), printed)
                ep = context.work.estimated_parameters
                perm = D.matlab_parameter_order(ep)
                n = length(perm)
                @test join(D.matlab_parameter_name.(D.get_parameter_names(ep))[perm], ' ') == info[(name, "parameters")]
                r = context.results.model_results[1].estimation
                m = match(r"^solvopt: (.*) \((\d+) iterations, (\d+) evaluations; minus log posterior (.*)\)$", line)
                move(object, q) = noise[(name, object, q)]
                @test name in measured
                only(move("info", "exitflag")) == 0 && @test m[1] == info[(name, "optim_message")]
                # hessian.m after the search, with the tolerances of ../hessian and ../newrat_sw2007: the Hessian at the mode, then the standard
                # deviations and the Laplace approximation where it is positive definite
                varobs = context.work.observed_variables
                u = D.Undated(typemin(Int))
                nobs = parse(Int, something(match(r"nobs=(\d+)", options), ["230"])[1])
                Y = D.get_transposed_data!(context, String(match(r"datafile='([^']*)'", options)[1]), D.EstimationOptions().data, varobs, u, u, nobs)
                Hm = reshape(fx("mode", "hh"), n, n)
                H = D.dynare_hessian(D.bounded_minus_log_posterior(context, Y, varobs, D.mode_search_steady_state_start(context)),
                                     copy(r.posterior_mode))[perm, perm]
                @test isfinite.(H) == isfinite.(Hm) && isnan.(H) == isnan.(Hm)
                scale = [isfinite(h) ? sqrt(abs(h)) : 1.0 for h in diag(Hm)]
                finite = findall(isfinite, vec(Hm))
                laplace = only(fx("mode", "laplace"))
                own_laplace = r.marginal_density["LaplaceApproximation"]
                sv_check(name, Dict("mode" => (r.posterior_mode[perm], fx("mode", "x"), move("mode", "x")),
                                    "value" => ([parse(Float64, m[4])], fx("mode", "fval"), move("mode", "fval")),
                                    "counts" => ([parse(Float64, m[2]), parse(Float64, m[3])], [only(fx("info", q)) for q in ("iterations", "funcCount")],
                                                 [only(move("info", q)) for q in ("iterations", "funcCount")])))
                entries = zip(vec(H)[finite], vec(Hm)[finite], move("mode", "hh")[finite], vec(1e-6 .* scale*scale')[finite])
                hessian = measured_noise_check("$name Hessian", (collect(getindex.(entries, k)) for k in 1:3)...; plain = collect(getindex.(entries, 4)))
                if name in SV_HESSIAN_BROKEN
                    println("  $name Hessian: ", count(e -> !measured_noise_check("", e[1:3]...; plain = e[4], io = devnull).ok, entries), " entries of ",
                            length(entries), " miss the criterion")
                    @test_broken hessian.ok
                else
                    @test hessian.ok
                end
                @test isnan(own_laplace) == isnan(laplace)
                if !isnan(laplace)
                    std = sqrt.(diag(reshape(fx("mode", "Variance"), n, n)))
                    own_std = r.posterior_mode_std[perm]
                    @test measured_noise_check("$name standard deviations", own_std, std, move("mode", "std"); plain = 1e-5 .* std).ok
                    @test measured_noise_check("$name Laplace", own_laplace, laplace, only(move("mode", "laplace")); plain = 1e-4).ok
                end
                # the search again, evaluation by evaluation, then the objective at MATLAB's points
                trace = traces[(name, "1")]
                iperm = invperm(perm)
                f = D.newrat_objective(context, Y, varobs)
                g, points = sv_traced(x -> f(x[iperm]))
                o = fx("run1", "options")
                D.solvopt(g, fx("run1", "x0"), D.SolvoptOptions(o[1], o[2], o[3], o[4], o[5], -1))
                values = 0.0
                for e in trace
                    value, info1, _, _ = f(e.x[iperm])
                    @test info1 == e.info1
                    values = max(values, sv_gap(value, e.value))
                end
                @printf("  %-12s %s\n  %-12s the first %d points of %d are MATLAB's; objective at MATLAB's %d points: %.1e (%d without solution)\n", name, line, "",
                        sv_common_path(points, trace), length(points), length(trace), values, count(e -> e.info1 != 0, trace))
                @test values <= SV_TOL
                return context
            end
            @test outcome isa D.Context
            outcome isa D.Context || println("  $name: ", outcome isa Exception ? first(sprint(showerror, outcome), 400) : pp_last_error_message())
        end
    end
end
