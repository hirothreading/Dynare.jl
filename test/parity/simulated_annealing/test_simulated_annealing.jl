# Parity test: simulated annealing (src/estimation/simulated_annealing.jl), osr with opt_algo = 2 and estimation with mode_compute = 2,
# against MATLAB Dynare 7.2 (stock files), with MATLAB's random draws. Fixtures: make_fixtures.m and make_noise.m, run by run_matlab.sh; what is
# compared, the tolerances and the differences from MATLAB: README.md.
using Dynare
using Dynare.Printf: @printf
using LinearAlgebra
using Test
include(joinpath(@__DIR__, "..", "preprocessor_binary.jl"))   # PP_72, pp_last_error_message
include(joinpath(@__DIR__, "..", "measured_noise.jl"))        # the criterion for ill-conditioned points

const SA_DIR = @__DIR__
const SA_TOL = 1e-9            # |Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)
const SA_TOL_ANALYTIC = 1e-12  # the same on the analytic objectives

sa_lines(file) = [l for l in eachline(joinpath(SA_DIR, file)) if !startswith(l, "#") && !isempty(strip(l))]
sa_cases(file) = [String.(split(l, '|')) for l in sa_lines(file)]
sa_gap(x::Real, y::Real) = isequal(x, y) || x == y ? 0.0 : (g = abs(x - y)/max(1.0, abs(y)); isnan(g) ? Inf : g)
sa_gap(x, y) = length(x) == length(y) ? maximum(sa_gap(a, b) for (a, b) in zip(x, y); init = 0.0) : Inf
sa_quiet(f) = redirect_stdout(f, devnull)
sa_info(file) = Dict((String(f[2]), String(f[3])) => String(f[4]) for f in (split(l, ','; limit = 4) for l in sa_lines(file)))
sa_message(e) = e isa ErrorException ? e.msg : sprint(showerror, e)
sa_clean(s) = strip(replace(s, r"[\s,]+" => " "))

# rows "key1,...,keyn,values"
function sa_table(file, n)
    d = Dict{NTuple{n, String}, Vector{Float64}}()
    for l in sa_lines(file)
        f = split(l, ',')
        f[2] == "noise_status" && continue
        d[Tuple(String.(f[1:n]))] = parse.(Float64, f[n+1:end])
    end
    return d
end
# How far MATLAB's own searches move (make_noise.m), and the cases where the base run reproduces the fixtures
function sa_noise(file, fixtures, n)
    @test measured_noise_machine(joinpath(SA_DIR, file)) == measured_noise_machine(joinpath(SA_DIR, fixtures)) !== nothing
    ok = Set(String(f[1]) for f in (split(l, ',') for l in sa_lines(file)) if f[2] == "noise_status" && f[3] == "ok")
    return sa_table(file, n), ok
end
const SA_EVALUATION = @NamedTuple{number::Int, info1::Int, info4::Float64, value::Float64, x::Vector{Float64}}
# (case, or case and run) => some evaluations: number, codes, value, point
function sa_points(file, n)
    d = Dict{NTuple{n, String}, Vector{SA_EVALUATION}}()
    for l in sa_lines(file)
        f = split(l, ',')
        v = parse.(Float64, f[n+2:end])
        push!(get!(d, Tuple(String.(f[1:n])), SA_EVALUATION[]),
              (number = parse(Int, f[n+1]), info1 = Int(v[1]), info4 = v[2], value = v[3], x = v[4:end]))
    end
    return d
end
# an objective that keeps its points
function sa_traced(f)
    points = Vector{Float64}[]
    return x -> (push!(points, copy(x)); f(x)), points
end

# The searches part where rounding errors decide the comparison of two values: near the optimum the points that the search compares differ by about
# the temperature. Cause of the ill conditioning (listed by it, not by the result): the search goes on at temperatures below 1e-9*max(1, |value|).
const SA_COLD = 1e-9
# The value of a point is ill conditioned itself where a standard deviation is close to zero (Smets and Wouters: 0.02 for a mode of 0.4): minus the
# log posterior is then many times its value at the mode, about 1000. Cause, and rule: a value above this one.
const SA_NEAR_ZERO_VARIANCE = 1e4
sa_ill_conditioned(temperature, fval) = temperature < SA_COLD*max(1, abs(fval))
# the number of evaluations before the first temperature below that limit: n parameters, ns cycles, nt adjustments
function sa_warm_evaluations(o, n, fval)
    per_temperature = n*floor(Int, o.ns)*floor(Int, o.nt)
    t, k = o.initial_temperature, 0
    while !sa_ill_conditioned(t, fval) && k < 1000
        t *= o.rt
        k += 1
    end
    return 1 + k*per_temperature
end
# the largest gap from MATLAB's points among the first `last` ones, and the number of the last evaluation from which all agree
function sa_path(points, matlab, last; tolerance = SA_TOL)
    gap, common = 0.0, 0
    for e in matlab
        g = e.number <= length(points) ? sa_gap(points[e.number], e.x) : Inf
        e.number <= last && (gap = max(gap, g))
        g <= tolerance || break
        common = e.number
    end
    return gap, common
end

# the results of a search against MATLAB's: `groups[object] = (julia, matlab, move)`; the plain rule if the case isn't ill conditioned, and for
# the entries that MATLAB's own runs don't move. Prints the lines of the objects `show`, and of those that fail
function sa_check(name, listed, groups; tolerance = SA_TOL, show = keys(groups))
    for (object, (j, m, move)) in groups
        listed || (move = zero(move))
        io = IOBuffer()
        c = measured_noise_check("$name $object", j, m, move; plain = tolerance .* max.(1.0, abs.(m)), io = io)
        (listed && object in show || !c.ok) && print(String(take!(io)))
        @test c.ok
    end
end

#############################################################################################
# The analytic objectives of annealing_objective.m, the same operations in the same order
#############################################################################################
sa_absolute(a) = a < 0 ? -a : a
function sa_rosenbrock(x)
    f = 0.0
    for i in 1:length(x)-1
        a = x[i+1] - x[i]*x[i]
        b = 1 - x[i]
        f = f + 100*(a*a) + b*b
    end
    return f
end
function sa_quadratic(x)
    f = 0.0
    for i in eachindex(x)
        a = x[i] - i/4
        f = f + i*(a*a)
        i > 1 && (f = f + x[i-1]*x[i]/8)
    end
    return f
end
function sa_waves(x)
    f = 0.0
    for z in x
        a = z - 2*floor(z/2) - 1
        f = f + a*a*(1 + z*z/50) + z*z/100
    end
    return f
end
const SA_OBJECTIVES = Dict{String, Function}(
    "rosenbrock" => sa_rosenbrock,
    "quadratic" => x -> sa_quadratic(x) - 5,
    "kink" => x -> foldl((f, i) -> f + i*sa_absolute(x[i] - i/2), eachindex(x); init = 0.0),
    "waves" => sa_waves,
    "wall_inf" => x -> x[1] > 1 ? Inf : sa_quadratic(x),
    "wall_big" => x -> x[1] > 1 ? 1e8 : sa_quadratic(x),
    "wall_nan" => x -> x[1] > 1 ? NaN : sa_quadratic(x),
    "constant" => x -> 3.0,
    "steps" => x -> floor(4*sa_quadratic(x))/4)

# the options of replays.txt (fields of options_.saopt) as AnnealingOptions
const SA_FIELDS = ("neps" => :neps, "rt" => :rt, "MaxIter" => :maxiter, "TolFun" => :tolfun, "initial_temperature" => :initial_temperature,
                   "ns" => :ns, "nt" => :nt, "verbosity" => :verbosity, "step_length_c" => :step_length_c, "initial_step_length" => :initial_step_length)
function sa_options(text)
    o = Dict(String(k) => parse(Float64, v) for (k, v) in split.(split(text, ';'; keepempty = false), '='))
    @assert keys(o) ⊆ first.(SA_FIELDS)
    get!(o, "verbosity", 0.0)
    return Dynare.AnnealingOptions(; (f => o[k] for (k, f) in SA_FIELDS if haskey(o, k))..., summary = false)
end
# in the order of the fixtures
sa_options_vector(o) = Float64[getfield(o, f) for (k, f) in SA_FIELDS[1:8]]
sa_silent(o) = Dynare.AnnealingOptions(; (f => getfield(o, f) for (k, f) in SA_FIELDS if k != "verbosity")..., verbosity = 0, summary = false)

sa_printed(f) = mktemp() do file, io
    redirect_stdout(f, io)
    flush(io)
    return readlines(file)
end
const SA_OUTPUT = let d = Dict{String, Vector{String}}(), name = ""
    for l in Iterators.drop(eachline(joinpath(SA_DIR, "replay_output.txt")), 3)
        startswith(l, "=== ") ? (name = l[5:end]; d[name] = String[]) : push!(d[name], l)
    end
    d
end
# what is printed, without the number of blanks; numbers within the digits printed
function sa_same_output(julia, matlab)
    words(lines) = split(join(lines, '\n'))
    j, m = words(julia), words(matlab)
    length(j) == length(m) || return false
    return all(zip(j, m)) do (a, b)
        a == b && return true
        x, y = tryparse(Float64, a), tryparse(Float64, b)
        x !== nothing && y !== nothing && abs(x - y) <= 2e-4*max(abs(x), abs(y))
    end
end
# the next draw of a stream, without moving it
sa_next_rand(rng) = only(Dynare.matlab_rand(Dynare.MatlabTwister(copy(rng.mt), rng.mti), 1))
# the stream of a seed at the place where its next draw is `draw`
function sa_stream_at(seed, draw)
    rng = Dynare.MatlabTwister(seed)
    for _ in 1:10^5
        sa_next_rand(rng) == draw && return rng
        Dynare.matlab_rand(rng, 1)
    end
    error("the draw $draw isn't in the stream of the seed $seed")
end

#############################################################################################
# osr
#############################################################################################
# runs a model in a temporary folder, then f(context) there; returns the exception ([] when the preprocessor stops) if it stops
function sa_run(f, name, text, defines = String[]; files = ())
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
                sa_quiet(() -> dynare(name * ".mod", defines..., "stoponerror"))
            catch e
                e
            end
            return context isa Dynare.Context ? f(context) : context
        end
    end
end
sa_commands(case) = replace(case[5], "\\n" => "\n")
sa_osr_run(f, case; edit = identity) = sa_run(f, case[1], edit(read(joinpath(SA_DIR, "..", "osr", case[2] * ".mod"), String) * "\n" * sa_commands(case) * "\n"),
                                              split(case[3]))

# the state left by the commands, under the names of osr_fixtures.csv
function sa_osr_values(context)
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
function sa_osr_objective(context)
    order = context.results.model_results[1].stoch_simul.options_order
    options = Dynare.stoch_simul_options(context.workspaces[:stoch_simul_state].options; order = order)
    f = Dynare.osr_objective(context, options; order = order)
    return x -> sa_quiet(() -> f(x))
end

sa_last_run(fixtures, name) = maximum(parse(Int, k[2][4:end]) for k in keys(fixtures) if k[1] == name && startswith(k[2], "run"))

@testset verbose = true "simulated annealing (MATLAB Dynare 7.2)" begin
    D = Dynare
    @testset "the routine on analytic objectives" begin
        fixtures = sa_table("replays.csv", 2)
        matlab_points = sa_points("replay_points.csv", 1)
        info = sa_info("replay_info.csv")
        noise, measured = sa_noise("replay_noise.csv", "replays.csv", 2)
        for (name, objective, start, lower, upper, flags, options) in sa_cases("replays.txt")
            @testset "$name" begin
                fx(q) = fixtures[(name, q)]
                x0, lb, ub = (parse.(Float64, split(s)) for s in (start, lower, upper))
                @test x0 == fx("x0")
                o = sa_options(options)
                f, points = sa_traced(SA_OBJECTIVES[objective])
                rng = D.MatlabTwister(0)
                @test sa_next_rand(rng) == only(fx("first_rand"))
                r = nothing
                printed = sa_printed(() -> (r = D.simulated_annealing(f, x0, lb, ub, o; rng = rng)))
                fval = only(fx("fval"))
                listed = sa_ill_conditioned(only(fx("temperature")), fval)
                gap, common = sa_path(points, matlab_points[(name,)], sa_warm_evaluations(o, length(x0), fval); tolerance = SA_TOL_ANALYTIC)
                @printf("  %-18s %5d evaluations (MATLAB %5d), %5d accepted, %4d out of bounds; MATLAB's points up to evaluation %d%s\n", name, r.fcount,
                        only(fx("evaluations")), r.accepted, r.out_of_bounds, common, listed ? "; ill conditioned" : "")
                @test gap <= SA_TOL_ANALYTIC
                @test r.fcount == r.iterations == length(points)
                @test name in measured
                move(q) = noise[(name, q)]
                sa_check(name, listed, Dict("x" => (r.x, fx("x"), move("x")), "value" => ([r.fval], fx("fval"), move("fval")),
                                            "temperature" => ([r.temperature], fx("temperature"), move("temperature")),
                                            "step length" => (r.step_length, fx("step_length"), move("step_length")),
                                            "counts" => ([r.accepted, r.fcount, r.out_of_bounds, r.retcode],
                                                         [only(fx(q)) for q in ("accepted", "evaluations", "out_of_bounds", "exitflag")],
                                                         [only(move(q)) for q in ("accepted", "evaluations", "out_of_bounds", "exitflag")]));
                         tolerance = SA_TOL_ANALYTIC, show = ())
                # the same number of draws
                (!listed || only(move("next_rand")) == 0) && @test sa_next_rand(rng) == only(fx("next_rand"))
                @test r.message == info[(name, "message")]
                if 'o' in flags
                    # (dynare_minimize_objective.m prints the lines at the start, not the routine)
                    first_line = findfirst(l -> startswith(l, "initial x") || startswith(l, "Intermediate") || startswith(l, "Too many"), printed)
                    @test sa_same_output(printed[first_line:end], SA_OUTPUT[name])
                end
            end
        end
        @testset "where MATLAB prints a message and its caller stops" begin
            f = SA_OBJECTIVES["quadratic"]
            @test_throws "Initial condition out of bounds" D.simulated_annealing(f, [2.0, -1.0], [-1.0, -1.0], [1.0, 1.0], sa_options(""))
            @test_throws "The initial temperature is not positive" D.simulated_annealing(f, [2.0, -1.0], [-5.0, -5.0], [5.0, 5.0], sa_options("initial_temperature=0"))
        end
    end
    @testset "the keys of optim" begin
        all_keys = "''neps'',3,''rt'',0.2,''MaxIter'',3000,''TolFun'',1e-5,''verbosity'',2,''initial_temperature'',4,''ns'',5,''nt'',6,''step_length_c'',1,''initial_step_length'',0.3"
        o = D.annealing_options_from_optim(all_keys)
        @test sa_options_vector(o) == [3, 0.2, 3000, 1e-5, 4, 5, 6, 2] && o.step_length_c == 1 && o.initial_step_length == 0.3 && o.summary
        o = D.annealing_options_from_optim(all_keys; silent_optimizer = true)
        @test o.verbosity == 0 && !o.summary
        o = D.annealing_options_from_optim("")
        fx = sa_table("osr_fixtures.csv", 3)
        @test o.verbosity == only(fx[("basic", "run1", "options")][8:8])
        @test sa_options_vector(o)[1:7] == fx[("bounds_all", "run1", "options")][1:7]
        @test [o.initial_step_length, o.step_length_c] == fx[("bounds_all", "run1", "step_options")][[1, 3]]
        @test_logs (:warn, "simulated annealing: Unknown option (NumgradEpsilon)!") D.annealing_options_from_optim("''NumgradEpsilon'',1e-5")
        @test_throws "estimation: optim: the value of TolFun must be a number" D.annealing_options_from_optim("''TolFun'',''small''")
        @test_throws "the value of neps must be an integer" D.annealing_options_from_optim("''neps'',2.5")
        # estimation prints only when asked
        @test D.estimation_annealing_options("''MaxIter'',3").verbosity == 0 && !D.estimation_annealing_options("''verbosity'',0").summary
        @test D.estimation_annealing_options("''verbosity'',1").verbosity == 1
    end
    @testset "osr" begin
        fixtures = sa_table("osr_fixtures.csv", 3)
        matlab_points = sa_points("osr_points.csv", 2)
        info = sa_info("osr_info.csv")
        noise, measured = sa_noise("osr_noise.csv", "osr_fixtures.csv", 3)
        # the pinned preprocessor rejects osr with a planner_objective
        cases = [c for c in sa_cases("cases.txt") if PP_72 || !occursin('7', c[4])]
        @testset "$(case[1])" for case in filter(c -> info[(c[1], "failed")] == "0", cases)
            name = case[1]
            last_run = sa_last_run(fixtures, name)
            fx(q) = fixtures[(name, "run$last_run", q)]
            outcome = sa_osr_run(case) do context
                values = sa_osr_values(context)
                # a search that follows an ill-conditioned one starts from its end
                listed = any(sa_ill_conditioned(only(fixtures[(name, "run$k", "temperature")]), only(fixtures[(name, "run$k", "fval")])) for k in 1:last_run)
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
                o = context.results.model_results[1].osr.optimization_info
                sa_check(name, listed, groups; show = ("optim_param", "osr"))
                @test o.message == info[(name, "optim_message")]
                state = D.osr_state(context)
                options = D.osr_annealing_options(state)
                @test sa_options_vector(options) == fx("options")
                n = length(state.parameters)
                @test [fill(options.initial_step_length, n); fill(options.step_length_c, n)] == fx("step_options")
                lb, ub = D.annealing_bounds(state.bounds, n, D.current_huge_number(context))
                @test lb == fx("LB") && ub == fx("UB")
                # the stream after the command: MATLAB's draws, and as many
                listed || @test sa_next_rand(D.matlab_uniform_stream!(context)) == only(fx("next_rand"))
                @test context.results.model_results[1].stoch_simul.options_order == parse(Int, info[(name, "order")])
                # the last search again with MATLAB's draws from its start, then the objective at MATLAB's points
                matlab = matlab_points[(name, "$last_run")]
                f = sa_osr_objective(context)
                g, points = sa_traced(f)
                last_run > 1 && @test only(fx("first_rand")) == only(fixtures[(name, "run$(last_run - 1)", "next_rand")])
                rng = sa_stream_at(name == "seed" ? 7 : 0, only(fx("first_rand")))
                r = D.simulated_annealing(g, fx("x0"), lb, ub, sa_silent(options); rng = rng)
                gap, common = sa_path(points, matlab, sa_warm_evaluations(options, n, only(fx("fval"))))
                objective = penalty = 0.0
                for e in matlab
                    loss, info1, info4, _ = f(e.x)
                    @test info1 == e.info1
                    objective = max(objective, sa_gap(loss, e.value))
                    e.info1 == 0 || (penalty = max(penalty, sa_gap(info4, e.info4)))
                end
                @printf("  %-20s %5d evaluations (MATLAB %5d); last search: MATLAB's points up to evaluation %d; at %d of MATLAB's points: objective %.1e, penalty %.1e (%d without solution)%s\n",
                        name, o.funcCount, only(fixtures[(name, "osr", "funcCount")]), common, length(matlab), objective, penalty,
                        count(e -> e.info1 != 0, matlab), listed ? "; ill conditioned" : "")
                @test gap <= SA_TOL
                if !listed
                    @test [r.accepted, r.out_of_bounds] == [only(fx("accepted")), only(fx("out_of_bounds"))]
                end
                @test objective <= SA_TOL
                @test penalty <= SA_TOL
                return context
            end
            @test outcome isa D.Context
            outcome isa D.Context || println("  $name: ", outcome isa Exception ? first(sprint(showerror, outcome), 400) : pp_last_error_message())
        end
        @testset "MATLAB stops: $(case[1])" for case in filter(c -> info[(c[1], "failed")] == "1", cases)
            name = case[1]
            e = sa_osr_run(identity, case)
            println("  ", rpad(name, 22), first(sa_clean(sa_message(e)), 150))
            if name == "start_no_solution"
                # the search stays in the region without solution: the stoch_simul at the end stops
                @test e isa D.UnstableSystemException
                sa_osr_run(case; edit = s -> replace(s, r"\bosr\([^\n]*" => "")) do context
                    options = Dict{String, Any}("order" => 1, "irf" => 0, "silent_optimizer" => true, "osr.opt_algo" => 2, "optim_opt" => "''nt'',1,''ns'',2")
                    @test_throws D.UnstableSystemException sa_quiet(() -> D.osr!(context, Dict{String, Any}("options" => options)))
                    r = context.results.model_results[1].osr
                    fx(q) = fixtures[(name, "run1", q)]
                    @test r.error_indicator == 1 && r.objective_function == only(fx("fval")) == 1e8
                    @test sa_gap(collect(r.optim_params), fx("x")) <= SA_TOL
                    @test [r.optimization_info.funcCount, r.optimization_info.exitflag] == [only(fx(q)) for q in ("funcCount", "exitflag")]
                    return context
                end
            elseif name in ("start_outside", "temperature")
                # MATLAB prints the message and stops at the missing results of the routine
                @test occursin("simulated_annealing", info[(name, "message")])
                @test e isa ErrorException && occursin(name == "temperature" ? "The initial temperature is not positive" : "Initial condition out of bounds", e.msg)
            else
                @test e isa ErrorException && sa_clean(sa_message(e)) == info[(name, "message")]
            end
        end
        @testset "options" begin
            context = sa_osr_run(identity, only(c for c in cases if c[1] == "optim_unknown"))
            command(options...) = D.osr!(context, Dict{String, Any}("options" => Dict{String, Any}("order" => 1, "irf" => 0, "nograph" => true, options...)))
            @test_logs (:warn, "simulated annealing: Unknown option (NumgradEpsilon)!") match_mode = :any sa_quiet(() -> command())
            # MATLAB's text names another optimizer (pydynare #26)
            @test info[("optim_unknown", "lastwarn")] == "solveopt: Unknown option (NumgradEpsilon)!"
            @test_throws "osr: optim: the value of TolFun must be a number" sa_quiet(() -> command("optim_opt" => "''TolFun'',''small''"))
            # the temperatures are printed by default, as in MATLAB
            keys_ = "''MaxIter'',50,''ns'',2,''nt'',1"
            printed(options...) = join(sa_printed(() -> command("optim_opt" => keys_, options...)), "\n")
            @test occursin(r"Name:.*gammax0.*Intermediate results.*Accepted draws ="s, printed("silent_optimizer" => false))
            @test !occursin(r"Intermediate|draws", printed("silent_optimizer" => true))
            quiet = printed("silent_optimizer" => false, "optim_opt" => keys_*",''verbosity'',0")
            @test !occursin("Intermediate", quiet) && occursin("Accepted draws =", quiet)
            # bounds of another number of parameters
            D.osr_state(context).bounds = [0.0 1.0; 0.0 1.0]
            @test_throws "the bounds must be a matrix with 1 rows" sa_quiet(() -> command())
        end
    end
    @testset "estimation" begin
        fixtures = sa_table("est_fixtures.csv", 3)
        matlab_points = sa_points("est_points.csv", 2)
        info = sa_info("est_info.csv")
        noise, measured = sa_noise("est_noise.csv", "est_fixtures.csv", 3)
        point_noise = sa_table("est_point_noise.csv", 3)
        files = [joinpath(SA_DIR, "..", f...) for f in (("sw2007", "sw2007_common.inc"), ("sw2007", "usmodel_data.csv"),
                                                        ("occbin_nkm", "NKM_common.inc"), ("occbin_nkm", "nkm_data.csv"))]
        @testset "$name" for (name, model, flags, options) in sa_cases("est_cases.txt")
            @test info[(name, "failed")] == "0"
            last_run = sa_last_run(fixtures, name)
            fx(object, q) = fixtures[(name, object, q)]
            run_fx(q) = fx("run$last_run", q)
            text = read(joinpath(SA_DIR, "..", "simplex", model * ".mod"), String) * "\n"
            command = "estimation($options, mh_replic=0, plot_priors=0, nograph);\n"^last_run
            line = ""
            outcome = sa_run(name, text; files = files) do context
                write(name * "_command.mod", text * command)
                printed = sa_printed(() -> (context = dynare(name * "_command.mod", "stoponerror")))
                line = last(filter(startswith("simulated annealing: "), printed))
                @test !any(startswith("Intermediate"), printed)
                ep = context.work.estimated_parameters
                perm = D.matlab_parameter_order(ep)
                n = length(perm)
                @test join(D.matlab_parameter_name.(D.get_parameter_names(ep))[perm], ' ') == info[(name, "parameters")]
                r = context.results.model_results[1].estimation
                m = match(r"^simulated annealing: (.*) \((\d+) evaluations; minus log posterior (.*)\)$", line)
                @test m[1] == info[(name, "optim_message")]
                move(object, q) = noise[(name, object, q)]
                @test name in measured
                fval = only(fx("mode", "fval"))
                listed = sa_ill_conditioned(only(run_fx("temperature")), fval)
                # MATLAB's stream: its first draw is that of the seed 0, a second command goes on
                @test only(fx("run1", "first_rand")) == sa_next_rand(D.MatlabTwister(0))
                last_run == 2 && @test only(fx("run2", "first_rand")) == only(fx("run1", "next_rand"))
                listed || @test sa_next_rand(D.matlab_uniform_stream!(context)) == only(run_fx("next_rand"))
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
                sa_check(name, listed, Dict("mode" => (r.posterior_mode[perm], fx("mode", "x"), move("mode", "x")),
                                            "value" => ([parse(Float64, m[3])], fx("mode", "fval"), move("mode", "fval")),
                                            "counts" => ([parse(Float64, m[2])], fx("info", "funcCount"), move("info", "funcCount"))))
                # by its cause, second differences of a value of about 1000 over the square of the step: the criterion entry by entry
                # after every search (../cmaes_commands)
                @test measured_noise_check("$name Hessian", vec(H)[finite], vec(Hm)[finite], move("mode", "hh")[finite];
                                           plain = vec(1e-6 .* scale*scale')[finite]).ok
                @test isnan(own_laplace) == isnan(laplace)
                if !isnan(laplace)
                    std = sqrt.(diag(reshape(fx("mode", "Variance"), n, n)))
                    @test maximum(abs.(r.posterior_mode_std[perm] .- std) ./ std) <= 1e-5
                    @test abs(own_laplace - laplace) <= 1e-4
                end
                # the last search again, evaluation by evaluation, then the objective at MATLAB's points
                matlab = matlab_points[(name, "$last_run")]
                iperm = invperm(perm)
                f = D.newrat_objective(context, Y, varobs)
                g, points = sa_traced(x -> f(x[iperm]))
                optim = match(r"optim=\((.*)\)", options)
                search = D.estimation_annealing_options(replace(optim[1], "'" => "''"))
                lb, ub = D.annealing_bounds(hcat(D.mode_search_bounds(context)...)[perm, :], n, D.current_huge_number(context))
                # (prior_trunc: quantiles, which the two programs compute with other libraries)
                bounds_gap = max(sa_gap(lb, run_fx("LB")), sa_gap(ub, run_fx("UB")))
                @test occursin("prior_trunc", options) ? bounds_gap <= SA_TOL : bounds_gap == 0
                @test sa_options_vector(search)[1:7] == run_fx("options")[1:7]
                rng = sa_stream_at(0, only(run_fx("first_rand")))
                D.simulated_annealing(g, run_fx("x0"), lb, ub, search; rng = rng)
                gap, common = sa_path(points, matlab, sa_warm_evaluations(search, n, fval))
                values = 0.0
                for e in matlab
                    value, info1, _, _ = f(e.x[iperm])
                    @test info1 == e.info1
                    if e.value > SA_NEAR_ZERO_VARIANCE
                        @test measured_noise_check("$name, value at evaluation $(e.number)", value, e.value, get(point_noise, (name, "$last_run", "$(e.number)"), [0.0])[1]).ok
                    else
                        values = max(values, sa_gap(value, e.value))
                    end
                end
                @printf("  %-14s %s\n  %-14s MATLAB's points up to evaluation %d of %d; gap of the mode %.1e; objective at %d of MATLAB's points: %.1e (%d without solution)%s\n", name, line, "",
                        common, matlab[end].number, sa_gap(r.posterior_mode[perm], fx("mode", "x")), length(matlab), values, count(e -> e.info1 != 0, matlab), listed ? "; ill conditioned" : "")
                @test gap <= SA_TOL
                @test values <= SA_TOL
                return context
            end
            @test outcome isa D.Context
            outcome isa D.Context || println("  $name: ", outcome isa Exception ? first(sprint(showerror, outcome), 400) : pp_last_error_message())
        end
    end
end
