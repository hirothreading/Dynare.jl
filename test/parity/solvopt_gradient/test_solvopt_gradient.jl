# Parity test: SolvOpt with an analytic gradient (src/estimation/solvopt.jl): osr with opt_algo = 101 and estimation with mode_compute = 101, both with
# analytic_derivation, and method_of_moments (GMM, order 1) with mode_compute = 101 and analytic_jacobian, against MATLAB Dynare 7.2 (stock files). Fixtures:
# make_fixtures.m and make_noise.m, run by run_matlab.sh; what is compared, the tolerances and the differences from MATLAB: README.md.
using Dynare
using Dynare.Printf: @printf
using LinearAlgebra
using Test
include(joinpath(@__DIR__, "..", "preprocessor_binary.jl"))   # PP_72, pp_last_error_message
include(joinpath(@__DIR__, "..", "measured_noise.jl"))        # the criterion for ill-conditioned points

const SG_DIR = @__DIR__
const SG_PARITY = dirname(SG_DIR)
const SG_TOL = 1e-9            # |Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)
const SG_TOL_GRADIENT = 1e-7   # the analytic gradients of estimation and osr, as ../analytic_derivation

sg_lines(file) = [l for l in eachline(joinpath(SG_DIR, file)) if !startswith(l, "#") && !isempty(strip(l))]
sg_cases(file) = [String.(split(l, '|')) for l in sg_lines(file)]
sg_gap(x::Real, y::Real) = isequal(x, y) || x == y ? 0.0 : (g = abs(x - y)/max(1.0, abs(y)); isnan(g) ? Inf : g)
sg_gap(x, y) = length(x) == length(y) ? maximum(sg_gap(a, b) for (a, b) in zip(x, y); init = 0.0) : Inf
sg_quiet(f) = redirect_stdout(f, devnull)
sg_info(file) = Dict((String(f[2]), String(f[3])) => String(f[4]) for f in (split(l, ','; limit = 4) for l in sg_lines(file)))
sg_message(e) = e isa ErrorException ? e.msg : sprint(showerror, e)
sg_clean(s) = strip(replace(s, r"[\s,]+" => " "))
sg_printed(f) = mktemp() do file, io
    redirect_stdout(f, io)
    flush(io)
    return readlines(file)
end

# (case, object, name) => values
function sg_table(file)
    d = Dict{NTuple{3, String}, Vector{Float64}}()
    for l in sg_lines(file)
        f = split(l, ',')
        f[2] == "noise_status" && continue
        d[Tuple(String.(f[1:3]))] = parse.(Float64, f[4:end])
    end
    return d
end
# How far MATLAB's own searches move (make_noise.m), measured on the machine of the fixtures, and the cases where the base run reproduces the fixtures
function sg_noise(section)
    noise, fixtures = joinpath(SG_DIR, section*"_noise.csv"), joinpath(SG_DIR, section*"_fixtures.csv")
    @assert measured_noise_machine(noise) == measured_noise_machine(fixtures) !== nothing
    measured = Set(String(split(l, ',')[1]) for l in sg_lines(section*"_noise.csv") if occursin(",noise_status,ok", l))
    return sg_table(section*"_noise.csv"), measured
end

# MATLAB's evaluations: kind 1, solvopt.m asks for the value alone, 2, for the gradient (the first evaluation: for both)
const SG_EVALUATION = @NamedTuple{kind::Int, info1::Int, info4::Float64, value::Float64, x::Vector{Float64}, gradient::Vector{Float64}}
function sg_traces(file)
    d = Dict{Tuple{String, Int}, Vector{SG_EVALUATION}}()
    for l in sg_lines(file)
        f = split(l, ',')
        v = parse.(Float64, f[4:end])
        t = get!(d, (String(f[1]), parse(Int, f[2])), SG_EVALUATION[])
        @assert parse(Int, f[3]) == length(t) + 1
        kind = Int(v[1])
        n = kind == 2 ? (length(v) - 4) ÷ 2 : length(v) - 4
        push!(t, (kind = kind, info1 = Int(v[2]), info4 = v[3], value = v[4], x = v[5:4+n], gradient = v[5+n:end]))
    end
    return d
end

# MATLAB's search again: an objective and a gradient that answer with MATLAB's evaluations, whatever the point; the routine must ask for a value where solvopt.m
# does and for a gradient where solvopt.m does, at the same points
function sg_replay(trace)
    # the first evaluation of MATLAB gives the value and the gradient; without a value the routine stops before it uses the gradient
    expected = [(1, trace[1])]
    isfinite(trace[1].value) && push!(expected, (2, trace[1]))
    append!(expected, [(e.kind, e) for e in trace[2:end]])
    calls = Tuple{Int, Vector{Float64}}[]
    answer(kind, x) = (push!(calls, (kind, copy(x))); expected[min(length(calls), length(expected))][2])
    f(x) = answer(1, x).value
    g(x) = (e = answer(2, x); (e.kind == 2 ? e.gradient : fill(NaN, length(x)), e.info1 != 0))
    same() = first.(calls) == first.(expected)
    gap() = same() ? maximum(sg_gap(c[2], e[2].x) for (c, e) in zip(calls, expected)) : Inf
    return f, g, gap
end
sg_traced(f, points) = x -> (push!(points, copy(x)); f(x))
# the number of points at the beginning that are MATLAB's within the tolerance
sg_common_path(points, trace) = something(findfirst(k -> sg_gap(points[k], trace[k].x) > SG_TOL, 1:min(length(points), length(trace))),
                                          min(length(points), length(trace)) + 1) - 1

# the options in the order of the fixtures
const SG_FIELDS = ("TolX" => :tolx, "TolFun" => :tolfun, "MaxIter" => :maxiter, "SpaceDilation" => :space_dilation,
                   "LBGradientStep" => :lb_gradient_step, "verbosity" => :verbosity)
sg_options_vector(o) = [getfield(o, f) for (_, f) in SG_FIELDS]
sg_options(v::Vector{Float64}; verbosity = -1.0) = Dynare.SolvoptOptions(v[1], v[2], v[3], v[4], v[5], verbosity)

# the k-th search of a case with MATLAB's values and gradients: every point and the end
function sg_check_replay(fixtures, info, name, run, trace)
    fx(q) = fixtures[(name, "run$run", q)]
    f, g, gap = sg_replay(trace)
    r = Dynare.solvopt(f, fx("x0"), sg_options(fx("options")); gradient = g)
    gap() <= SG_TOL || println("    $name, run $run: gap $(gap())")
    @test gap() <= SG_TOL
    @test sg_gap(r.x, fx("x")) <= SG_TOL
    @test isequal(r.fval, only(fx("fval")))
    @test [r.iterations, r.fcount, r.retcode] == [only(fx("iterations")), only(fx("funcCount")), min(only(fx("exitflag")), 1)]
    @test r.message == info[(name, "run$(run)_message")]
    return gap()
end
function sg_check_replays(fixtures, info, traces, label)
    gaps = [sg_check_replay(fixtures, info, name, run, trace) for ((name, run), trace) in sort!(collect(traces); by = first)]
    @printf("  %d searches of %s, %d evaluations, with MATLAB's values and gradients: largest gap of the points %.1e\n", length(traces), label,
            sum(length, values(traces)), maximum(gaps))
end

# Ill conditioned, listed by cause (README.md): `listed` is true for a search on Dynare.jl's own values that runs until SolvOpt's stopping criteria are met.
# Where it ends, and after how many evaluations, depends on differences between values and gradients that have shrunk to their rounding errors: the
# parameters, what is computed from them and the counts. Not its value (the error of the parameters enters it squared), nor the exit flag and the message. A search
# that makes no step or that MaxIter stops in its first iterations isn't listed at all.
# `groups`: object => (julia, matlab, move, plain tolerance); a move `nothing`: the plain rule
function sg_check(name, groups; listed::Bool, show = true)
    for (object, (julia, matlab, move, plain)) in groups
        @testset "$object" begin
            # (equal infinite values)
            finite = [!(isinf(b) && a == b) for (a, b) in zip(julia, matlab)]
            move = (listed && move !== nothing ? move : zeros(length(matlab)))[finite]
            julia, matlab, plain = julia[finite], matlab[finite], plain[finite]
            io = IOBuffer()
            c = measured_noise_check("$name $object", julia, matlab, move; plain = plain, io = io)
            (show || !c.ok) && print(String(take!(io)))
            @test c.ok
        end
    end
end
sg_plain(v; tolerance = SG_TOL) = tolerance .* max.(1.0, abs.(v))

#############################################################################################
# The analytic objectives of ../solvopt/solvopt_objective.m and the gradients of objective_gradient.m, the same operations in the same order
#############################################################################################
sg_absolute(a) = a < 0 ? -a : a
function sg_rosenbrock(x)
    f = 0.0
    for i in 1:length(x)-1
        a = x[i+1] - x[i]*x[i]
        b = 1 - x[i]
        f = f + 100*(a*a) + b*b
    end
    return f
end
function sg_quadratic(x)
    f = 0.0
    for i in eachindex(x)
        a = x[i] - i/4
        f = f + i*(a*a)
        i > 1 && (f = f + x[i-1]*x[i]/8)
    end
    return f
end
function sg_scales(x)
    f, s = 0.0, 1.0
    for i in eachindex(x)
        a = x[i] - i
        f = f + s*(a*a)
        s = s*1000
    end
    return f
end
sg_corner(x) = foldl((f, i) -> max(f, x[i] - 1, -(x[i] - 1)*i), eachindex(x); init = -Inf)
function sg_waves(x)
    f = 0.0
    for z in x
        a = z - 2*floor(z/2) - 1
        f = f + a*a*(1 + z*z/50) + z*z/100
    end
    return f
end
const SG_OBJECTIVES = Dict{String, Function}(
    "rosenbrock" => sg_rosenbrock,
    "quadratic" => x -> sg_quadratic(x) - 5,
    "scales" => sg_scales,
    "kink" => x -> foldl((f, i) -> f + i*sg_absolute(x[i] - i/2), eachindex(x); init = 0.0),
    "ravine" => x -> sg_absolute(x[1] - 1) + 1000*sg_absolute(x[2] - x[1]*x[1]),
    "corner" => sg_corner,
    "wall_inf" => x -> x[1] > 1 ? Inf : sg_quadratic(x),
    "wall_big" => x -> x[1] > 1 ? 1e8 : sg_quadratic(x),
    "wall_nan" => x -> x[1] > 1 ? NaN : sg_quadratic(x),
    "cliff" => x -> x[1] > 1 ? Inf : sg_quadratic(x[2:end]) - x[1],
    "cliff_far" => x -> x[1] > 50 ? NaN : sg_quadratic(x[2:end]) - 3*x[1],
    "waves" => sg_waves,
    "stripes" => x -> (a = x[1] - floor(x[1]); sg_quadratic(x) - (a < 0.25 ? 3.0 : 0.0)),
    "unused" => x -> sg_quadratic(x[1:end-1]),
    "plateau" => x -> (f = sg_quadratic(x[1:end-1]) + 1; a = sg_absolute(x[end]); a < 0.9 ? f - (0.9 - a) : f),
    "flat" => x -> foldl((f, z) -> (a = z - 1; f + (a*a)*(a*a)/1000000), x; init = 0.0),
    "tub" => x -> foldl((f, z) -> (a = sg_absolute(z - 1) - 0.5; a > 0 ? f + a*a : f), x; init = 0.0),
    "constant" => x -> 3.0,
    "descent" => x -> x[1] > 1000 ? -Inf : -x[1] - x[2],
    "steps" => x -> floor(16*sg_rosenbrock(x))/16)

sg_direction(a) = a > 0 ? 1.0 : a < 0 ? -1.0 : 0.0
function sg_rosenbrock_gradient(x)
    g = zeros(length(x))
    for i in 1:length(x)-1
        a = x[i+1] - x[i]*x[i]
        b = 1 - x[i]
        g[i] = g[i] - 400*a*x[i] - 2*b
        g[i+1] = g[i+1] + 200*a
    end
    return g
end
function sg_quadratic_gradient(x)
    n = length(x)
    g = zeros(n)
    for i in 1:n
        g[i] = 2*i*(x[i] - i/4)
        i > 1 && (g[i] = g[i] + x[i-1]/8)
        i < n && (g[i] = g[i] + x[i+1]/8)
    end
    return g
end
function sg_ravine_gradient(x)
    s = 1000*sg_direction(x[2] - x[1]*x[1])
    return [sg_direction(x[1] - 1) - 2*s*x[1], s]
end
function sg_corner_gradient(x)
    f, g = -Inf, zeros(length(x))
    for i in eachindex(x)
        a, b = x[i] - 1, -(x[i] - 1)*i
        a > f && (f = a; g .= 0; g[i] = 1)
        b > f && (f = b; g .= 0; g[i] = -i)
    end
    return g
end
function sg_waves_gradient(x)
    return map(x) do z
        a = z - 2*floor(z/2) - 1
        2*a*(1 + z*z/50) + a*a*z/25 + z/50
    end
end
sg_wall_gradient(x) = x[1] > 1 ? fill(NaN, length(x)) : sg_quadratic_gradient(x)
sg_zero_gradient(x) = zeros(length(x))
const SG_GRADIENTS = Dict{String, Function}(
    "rosenbrock" => sg_rosenbrock_gradient, "quadratic" => sg_quadratic_gradient, "stripes" => sg_quadratic_gradient,
    "scales" => x -> [2*1000.0^(i - 1)*(x[i] - i) for i in eachindex(x)],
    "kink" => x -> [i*sg_direction(x[i] - i/2) for i in eachindex(x)],
    "ravine" => sg_ravine_gradient, "corner" => sg_corner_gradient,
    "wall_inf" => sg_wall_gradient, "wall_big" => sg_wall_gradient, "wall_nan" => sg_wall_gradient,
    "cliff" => x -> [-1; sg_quadratic_gradient(x[2:end])],
    "cliff_far" => x -> [-3; sg_quadratic_gradient(x[2:end])],
    "waves" => sg_waves_gradient,
    "unused" => x -> [sg_quadratic_gradient(x[1:end-1]); 0],
    "plateau" => x -> [sg_quadratic_gradient(x[1:end-1]); -0.9 < x[end] < 0.9 ? sg_direction(x[end]) : 0.0],
    "flat" => x -> [(a = z - 1; 4*(a*a)*a/1000000) for z in x],
    "tub" => x -> [(a = z - 1; a > 0.5 ? 2*(a - 0.5) : a < -0.5 ? 2*(a + 0.5) : 0.0) for z in x],
    "constant" => sg_zero_gradient, "steps" => sg_zero_gradient,
    "descent" => x -> [-1.0, -1.0])
# the third field of replays.txt
const SG_CHANGES = Dict{String, Function}(
    "" => (g, x) -> g,
    "nan" => (g, x) -> fill(NaN, length(g)),
    "nan_one" => (g, x) -> (g[2] = NaN; g),
    "inf_one" => (g, x) -> (g[2] = Inf; g),
    "zero" => (g, x) -> zero(g),
    "small" => (g, x) -> (g .= 0; g[1] = 1e-17; g),
    "nan_below" => (g, x) -> x[1] < 1 ? fill(NaN, length(g)) : g,
    "inf_below" => (g, x) -> (x[1] < 1 && (g[1] = -Inf); g),
    "zero_below" => (g, x) -> x[1] < 1 ? zero(g) : g,
    "zero_between" => (g, x) -> 0.5 < x[1] < 1 ? zero(g) : g,
    "zero_one" => (g, x) -> (g[1] = 0; g),
    "reversed" => (g, x) -> -g)

const SG_OUTPUT = let d = Dict{String, Vector{String}}(), name = ""
    for l in Iterators.drop(eachline(joinpath(SG_DIR, "replay_output.txt")), 3)
        startswith(l, "=== ") ? (name = l[5:end]; d[name] = String[]) : push!(d[name], l)
    end
    d
end

#############################################################################################
# The commands
#############################################################################################
# runs the text of a .mod file in a temporary folder with the models and the data that run_matlab.sh copies, then f(context, what is printed) there; returns the
# exception (the empty result when the preprocessor stops) if it stops. params_derivs_order=0: the preprocessor would write derivatives that nothing here needs
function sg_run(f, name, text, defines = String[])
    p(parts...) = joinpath(SG_PARITY, parts...)
    return mktempdir() do tmp
        work = joinpath(tmp, "work")
        foreach(d -> mkdir(joinpath(tmp, d)), ("work", "sw2007", "params_derivs"))
        cp(p("sw2007", "sw2007_common.inc"), joinpath(tmp, "sw2007", "sw2007_common.inc"))
        cp(p("params_derivs", "nkm.mod"), joinpath(tmp, "params_derivs", "nkm.mod"))
        for file in [p("sw2007", "sw2007_common.inc"), p("sw2007", "usmodel_data.csv"), p("occbin_nkm", "nkm_data.csv"), p("gmm_smm", "ansch_data.mat"),
                     p("gmm_smm", "sw_data.csv"), filter(endswith(".inc"), readdir(p("gmm_smm"); join = true))...]
            cp(file, joinpath(work, basename(file)); force = true)
        end
        cp(p("gmm_smm", "nkm_data.csv"), joinpath(work, "nkm_gmm_data.csv"))
        cp(p("mom_analytic", "behaviour_data.csv"), joinpath(work, "small_data.csv"))
        write(joinpath(work, "sw2007_model.inc"), split(read(joinpath(work, "sw2007_common.inc"), String), r"^estimated_params;"m)[1])
        write(joinpath(work, name*".mod"), text)
        cd(work) do
            local context
            printed = sg_printed() do
                context = try
                    dynare(name*".mod", defines..., "stoponerror", "params_derivs_order=0")
                catch e
                    e
                end
            end
            return context isa Dynare.Context ? f(context, printed) : context
        end
    end
end
# the model file of the first of these folders that has one
sg_model(model, folders...) = read(first(filter(isfile, [joinpath(SG_PARITY, d, model*".mod") for d in folders])), String)
function sg_failure(name, outcome)
    @test outcome isa Dynare.Context
    outcome isa Dynare.Context || println("  $name: ", outcome isa Exception ? first(sprint(showerror, outcome), 400) : pp_last_error_message())
end
# the values and gradients of Dynare.jl at MATLAB's points against MATLAB's: value(x) -> (value, info1), gradient(x) -> vector
function sg_check_points(name, trace, value, gradient; tolerance = SG_TOL_GRADIENT, scale = (x, g) -> max.(1.0, abs.(g)), added = x -> (0.0, 0.0), code = identity, moves = nothing)
    values = gradients = 0.0
    listed = true
    for (k, e) in enumerate(trace)
        v, info1 = value(e.x)
        @test info1 == code(e.info1)
        if info1 != 0
            @test isequal(v, e.value)
            e.kind == 2 && (g = gradient(e.x); @test isequal(isnan.(g), isnan.(e.gradient)))
            continue
        end
        dv, dg = added(e.x)
        values = max(values, sg_gap(v + dv, e.value))
        e.kind == 2 || continue
        g = gradient(e.x) .+ dg
        gaps = abs.(g - e.gradient)./scale(e.x, e.gradient)
        gradients = max(gradients, maximum(gaps))
        # gradients by finite differences: ill conditioned, listed by that cause (README.md)
        moves === nothing ||
            (listed &= measured_noise_check("$name, gradient $k", g, e.gradient, moves[k]; plain = tolerance .* scale(e.x, e.gradient), io = devnull).ok)
    end
    @printf("  %-18s at MATLAB's %d points: objective %.1e, gradient %.1e (%d without solution)\n", name, length(trace), values, gradients, count(e -> e.info1 != 0, trace))
    @test values <= SG_TOL
    moves === nothing ? (@test gradients <= tolerance) : (@test listed)
end

sg_osr_run(f, case) = sg_run(f, case[1], sg_model(case[2], "osr", "analytic_derivation")*"\n"*case[5]*"\n", split(case[3]))

@testset verbose = true "solvopt with an analytic gradient (MATLAB Dynare 7.2)" begin
    D = Dynare
    @testset "the routine on analytic objectives" begin
        fixtures = sg_table("replay_fixtures.csv")
        traces = sg_traces("replay_traces.csv")
        info = sg_info("replay_info.csv")
        noise, measured = sg_noise("replay")
        for (name, objective, change, start, flags, options) in sg_cases("replays.txt")
            @testset "$name" begin
                fx(q) = fixtures[(name, "run1", q)]
                trace = traces[(name, 1)]
                x0 = parse.(Float64, split(start))
                @test x0 == fx("x0")
                given = Dict(String(k) => parse(Float64, v) for (k, v) in split.(split(options, ';'; keepempty = false), '='))
                @assert keys(given) ⊆ first.(SG_FIELDS)
                o = D.SolvoptOptions(; (f => given[k] for (k, f) in SG_FIELDS if haskey(given, k))...)
                counts = [only(fx("iterations")), only(fx("funcCount")), min(only(fx("exitflag")), 1)]
                # MATLAB's values and gradients
                f, g, gap = sg_replay(trace)
                r = nothing
                printed = sg_printed(() -> (r = D.solvopt(f, x0, o; gradient = g)))
                @test gap() <= SG_TOL
                @test sg_gap(r.x, fx("x")) <= SG_TOL
                @test isequal(r.fval, only(fx("fval")))
                @test [r.iterations, r.fcount, r.retcode] == counts
                @test r.message == info[(name, "message")]
                'o' in flags && @test rstrip.(printed) == rstrip.(SG_OUTPUT[name])
                # its own values
                points = Vector{Float64}[]
                derivative(x) = (SG_CHANGES[change](Vector{Float64}(SG_GRADIENTS[objective](x)), x), false)
                own = D.solvopt(sg_traced(SG_OBJECTIVES[objective], points), x0, sg_options(sg_options_vector(o)); gradient = derivative)
                asked = [e for e in trace if e === trace[1] || e.kind == 1]
                @printf("  %-20s %4d evaluations: largest gap %.1e with MATLAB's values; with its own the first %d of %d values are at MATLAB's points\n",
                        name, length(trace), gap(), sg_common_path(points, asked), length(points))
                @test name in measured
                move(q) = noise[(name, "run1", q)]
                sg_check(name, ["x" => (own.x, fx("x"), move("x"), sg_plain(fx("x"))),
                                "value" => ([own.fval], fx("fval"), nothing, sg_plain(fx("fval"))),
                                "counts" => ([own.iterations, own.fcount], counts[1:2], [only(move("iterations")), only(move("funcCount"))], sg_plain(counts[1:2]))];
                         listed = isempty(intersect(flags, "nm")), show = false)
                @test own.retcode == counts[3] && own.message == info[(name, "message")]
            end
        end
    end
    @testset "one parameter" begin
        @test_throws "SolvOpt error: Argument X has to be a row or column vector of dimension > 1." D.solvopt(x -> x[1]^2, [1.0]; gradient = x -> (2x, false))
    end

    @testset "osr" begin
        fixtures = sg_table("osr_fixtures.csv")
        traces = sg_traces("osr_traces.csv")
        info = sg_info("osr_info.csv")
        noise, measured = sg_noise("osr")
        @testset "MATLAB's searches with MATLAB's values and gradients" begin
            sg_check_replays(fixtures, info, traces, "osr")
        end
        # the pinned preprocessor doesn't know analytic_derivation_mode in osr
        cases = [c for c in sg_cases("osr_cases.txt") if PP_72 || !occursin('7', c[4])]
        @testset "$(case[1])" for case in filter(c -> info[(c[1], "failed")] == "0", cases)
            name, flags = case[1], case[4]
            outcome = sg_osr_run(case) do context, _
                last_run = maximum(run for (n, run) in keys(traces) if n == name)
                fx(object, q) = fixtures[(name, object, q)]
                run = "run$last_run"
                trace = traces[(name, last_run)]
                state = D.osr_state(context)
                results = context.results.model_results[1]
                r = results.osr
                @test sg_options_vector(D.osr_solvopt_options(state)) == fx(run, "options")
                counts = [only(fx("osr", q)) for q in ("iterations", "funcCount", "exitflag")]
                o = r.optimization_info
                names = String.(D.get_parameter(context.symboltable))
                @printf("  %-18s %3d iterations (MATLAB %d), %4d evaluations (%d), %s\n", name, o.iterations, counts[1], o.funcCount, counts[2], o.message)
                moments = results.stoch_simul.theoretical_moments
                own_loss = r.objective_function
                if !('l' in flags)
                    @test name in measured
                    move(object, q) = noise[(name, object, q)]
                    chosen = names[state.parameters]
                    optimum = reduce(vcat, [fx("optim_param", p) for p in chosen])
                    loss = fx("osr", "objective_function")
                    variances = reduce(vcat, [fx("variance", v) for v in moments.var_list])
                    sg_check(name, ["optim_params" => (collect(Float64, values(r.optim_params)), optimum, reduce(vcat, [move("optim_param", p) for p in chosen]), sg_plain(optimum)),
                                    "objective" => ([own_loss], loss, nothing, sg_plain(loss)),
                                    "variances" => ([moments.var[i, i] for i in eachindex(moments.var_list)], variances,
                                                    reduce(vcat, [move("variance", v) for v in moments.var_list]), sg_plain(variances)),
                                    "counts" => ([o.iterations, o.funcCount], counts[1:2], [only(move("osr", q)) for q in ("iterations", "funcCount")], sg_plain(counts[1:2]))];
                             listed = isempty(intersect(flags, "nm")))
                    @test o.exitflag == counts[3] && o.message == info[(name, "optim_message")]
                end
                # the objective and its gradient at MATLAB's points, with the parameters that an earlier command of the file has chosen in MATLAB
                for (i, p) in enumerate(names)
                    context.work.params[i] = only(fx("param", p))
                end
                options = D.stoch_simul_options(context.workspaces[:stoch_simul_state].options; order = 1)
                f = D.osr_objective(context, options; order = 1)
                g = D.osr_gradient(context, options, state.analytic_derivation_mode)
                # MATLAB's objective with the option is the weighted sum of the second moments about zero (README.md): the products of the steady states
                variables = sort(unique(state.variables))
                W = state.weights[variables, variables]
                function added(x)
                    'l' in flags || return 0.0, zeros(length(x))
                    f(x)
                    m = results.trends.endogenous_steady_state[variables]
                    d = D.params_derivs(context, Vector{Int}(state.parameters))
                    dm = d.dYss[invperm(d.order_var)[variables], :]
                    return m'*W*m, [dm[:, k]'*W*m + m'*W*dm[:, k] for k in axes(dm, 2)]
                end
                sg_check_points(name, trace, x -> f(x)[1:2], x -> first(g(x)); added = added,
                                # an infinite variance: MATLAB's objective with the option gives NaN (175) where the variances are Inf (174); 1e8 both
                                code = i -> name == "unit_root_weighted" && i == 175 ? 174 : i)
                if name == "level"
                    # MATLAB minimizes another objective: here its variances are smaller than at MATLAB's end
                    @test own_loss < first(f(fx(run, "x")))
                end
                return context
            end
            sg_failure(name, outcome)
        end
        @testset "MATLAB stops: $(case[1])" for case in filter(c -> info[(c[1], "failed")] == "1", cases)
            name = case[1]
            if name == "numerical"
                # MATLAB's osr has no analytic_derivation_mode = -2 (README.md); Dynare.jl finds the optimum of the exact derivatives (the case kronecker)
                @test occursin("param_vals", info[(name, "message")])
                outcome = sg_osr_run(case) do context, _
                    r = context.results.model_results[1].osr
                    @test r.optimization_info.exitflag == 1
                    @test sg_gap(r.objective_function, only(fixtures[("kronecker", "osr", "objective_function")])) <= SG_TOL
                    return context
                end
                sg_failure(name, outcome)
                continue
            end
            e = sg_osr_run((c, _) -> c, case)
            if name == "start_no_solution"
                # no gradient at the start: no step, and the stoch_simul at the end stops
                @test e isa D.UnstableSystemException
                # (osr at the calibration, then with the start of the case)
                model = sg_model(case[2], "osr")*"\n"*replace(case[5], r"^gammac0=-40;" => "")*"\n"
                outcome = sg_run(name, model) do context, _
                    parameters = D.osr_state(context).parameters
                    context.work.params[parameters] = fixtures[(name, "run1", "x0")]
                    options = Dict{String, Any}("order" => 1, "irf" => 0, "silent_optimizer" => true, "osr.opt_algo" => 101, "analytic_derivation" => true)
                    @test_logs (:warn, r"the objective can't be computed at the initial values") match_mode = :any begin
                        @test_throws D.UnstableSystemException sg_quiet(() -> D.osr!(context, Dict{String, Any}("options" => options)))
                    end
                    r = context.results.model_results[1].osr
                    fx(q) = fixtures[(name, "run1", q)]
                    @test r.error_indicator == 1 && r.objective_function == only(fx("fval")) == 1e8
                    @test collect(r.optim_params) == fx("x")
                    @test [r.optimization_info.iterations, r.optimization_info.funcCount, r.optimization_info.exitflag] ==
                          [only(fx(q)) for q in ("iterations", "funcCount", "exitflag")]
                    @test r.optimization_info.message == info[(name, "run1_message")]
                    return context
                end
                sg_failure(name, outcome)
            else
                # one parameter: MATLAB stops at the missing results of the routine (../solvopt)
                @test name == "one_param" && occursin("solvopt", info[(name, "message")])
                @test e isa ErrorException && startswith(e.msg, "SolvOpt error: Argument X has to be a row or column vector of dimension > 1.")
            end
        end
    end

    @testset "estimation" begin
        fixtures = sg_table("est_fixtures.csv")
        traces = sg_traces("est_traces.csv")
        info = sg_info("est_info.csv")
        noise, measured = sg_noise("est")
        gradient_noise = sg_table("est_trace_noise.csv")
        @assert measured_noise_machine(joinpath(SG_DIR, "est_trace_noise.csv")) == measured_noise_machine(joinpath(SG_DIR, "est_traces.csv"))
        @testset "MATLAB's searches with MATLAB's values and gradients" begin
            sg_check_replays(fixtures, info, traces, "estimation")
        end
        @testset "$name" for (name, model, flags, options) in sg_cases("est_cases.txt")
            fx(object, q) = fixtures[(name, object, q)]
            text = sg_model(model, "analytic_derivation", "simplex", "solvopt")*('z' in flags ? "\nccs = 0; cinvs = 0; crdpi = 0;" : "")*
                   "\nestimation(order=1, analytic_derivation, $options, mh_replic=0, plot_priors=0, nograph);\n"
            outcome = sg_run(name, text) do context, printed
                line = only(filter(startswith("solvopt: "), printed))
                @test !any(startswith("Iter.#"), printed)
                m = match(r"^solvopt: (.*) \((\d+) iterations, (\d+) evaluations; minus log posterior (.*)\)$", line)
                println("  $name: ", line)
                if name == "nkm_all"
                    # MATLAB takes the finite differences of mode -2 at every point of the search along a line, and stops where one has no solution; Dynare.jl only
                    # at the points where a gradient is needed (README.md)
                    @test startswith(info[(name, "message")], "fjaco.m") && info[(name, "failed")] == "1"
                    @test only(D.estimation_optimization_info(context)).fval < only(fixtures[("nkm_iter", "mode", "fval")])
                    return context
                end
                ep = context.work.estimated_parameters
                perm = D.matlab_parameter_order(ep)
                iperm = invperm(perm)
                n = length(perm)
                @test join(D.matlab_parameter_name.(D.get_parameter_names(ep))[perm], ' ') == info[(name, "parameters")]
                setting = D.current_analytic_derivation(context)
                # parameters without a value: MATLAB takes finite differences, Dynare.jl the exact derivatives (README.md)
                @test setting.mode == (name == "sw_four_unset" ? 0 : parse(Int, info[(name, "derivation_mode")]))
                r = context.results.model_results[1].estimation
                search = only(D.estimation_optimization_info(context))
                varobs = context.work.observed_variables
                u = D.Undated(typemin(Int))
                nobs = parse(Int, something(match(r"nobs=(\d+)", options), ["0"])[1])
                Y = D.get_transposed_data!(context, String(match(r"datafile='([^']*)'", options)[1]), D.EstimationOptions().data, varobs, u, u, nobs)
                f = D.newrat_objective(context, Y, varobs)
                g = D.analytic_objective(context, Y, varobs; mode = setting.mode)
                move(object, q) = noise[(name, object, q)]
                @test name in measured
                # the Hessian after the search is analytic: at the end of Dynare.jl's search; the tolerances of ../solvopt and ../analytic_derivation
                H = g(copy(r.posterior_mode); hessian = :full)[5][perm, perm]
                Hm = reshape(fx("mode", "hh"), n, n)
                scale = sqrt.(abs.(diag(Hm)))
                # (where the Hessian isn't positive definite: NaN for the square root of a negative variance)
                std = [v >= 0 ? sqrt(v) : NaN for v in diag(reshape(fx("mode", "Variance"), n, n))]
                counts = [only(fx("info", q)) for q in ("iterations", "funcCount", "exitflag")]
                sg_check(name, ["mode" => (r.posterior_mode[perm], fx("mode", "x"), move("mode", "x"), sg_plain(fx("mode", "x"))),
                                "value" => ([search.fval], fx("mode", "fval"), nothing, sg_plain(fx("mode", "fval"))),
                                "counts" => ([search.iterations, search.funcCount], counts[1:2], [only(move("info", q)) for q in ("iterations", "funcCount")], sg_plain(counts[1:2])),
                                "Hessian" => (vec(H), vec(Hm), move("mode", "hh"), vec(1e-6 .* scale*scale')),
                                "standard deviations" => (r.posterior_mode_std[perm], std, move("mode", "std"), 1e-5 .* std),
                                "Laplace" => ([r.marginal_density["LaplaceApproximation"]], fx("mode", "laplace"), move("mode", "laplace"), [1e-4])];
                         listed = 'd' in flags || !('m' in flags))
                @test search.exitflag == counts[3] && m[1] == search.message == info[(name, "optim_message")]
                # the objective and its gradient at MATLAB's points
                trace = traces[(name, 1)]
                # evaluation => the moves of MATLAB's own gradient
                moves = 'm' in flags && 'd' in flags ? [last(gradient_noise[(name, "1", string(k))], e.kind == 2 ? n : 0) for (k, e) in enumerate(trace)] : nothing
                sg_check_points(name, trace, x -> f(x[iperm])[1:2], x -> g(x[iperm])[4][perm]; moves = moves)
                return context
            end
            if name == "sw_one"
                @test info[(name, "failed")] == "1" && occursin("solvopt", info[(name, "message")])
                @test outcome isa ErrorException && startswith(outcome.msg, "SolvOpt error: Argument X has to be a row or column vector of dimension > 1.")
            else
                sg_failure(name, outcome)
            end
        end
    end

    @testset "method_of_moments" begin
        fixtures = sg_table("mom_fixtures.csv")
        traces = sg_traces("mom_traces.csv")
        info = sg_info("mom_info.csv")
        noise, measured = sg_noise("mom")
        @testset "MATLAB's searches with MATLAB's values and gradients" begin
            sg_check_replays(fixtures, info, traces, "GMM")
        end
        @testset "$name" for (name, model, flags, options) in sg_cases("mom_cases.txt")
            fx(object, q) = fixtures[(name, object, q)]
            text = replace(sg_model(model, "mom_analytic", "solvopt_gradient"), r"mode_compute = \d+" => options, r"nkm_data\.csv" => "nkm_gmm_data.csv")
            outcome = sg_run(name, text) do context, printed
                @test any(contains("SolveOpt (using analytical Jacobian)"), printed) && info[(name, "analytical_jacobian")] == "1"
                r = D.method_of_moments_results(context)
                perm = D.matlab_parameter_order(context.work.estimated_parameters)
                @test join(replace.(D.matlab_parameter_name.(r.names)[perm], ", " => " "), ';') == info[(name, "parameters")]
                runs = sort([run for (n, run) in keys(traces) if n == name])
                steps = [only(s.steps) for s in r.stages]
                @test length(steps) == length(runs)
                @test name in measured
                move(object, q) = noise[(name, object, q)]
                groups = Any["mode" => (r.mode[perm], fx("mom", "mode"), move("mom", "mode"), sg_plain(fx("mom", "mode"))),
                             "std" => (r.std_at_mode[perm], fx("mom", "std"), move("mom", "std"), 1e-8 .* fx("mom", "std")),   # (the tolerance of ../mom_analytic)
                             "Q" => ([r.Q], fx("mom", "Q"), move("mom", "Q"), sg_plain(fx("mom", "Q"))),
                             "model moments" => (r.model_moments, fx("mom", "model_moments"), move("mom", "model_moments"), sg_plain(fx("mom", "model_moments"))),
                             "J" => ([r.J_test.j_stat], fx("mom", "J_stat"), move("mom", "J_stat"), sg_plain(fx("mom", "J_stat")))]
                for (k, step) in zip(runs, steps)
                    counts = [only(fx("run$k", "iterations")), only(fx("run$k", "funcCount"))]
                    @printf("  %-18s stage %d: %s (%d iterations, MATLAB %d; %d evaluations, %d)\n", name, k, step.message, step.iterations, counts[1], step.fcount, counts[2])
                    moves = [only(move("run$k", "iterations")), only(move("run$k", "funcCount"))]
                    push!(groups, "stage $k" => (step.x[perm], fx("run$k", "x"), move("run$k", "x"), sg_plain(fx("run$k", "x"))),
                          "stage $k value" => ([step.fval], fx("run$k", "fval"), k == 1 ? nothing : move("run$k", "fval"), sg_plain(fx("run$k", "fval"))),
                          "stage $k counts" => ([step.iterations, step.fcount], counts, moves, sg_plain(counts)))
                    @test step.exitflag == min(only(fx("run$k", "exitflag")), 1) && step.message == info[(name, "run$(k)_message")]
                end
                sg_check(name, groups; listed = !('m' in flags))
                # the objective and its gradient at MATLAB's points, with MATLAB's weighting matrix of each stage
                command = text[findlast("method_of_moments(", text)[1]:end]
                scaling = match(r"weighting_matrix_scaling_factor = ([0-9.e]+)", command)
                d = Dict{String, Any}("mom.mom_method" => "GMM", "mode_compute" => 101, "mom.analytic_jacobian" => true, "order" => 1,
                                      "datafile" => match(r"datafile = '([^']*)'", command)[1], "prefilter" => occursin("prefilter = 1", command) ? 1 : 0)
                scaling === nothing || (d["mom.weighting_matrix_scaling_factor"] = parse(Float64, scaling[1]))
                o = sg_quiet(() -> D.mom_options(d))
                for k in runs
                    Sw = reshape(fx("run$k", "Sw"), length(r.data.data), :)
                    @test sg_gap(r.data.data, fx("run$k", "data_moments")) <= SG_TOL
                    weighting = D.MomentWeighting(Sw, false)
                    iperm = invperm(perm)
                    # (MATLAB stays in mode 0 with nkm_gmm: ../mom_analytic)
                    problem = D.moments_problem(context, r, o, weighting, fx("run$k", "lb")[iperm], fx("run$k", "ub")[iperm]; derivation_mode = 0)
                    f = problem.values[1]
                    jacobian = D.moments_jacobian(y -> f(y[perm]), context, r.data, o; mode = 0)
                    # the rule of ../mom_analytic: relative to 1 or the sum of the absolute values of the gradient's terms, which cancel at an optimum
                    function scale(x, _)
                        v, J = jacobian(x[iperm])
                        return max.(1.0, abs.(J[:, perm])'*abs.(2*o.weighting_matrix_scaling_factor*(Sw'*(Sw*(r.data.data - v.model_moments)))))
                    end
                    sg_check_points("$name, stage $k", traces[(name, k)], x -> (v = f(x); (v.fval, v.info1)), x -> first(problem.gradient(x)); tolerance = SG_TOL, scale = scale)
                end
                return context
            end
            if info[(name, "failed")] == "1"
                @test name == "one_param" && occursin("solvopt", info[(name, "message")])
                @test outcome isa ErrorException && startswith(outcome.msg, "SolvOpt error: Argument X has to be a row or column vector of dimension > 1.")
            else
                sg_failure(name, outcome)
            end
        end
    end
end
