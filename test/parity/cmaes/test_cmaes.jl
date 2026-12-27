# Parity test: CMA-ES (mode_compute = 9, opt_algo = 9), src/estimation/cmaes.jl, against MATLAB Dynare 7.2's cmaes.m as
# dynare_minimize_objective.m calls it, with MATLAB's draws. Cases: cases.txt, osr_cases.txt; fixtures: make_fixtures.m, run by
# run_matlab.sh. What is compared: README.md.
using Dynare
using Dynare.Printf: @printf
using LinearAlgebra
using Random
using Test
include(joinpath(@__DIR__, "..", "measured_noise.jl"))        # the criterion for ill-conditioned points

const CMAES_DIR = @__DIR__
const CMAES_TOL = 1e-9     # |Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)

cmaes_lines(file) = [l for l in eachline(joinpath(CMAES_DIR, file)) if !startswith(l, "#") && !isempty(strip(l))]
cmaes_numbers(s) = parse.(Float64, split(s))

const CMAES_CASES = [NamedTuple{(:name, :kind, :start, :lower, :upper, :optim, :other)}(Tuple(String.(split(l, '|')))) for l in cmaes_lines("cases.txt")]
const CMAES_OSR_CASES = [NamedTuple{(:name, :commands)}(Tuple(String.(split(l, '|')))) for l in cmaes_lines("osr_cases.txt")]
const CMAES_MEDIANS = [parse.(Float64, split(l, ',')[3:end]) for l in cmaes_lines("fixtures.csv") if startswith(l, "median,")]
const CMAES_FX = Dict((String(f[1]), String(f[2])) => parse.(Float64, f[3:end])
                      for f in (split(l, ',') for l in cmaes_lines("fixtures.csv")) if f[1] != "median")
const CMAES_INFO = Dict((String(f[1]), String(f[2])) => String(f[3]) for f in (split(l, ','; limit = 3) for l in cmaes_lines("info.csv")))
# case => rows of the file, in order (without the number of the row)
function cmaes_table(file)
    d = Dict{String, Vector{Vector{Float64}}}()
    for l in cmaes_lines(file)
        f = split(l, ',')
        rows = get!(d, String(f[1]), Vector{Float64}[])
        push!(rows, parse.(Float64, f[3:end]))
        @assert parse(Int, f[2]) == length(rows)
    end
    return d
end
const CMAES_GENERATIONS = cmaes_table("generations.csv")
const CMAES_DRAWS = cmaes_table("draws.csv")

# How far MATLAB's own searches move (make_noise.m): (case, quantity) => moves
const CMAES_NOISE = Dict((String(f[1]), String(f[2])) => parse.(Float64, f[3:end])
                         for f in (split(l, ',') for l in cmaes_lines("noise.csv")) if f[2] != "noise_status")
const CMAES_NOISE_STATUS = Dict(String(f[1]) => String(f[3]) for f in (split(l, ','; limit = 3) for l in cmaes_lines("noise.csv")) if f[2] == "noise_status")

# Ill conditioned, by cause; all the cases of a cause whose moves exceed the plain tolerance are listed, those that meet the plain rule
# here too:
# - the curvatures of the objective, or the initial standard deviations, differ by 1e6 or more between directions: the relative error of the
#   smallest eigenvalues of the covariance matrix is its condition number times the rounding error, and the values of the
#   objective multiply the errors of the point by the largest curvature;
# - an objective with kinks or without a minimum, with the tolerances at 0: the search goes on until the differences are of rounding size.
# - several points of the last generations have the same value up to rounding, 1e-8 apart in the parameter, and which one is the best
#   is decided by the last bit (osr_one_param).
# (huge_start moves too, because 1e-13 of 1e15 is large; its one generation keeps the plain rule.)
const CMAES_ILL_CONDITIONED = ("ellipsoid_3", "ellipsoid_5", "ellipsoid_extreme", "scales", "scales_wide", "absolute", "stagnation",
    "osr_one_param")
# A listed case whose generations fail the criterion on one set-up: a genuine difference there, @test_broken. scales_wide (variances
# 1e12 apart; the paths part at generation 4) on x86_64, under Julia 1.10 and 1.13: one entry of the 1230 compared is at 2.0 times its
# bound (gap 1.8e-4 for a measured move of 9.2e-6). On arm64 the worst entry is at 0.34 of its bound. The end of the search (the
# point, its value, the counts) meets the criterion on both.
const CMAES_GENERATIONS_BROKEN = Sys.ARCH == :x86_64 ? ("scales_wide",) : ()

# MATLAB's draws, B*z in the fixtures: the z that gives them with Julia's eigenvectors
mutable struct CmaesReplay
    draws::Vector{Vector{Float64}}
    used::Int
    more::Union{Nothing, MersenneTwister}     # the draws after MATLAB's last one: only for the ill-conditioned cases, which may take longer
end
CmaesReplay(name) = CmaesReplay(CMAES_DRAWS[name], 0, name in CMAES_ILL_CONDITIONED ? MersenneTwister(1) : nothing)
function Dynare.cmaes_draw!(z::AbstractVector{Float64}, r::CmaesReplay, B::AbstractMatrix{Float64})
    r.used += 1
    if r.used > length(r.draws)
        r.more === nothing && error("cmaes asks for more draws than MATLAB's")
        return randn!(r.more, z)
    end
    return mul!(z, B', r.draws[r.used])
end

# the formulas of cmaes_objective.m
function cmaes_objective(x, kind)
    n = length(x)
    i = 1:n
    kind == "quadratic" && return 1 + sum((x .- 0.5*(-1.0).^(i .- 1)./i).^2)
    d = x .- 0.3
    kind == "correlated" && return 1 + sum(d)^2 + 0.05*sum(i.*d.^2)
    kind == "correlated_zero" && return sum(d)^2 + 0.05*sum(i.*d.^2)
    kind == "ellipsoid" && return sum(10 .^ (6*(i .- 1)/(n - 1)).*(x .- 0.5).^2)
    kind == "ellipsoid_extreme" && return sum(10 .^ (18*(i .- 1)/(n - 1)).*(x .- 0.5).^2)
    kind == "rosenbrock" && return sum(100*(x[2:n] - x[1:n-1].^2).^2 + (1 .- x[1:n-1]).^2)
    kind == "rastrigin" && return 10*n + sum(x.^2 - 10*cos.(2*pi*x))
    kind == "absolute" && return sum(abs.(x .- 1))
    kind == "linear" && return -sum(x)
    kind == "flat" && return 1e8
    kind == "minus_infinity" && return sum(x) < -1 ? -Inf : sum(x)
    kind == "rough" && return 1 + sum(x.^2) + 0.1*sum(abs.(sin.(1000*x)))
    kind == "irregular" && return 1 + abs(sin(1e3*sum(i.*x)))
    outside = Dict("large_value" => 1e8, "nan_region" => NaN, "inf_region" => Inf)
    return sum(x) > 1.9 ? outside[kind] : 1 + sum((x .- 1).^2)
end

cmaes_gap(x::Real, y::Real) = isequal(x, y) || x == y ? 0.0 : (g = abs(x - y)/max(1.0, abs(y)); isnan(g) ? Inf : g)
cmaes_gap(x, y) = length(x) == length(y) ? maximum(cmaes_gap(a, b) for (a, b) in zip(x, y); init = 0.0) : Inf

cmaes_bounds(case) = isempty(case.lower) ? nothing : [cmaes_numbers(case.lower) cmaes_numbers(case.upper)]

# cmaes with MATLAB's draws, generation by generation, then the end; returns the result
function cmaes_check(name, f, x0, bounds, options)
    fx(q) = CMAES_FX[(name, q)]
    n = length(x0)
    matlab = CMAES_GENERATIONS[name]
    gaps = zeros(length(matlab), 4)      # sigma; the values; the mean and the variances; the weights of the bounds
    counts = trues(length(matlab))
    generations = 0
    listed = name in CMAES_ILL_CONDITIONED
    julia = Vector{Float64}[]
    function trace(s)
        generations += 1
        push!(julia, [s.counteval; s.countevalNaN; s.sigma; s.raw; s.sel; s.best; s.xmean; s.diagC; s.weights])
        listed && generations > length(matlab) && return
        generations <= length(matlab) || error("cmaes makes more generations than MATLAB's")
        m = matlab[generations]
        counts[generations] = s.countiter == generations && s.counteval == m[1] && s.countevalNaN == m[2]
        gaps[generations, :] .= (cmaes_gap(s.sigma, m[3]), cmaes_gap([s.raw, s.sel, s.best], m[4:6]),
                                 cmaes_gap([s.xmean; s.diagC], m[7:6+2n]), cmaes_gap(s.weights, m[7+2n:6+3n]))
    end
    draws = CmaesReplay(name)
    result = Dynare.cmaes(f, x0, bounds, options; rng = draws, trace = trace)
    last_gaps = (cmaes_gap(result.x, fx("x")), cmaes_gap(result.fval, fx("fval")[1]))
    @printf("  %-22s %3d generations, %4d evaluations, %-38s gaps: sigma %.0e, values %.0e, mean and variances %.0e, weights %.0e; end: %.0e, %.0e\n",
            name, result.iterations, result.fcount, result.message, maximum(gaps[:, 1]), maximum(gaps[:, 2]), maximum(gaps[:, 3]),
            maximum(gaps[:, 4]), last_gaps...)
    first_miss = findfirst(g -> any(>(CMAES_TOL), g), collect(eachrow(gaps)))
    first_miss === nothing || println("    the paths part at generation $first_miss: gaps $(gaps[first_miss, :])")
    @test result.retcode == fx("exitflag")[1]
    @test result.message == CMAES_INFO[(name, "message")]
    @test generations == result.iterations
    @test CMAES_NOISE_STATUS[name] == "ok"
    listable = haskey(CMAES_NOISE, (name, "x"))
    @test listed == (listable && name != "huge_start")
    if listed
        # the generations that all of MATLAB's perturbed runs have
        move(g) = get(CMAES_NOISE, (name, "g$g"), [NaN])
        measured = something(findfirst(g -> any(isnan, move(g)), 1:length(matlab)), length(matlab) + 1) - 1
        last_g = min(measured, generations)
        println("    generations compared: $last_g of $(length(matlab)) (Julia: $generations; in all of MATLAB's perturbed runs: $measured)")
        @test last_g >= 0.8*length(matlab)
        c = measured_noise_check("$name, generations", reduce(vcat, julia[1:last_g]), reduce(vcat, matlab[1:last_g]), reduce(vcat, move.(1:last_g)))
        name in CMAES_GENERATIONS_BROKEN ? (@test_broken c.ok) : (@test c.ok)
        for (q, v) in ("x" => result.x, "fval" => [result.fval], "iterations" => [float(result.iterations)], "funcCount" => [float(result.fcount)])
            c = measured_noise_check("$name, $q", v, fx(q), CMAES_NOISE[(name, q)])
            @test c.ok
        end
        return result
    end
    @test generations == length(matlab) == fx("iterations")[1] == result.iterations
    @test all(counts)
    @test maximum(gaps) <= CMAES_TOL
    @test maximum(last_gaps) <= CMAES_TOL
    @test result.fcount == fx("funcCount")[1]
    # all the draws of MATLAB, no other
    @test draws.used == length(draws.draws) == fx("draws")[1]
    return result
end

function cmaes_check_options(name, bounds, options, n)
    fx(q) = CMAES_FX[(name, q)]
    @test cmaes_gap(Dynare.cmaes_initial_sigma(bounds === nothing ? repeat([-Inf Inf], n) : bounds), fx("H0")) <= 1e-15
    @test options.tolx == fx("TolX")[1] && options.tolfun == fx("TolFun")[1] && options.maxfunevals == fx("MaxFunEvals")[1]
    @test options.maxiter === nothing || options.maxiter == fx("MaxIter")[1]
    @test options.verbose == (fx("display")[1] != 0)
    @test all(iszero, fx("saving"))     # MATLAB writes no file either
end

const CMAES_WARNINGS = ["out of bounds" => r"out of bounds", "Non-finite fitness range" => r"Non-finite fitness range",
                        "Unknown option" => r"Unknown option", "Initial SIGMA" => r"widths of the bounds"]

@testset verbose = true "cmaes (MATLAB Dynare 7.2)" begin
    @test measured_noise_machine(joinpath(CMAES_DIR, "noise.csv")) == measured_noise_machine(joinpath(CMAES_DIR, "fixtures.csv")) !== nothing
    @testset "MATLAB's median" begin
        @test length(CMAES_MEDIANS) == 60
        @test all(v -> Dynare.cmaes_median(v[1:end-1]) == v[end], CMAES_MEDIANS)
    end
    @testset "$(case.name)" for case in CMAES_CASES
        @test CMAES_INFO[(case.name, "failed")] == "0"
        x0, bounds = cmaes_numbers(case.start), cmaes_bounds(case)
        logger = Test.TestLogger()
        output = mktemp() do _, io
            redirect_stdout(io) do
                Base.CoreLogging.with_logger(logger) do
                    options = Dynare.cmaes_options_from_optim(case.optim; silent_optimizer = case.other == "silent")
                    Dynare.cmaes(x -> cmaes_objective(x, case.kind), x0, bounds, options; rng = CmaesReplay(case.name))
                end
            end
            flush(io)
            seekstart(io)
            read(io, String)
        end
        # the same warnings as MATLAB, and messages when MATLAB displays them
        for (matlab, julia) in CMAES_WARNINGS
            @test occursin(matlab, CMAES_INFO[(case.name, "warnings")]) == any(l -> occursin(julia, l.message), logger.logs)
        end
        @test isempty(output) == (CMAES_FX[(case.name, "display")][1] == 0)
        options = Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
            Dynare.cmaes_options_from_optim(case.optim; silent_optimizer = case.other == "silent")
        end
        cmaes_check_options(case.name, bounds, options, length(x0))
        quiet = Dynare.CmaesOptions(options.maxiter, options.maxfunevals, options.tolfun, options.tolx, false)
        points = Vector{Float64}[]
        Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
            cmaes_check(case.name, x -> (push!(points, x); cmaes_objective(x, case.kind)), x0, bounds, quiet)
        end
        # the objective is never called outside the bounds
        bounds === nothing || @test all(x -> all(bounds[:, 1] .<= x .<= bounds[:, 2]), points)
    end
    @testset "the stopping criteria reached" begin
        reached = Set(Iterators.flatten(split(CMAES_INFO[(c.name, "message")]) for c in CMAES_CASES))
        println("  stopping criteria: ", join(sort!(collect(reached)), " "))
        @test issubset(["tolfun", "tolx", "tolupx", "tolhistfun", "maxiter", "maxfunevals", "fitness", "equalfunvals", "stagnation",
                        "warnconditioncov", "warnnoeffectcoord", "warnnoeffectaxis"], reached)
    end
    @testset "options and errors" begin
        @test_throws ErrorException Dynare.cmaes_options_from_optim("''CMAESResume'',1")
        @test Dynare.cmaes_options_from_optim("''CMAESResume'',0") == Dynare.CmaesOptions()
        @test_throws ErrorException Dynare.cmaes_options_from_optim("''MaxIter'',''1e3*N''")
        f(x) = sum(abs2, x)
        @test_throws ErrorException Dynare.cmaes(f, [1.0, 1.0], [0.0 1.0; 1.0 1.0])     # MATLAB doesn't end
        @test_throws ErrorException Dynare.cmaes(f, [1.0, 1.0], [0.0 1.0; 2.0 1.0])
        @test_throws ErrorException Dynare.cmaes(f, [1.0, 1.0], [0.0 1.0])
        @test_throws ErrorException Dynare.cmaes(f, Float64[])
    end
    @testset "Julia's own draws" begin
        quiet = Dynare.CmaesOptions(verbose = false)
        for case in CMAES_CASES
            case.name in ("quadratic_1", "quadratic_8", "correlated_4", "optimum_outside", "one_sided_up") || continue
            x0, bounds = cmaes_numbers(case.start), cmaes_bounds(case)
            f(x) = (cmaes_objective(x, case.kind), 0, 0.0)      # the first element of a tuple is used
            for seed in 1:5
                r = Dynare.cmaes(f, x0, bounds, quiet; rng = MersenneTwister(seed))
                again = Dynare.cmaes(f, x0, bounds, quiet; rng = MersenneTwister(seed))
                @test r.x == again.x && r.fval == again.fval == f(r.x)[1]
                # the stopping rule is a range of 1e-7 of the values of the last generations
                @test r.retcode == 1 && abs(r.fval - CMAES_FX[(case.name, "fval")][1]) <= 1e-6
            end
        end
    end
    @testset "$(case.name)" for case in CMAES_OSR_CASES
        # the objective of osr (Dynare.osr_objective) at the start of the command. osr itself stops at opt_algo = 9 for now: the blocks
        # and commands before it are read from the JSON of the file and applied to the model
        mktempdir() do tmp
            model = read(joinpath(CMAES_DIR, "osr_example.mod"), String)
            write(joinpath(tmp, "model.mod"), model * "\nstoch_simul(order=1,irf=0);\n")
            write(joinpath(tmp, "commands.mod"), model * "\n" * case.commands * "\n")
            cd(tmp) do
                context = redirect_stdout(() -> dynare("model.mod", "stoponerror"), devnull)
                try
                    redirect_stdout(() -> dynare("commands.mod", "stoponerror"), devnull)
                catch e
                    e isa ErrorException && occursin("opt_algo = 9", e.msg) || rethrow()
                end
                for statement in Dynare.parseJSON("commands")["statements"]
                    statement["statementName"] in ("optim_weights", "osr_params", "osr_params_bounds") &&
                        Dynare.parse_statements!(context, Any[statement])
                end
                state = Dynare.osr_state(context)
                x0 = context.work.params[state.parameters]
                f = Dynare.osr_objective(context, Dynare.StochSimulOptions(Dict{String, Any}("order" => 1)); order = 1)
                options = Dynare.cmaes_options_from_optim(""; silent_optimizer = true)
                cmaes_check_options(case.name, state.bounds, options, length(x0))
                cmaes_check(case.name, x -> redirect_stdout(() -> f(x), devnull), x0, state.bounds, options)
            end
        end
    end
end
