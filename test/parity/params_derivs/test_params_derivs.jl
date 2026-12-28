# Parity test: the derivatives of the first-order solution with respect to the parameters, the standard errors and the correlations of the
# shocks (src/params_derivs.jl), against MATLAB Dynare 7.2 (stock files): +identification/get_perturbation_params_derivs.m in its modes
# 0, 1, -1 and -2. Cases: cases.txt; fixtures: fixtures.csv, gaps.csv, info.csv (make_fixtures.m, run by run_matlab.sh). What is
# compared and with which tolerance: README.md. The .mod files run through dynare() in a temporary folder.
using Dynare
using Dynare.Printf: @printf
using LinearAlgebra
using Test
include(joinpath(@__DIR__, "..", "measured_noise.jl"))   # the criterion for the finite differences of mode -1

const PD_DIR = @__DIR__
const PD_TOL = 1e-9     # |Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)

pd_lines(file) = [l for l in eachline(joinpath(PD_DIR, file)) if !startswith(l, "#") && !isempty(strip(l))]

const PD_CASES = [NamedTuple{(:name, :model, :defines, :stderr, :corr, :parameters, :modes, :commands)}(Tuple(String.(strip.(split(l, '|')))))
                  for l in pd_lines("cases.txt")]
const PD_OBJECTS = (:dYss, :dg1, :dghx, :dghu, :dOm, :dSigma_e, :dCorrelation_matrix)
# case => quantity => values; (case, mode) => object => array (NaN: not in the fixtures)
const PD_POINT = Dict{String, Dict{String, Vector{Float64}}}()
const PD_FX = Dict{Tuple{String, Int}, Dict{Symbol, Array{Float64, 3}}}()
for l in pd_lines("fixtures.csv")
    f = split(l, ',')
    if f[2] == "point"
        get!(PD_POINT, String(f[1]), Dict{String, Vector{Float64}}())[String(f[3])] = parse.(Float64, f[4:end])
        continue
    end
    d = get!(PD_FX, (String(f[1]), parse(Int, f[2])), Dict{Symbol, Array{Float64, 3}}())
    if f[3] == "size"
        d[Symbol(f[4])] = zeros(parse.(Int, f[5:7])...)
        continue
    end
    x = view(d[Symbol(f[3])], :, :, parse(Int, f[4]))
    n = size(x, 1)
    lower = f[3] == "dOm" ? [(i, j) for j in 1:n for i in 1:n if i <= j] : Tuple{Int, Int}[]   # dyn_vech
    for k in 5:2:length(f)
        i, v = parse(Int, f[k]), parse(Float64, f[k+1])
        if f[3] == "dOm"
            a, b = lower[i]
            x[a, b] = x[b, a] = v
        else
            x[i] = v
        end
    end
end
const PD_FAILED = Dict((String(f[1]), String(f[2])) => f[3] == "1" for f in (split(l, ','; limit = 4) for l in pd_lines("info.csv")))

# (case, object) => (k, i) => how far MATLAB's own finite differences of mode -1 move (make_fixtures.m)
const PD_NOISE = Dict{Tuple{String, Symbol}, Dict{Tuple{Int, Int}, Float64}}()
for l in pd_lines("noise.csv")
    f = split(l, ',')
    d = get!(PD_NOISE, (String(f[1]), Symbol(f[3])), Dict{Tuple{Int, Int}, Float64}())
    for k in 5:2:length(f)
        d[(parse(Int, f[4]), parse(Int, f[k]))] = parse(Float64, f[k+1])
    end
end

pd_gap(x::Real, y::Real) = isequal(x, y) || x == y ? 0.0 : (g = abs(x - y)/max(1.0, abs(y)); isnan(g) ? Inf : g)
pd_gap(x, y) = length(x) == length(y) ? maximum(pd_gap(a, b) for (a, b) in zip(x, y); init = 0.0) : Inf

function pd_text(case)
    defines = join("@#define " * replace(d, "=" => " = ") * "\n" for d in split(case.defines))
    text = read(joinpath(PD_DIR, case.model * ".mod"), String)
    # the include of another parity folder
    text = replace(text, "\"../" => "\"" * joinpath(dirname(PD_DIR), ""))
    return defines * text * "\n" * case.commands * "\n"
end

# runs a case in a temporary folder, then f(context). With `files`, the .mod file has an identification command, for which the preprocessor
# writes the derivatives of the model with respect to the parameters; the statement, which Dynare.jl doesn't have, is taken out of the JSON.
# `args`: arguments of dynare() (of the preprocessor with `files`)
function pd_run(f, case, args...; files = false, temporary_terms = false, text = pd_text(case))
    return mktempdir() do tmp
        cd(tmp) do
            name = case.name * "_case"
            write(name * ".mod", text * (files ? "identification;\n" : ""))
            redirect_stdout(devnull) do
                files || return dynare(name * ".mod", "stoponerror", args...)
                Dynare.dynare_preprocess(name * ".mod", Any[args..., (temporary_terms ? () : ("notmpterms",))...])
                json = Dynare.parseJSON(name)
                filter!(s -> s["statementName"] != "identification", json["statements"])
                open(io -> Dynare.JSON.print(io, json), joinpath(name, "model", "json", "modfile.json"), "w")
                return dynare(name * ".mod", "stoponerror", "nopreprocessing", (temporary_terms ? ("usetmpterms",) : ())...)
            end |> f
        end
    end
end

# the parameters of a case: indices of the parameters of the model, of the shocks and pairs of shocks
function pd_parameters(context, case)
    id(name) = context.symboltable[String(name)].orderintype
    return id.(split(case.parameters)), id.(split(case.stderr)), Tuple{Int, Int}[Tuple(id.(split(c, ':'))) for c in split(case.corr)]
end

function pd_derivs(context, case, mode; kwargs...)
    parameters, stderr, corr = pd_parameters(context, case)
    start = haskey(PD_POINT, case.name) ? PD_POINT[case.name]["endo_start"] : Dynare.mode_search_steady_state_start(context)
    return Dynare.params_derivs(context, parameters; stderr = stderr, corr = corr, mode = mode, steady_state_start = start, kwargs...)
end

# the largest gap of an object, and whether every element passes: the plain tolerance, or for the elements of noise.csv the measured-noise criterion
function pd_compare(case, mode, q, julia, matlab)
    size(julia, 1) == size(matlab, 1) && length(julia) == length(matlab) || return Inf, false, 0
    x = reshape(julia, size(matlab))
    noise = mode == -1 ? get(PD_NOISE, (case.name, q), nothing) : nothing
    noise === nothing && return (g = pd_gap(x, matlab); (g, g <= PD_TOL, 0))
    move = zeros(size(matlab))
    rows = size(matlab, 1)*size(matlab, 2)
    for ((k, i), v) in noise
        move[(k-1)*rows+i] = v
    end
    r = measured_noise_check("$(case.name) mode $mode $q", vec(x), vec(matlab), vec(move))
    return pd_gap(x, matlab), r.ok, length(noise)
end

# the derivatives of the solution by two-sided finite differences with Richardson's extrapolation, which removes the error of order h^2: a reference
# that depends neither on MATLAB nor on the derivatives of the model. From the steps 4e-4, 2e-4 and 1e-4, two extrapolations: the second one, and
# its distance to the first, the estimate of its error
function pd_extrapolated(context, case)
    d = [pd_derivs(context, case, -1; dynatol_x = h) for h in (4e-4, 2e-4, 1e-4)]
    extrapolation(q, i) = (4*getproperty(d[i+1], q) - getproperty(d[i], q))/3
    return Dict(q => (value = extrapolation(q, 2), error = pd_gap(extrapolation(q, 1), extrapolation(q, 2))) for q in PD_OBJECTS)
end

pd_state(context) = deepcopy((context.work.params, context.models[1].Sigma_e, context.results.model_results[1].trends.endogenous_steady_state,
                              context.results.model_results[1].linearrationalexpectations.g1))

# the models whose steady state is exact (a steady_state_model block that changes no parameter): finite differences are reliable
const PD_EXACT = ("fs2000", "sw2007", "nk_only_shocks", "unit_root", "static", "one_variable")
# models without STEADY_STATE(), for which the preprocessor can write the derivatives with respect to the parameters. Not Smets and Wouters:
# Julia compiles its file for five minutes
const PD_FILES = ("fs2000", "fs2000_subset", "unit_root", "fwd", "bwd", "static", "one_variable")
pd_case(name) = only(c for c in PD_CASES if c.name == name)
# Against the finite differences, Smets and Wouters on x86_64: these finite differences are at their rounding floor there (the rounding errors of the
# solution over a step of 1e-4), and the distance of the two extrapolations, itself such an error, comes out below the gap: dghx 6.3e-9 against 5.2e-9
# and dOm 1.72e-9 against 1.67e-9 under Julia 1.13, dghx 1.03e-8 against 9.3e-9 under Julia 1.10 (on arm64 dghx 3.7e-9 against 4.0e-9). The derivatives
# themselves are within 5e-12 of MATLAB's on every set-up (the testsets "mode 0" and "mode 1").
const PD_FD_BROKEN = Sys.ARCH != :x86_64 ? () : VERSION >= v"1.11" ? (("sw2007", :dghx), ("sw2007", :dOm)) : (("sw2007", :dghx),)

@testset "derivatives of the solution with respect to the parameters" begin
    @test measured_noise_machine(joinpath(PD_DIR, "noise.csv")) == measured_noise_machine(joinpath(PD_DIR, "fixtures.csv")) !== nothing

    @testset "$(case.name)" for case in PD_CASES
        derivs = pd_run(case) do context
            # without a command that needs them, the preprocessor writes no derivatives with respect to the parameters
            @test !Dynare.has_params_derivs_files()
            before = pd_state(context)
            derivs = Dict(m => pd_derivs(context, case, m) for m in parse.(Int, split(case.modes)))
            @test isequal(pd_state(context), before)
            if haskey(PD_POINT, case.name)
                fx = PD_POINT[case.name]
                dr = Dynare.StochSimulDecisionRule(context.models[1], [context.results.model_results[1].linearrationalexpectations.g1], 1, before[3])
                @testset "the point" begin
                    @test pd_gap(context.work.params, fx["params"]) <= PD_TOL
                    # the auxiliary variables: MATLAB computes them from the others after a numerical solution, Dynare.jl keeps the solver's values
                    orig = 1:context.models[1].original_endogenous_nbr
                    @test pd_gap(dr.ys[orig], fx["ys"][orig]) <= PD_TOL
                    @test pd_gap(vec(dr.ghx), fx["ghx"]) <= PD_TOL
                    @test pd_gap(vec(dr.ghu), fx["ghu"]) <= PD_TOL
                    @test pd_gap(vec(before[2]), fx["Sigma_e"]) <= PD_TOL
                    @test pd_gap(vec(context.work.Correlation_matrix), fx["Correlation_matrix"]) <= PD_TOL
                end
            end
            if case.name in PD_EXACT
                reference = pd_extrapolated(context, case)
                @testset "against finite differences, mode $m" for m in filter(>=(0), collect(keys(derivs)))
                    for q in PD_OBJECTS
                        q == :dYss && case.name == "unit_root" && continue   # README.md: one of the steady states only
                        g = pd_gap(getproperty(derivs[m], q), reference[q].value)
                        g > 1e-10 && @printf("  %-12s mode %2d %-8s against extrapolated finite differences: %.1e (their error: %.1e)\n",
                                             case.name, m, q, g, reference[q].error)
                        if (case.name, q) in PD_FD_BROKEN
                            @test_broken g <= max(PD_TOL, reference[q].error)
                        else
                            @test g <= max(PD_TOL, reference[q].error)
                        end
                        @test reference[q].error < 1e-6
                    end
                end
            end
            derivs
        end
        @testset "mode $m" for m in sort!(collect(keys(derivs)), rev = true)
            # MATLAB fails on static models, on one endogenous variable and, in mode -1, on purely forward models (README.md)
            @test haskey(PD_FX, (case.name, m)) != PD_FAILED[(case.name, string(m))]
            haskey(PD_FX, (case.name, m)) || continue
            gaps = map(PD_OBJECTS) do q
                q == :dOm && m != 0 && size(derivs[m].dYss, 1) > 30 && return 0.0   # not in the fixtures
                g, ok, _ = pd_compare(case, m, q, getproperty(derivs[m], q), PD_FX[(case.name, m)][q])
                @test ok
                g
            end
            println(rpad("  $(case.name) mode $m", 30), "largest gap to MATLAB ", join(("$q $(round(g, sigdigits = 2))" for (q, g) in zip(PD_OBJECTS, gaps)), ", "))
        end
        if case.name in PD_FILES
            @testset "the files of the preprocessor" begin
                # params_derivs_order=1: without the second derivatives, which the 7.2 build writes and Julia compiles for minutes
                pd_run(case, "params_derivs_order=1"; files = true) do context
                    @test Dynare.has_params_derivs_files()
                    d = pd_derivs(context, case, 0; source = :preprocessor)
                    for q in PD_OBJECTS
                        @test pd_gap(getproperty(d, q), getproperty(derivs[0], q)) <= PD_TOL
                        haskey(PD_FX, (case.name, 0)) && @test pd_compare(case, 0, q, getproperty(d, q), PD_FX[(case.name, 0)][q])[2]
                    end
                end
            end
        end
    end

    # the preprocessor aborts on STEADY_STATE() when it writes the derivatives with respect to the parameters for Julia: params_derivs_order=0
    # avoids it, and forward differentiation doesn't need the files
    @testset "identification in the file, params_derivs_order=0" begin
        case = pd_case("nk_corr")
        pd_run(case, "params_derivs_order=0"; files = true) do context
            @test !Dynare.has_params_derivs_files()
            d = pd_derivs(context, case, 0)
            @test all(q -> pd_compare(case, 0, q, getproperty(d, q), PD_FX[("nk_corr", 0)][q])[2], PD_OBJECTS)
        end
    end
    # the preprocessor writes these files wrongly for Julia with temporary terms (no declaration of T, or T never computed)
    @testset "the files of the preprocessor with temporary terms" begin
        case = pd_case("fs2000")
        pd_run(case; files = true, temporary_terms = true) do context
            @test_throws "can't be used with temporary terms" pd_derivs(context, case, 0; source = :preprocessor)
            d = pd_derivs(context, case, 0)
            @test all(q -> pd_compare(case, 0, q, getproperty(d, q), PD_FX[("fs2000", 0)][q])[2], PD_OBJECTS)
        end
    end
    @testset "temporary terms" begin
        case = pd_case("nkm")
        pd_run(case, "usetmpterms") do context
            @test sum(context.models[1].dynamic_tmp_nbr) > 0
            d = pd_derivs(context, case, 0)
            @test all(q -> pd_compare(case, 0, q, getproperty(d, q), PD_FX[("nkm", 0)][q])[2], PD_OBJECTS)
        end
    end

    @testset "errors" begin
        D = Dynare
        pd_run(pd_case("nk_corr")) do context
            @test_throws "the modes are 0, 1, -1 and -2" D.params_derivs(context, [1]; mode = 2)
            @test_throws r"source = :file: it is" D.params_derivs(context, [1]; source = :file)
            @test_throws "the preprocessor wrote no derivatives" D.params_derivs(context, [1]; source = :preprocessor)
            @test_throws "order = 2" D.params_derivs(context, [1]; options = D.StochSimulOptions(order = 2))
            @test_throws "loglinear" D.params_derivs(context, [1]; options = D.StochSimulOptions(loglinear = true))
            @test_throws "parameters: distinct indices" D.params_derivs(context, [1, 1])
            @test_throws "parameters: distinct indices" D.params_derivs(context, [10])
            @test_throws "stderr: distinct indices" D.params_derivs(context, [1]; stderr = [4])
            @test_throws "corr: distinct pairs" D.params_derivs(context, [1]; corr = [(1, 2), (2, 1)])
            @test_throws "corr: distinct pairs" D.params_derivs(context, [1]; corr = [(2, 2)])
        end
        nk = pd_case("nk_corr")
        pd_run(nk; text = replace(pd_text(nk), "varexo e_a" => "varexo_det z; varexo e_a", "e_g/100;" => "e_g/100 + z;")) do context
            @test_throws "not compatible with deterministic exogenous variables" D.params_derivs(context, [1])
        end
        # a root of one at one of the two points of the finite differences
        ar = pd_case("one_variable")
        pd_run(ar; text = replace(pd_text(ar), "rho = 0.5" => "rho = 0.999999")) do context
            @test_throws r"can't be solved with the parameter rho = 1\.00000.*info = 3" D.params_derivs(context, [1]; mode = -1)
            @test D.params_derivs(context, [1]).dghx[1, 1, 1] ≈ 1
        end
    end
end

@testset "numbers with a derivative" begin
    N = Dynare.DerivedNumber
    # f'(x), extrapolated finite differences
    difference(f, x, h) = (f(x + h) - f(x - h))/2h
    reference(f, x) = (4*difference(f, x, 5e-4) - difference(f, x, 1e-3))/3
    normcdf, normpdf, power = Dynare.DFunctions.normcdf, Dynare.DFunctions.normpdf, Dynare.DFunctions.get_power_deriv
    for f in (exp, log, log10, sqrt, cbrt, sin, cos, tan, asin, acos, atan, sinh, cosh, tanh, asinh, atanh, abs, x -> acosh(x + 1), sign, normcdf, normpdf,
              x -> normcdf(0.1, 1.3, x), x -> normpdf(0.1, 1.3, x), x -> -x, x -> +x, x -> 2x + x*x - 1/x + x/3, x -> x^2, x -> x^-3, x -> x^2.5, x -> 1.7^x,
              x -> x^x, x -> (-x)^3, x -> max(x, 0.2), x -> max(x, 1), x -> min(x, 0.2), x -> min(1, x), x -> x > 0.2 ? x : 3x, x -> x == 0.3 ? x : x^2,
              x -> power(x, 1.4, 1), x -> power(x, 2.0, 2), x -> power(0.7, x, 1), x -> power(x, x, 2))
        for x in (0.37, 0.81)
            r = f(N(x, 2.0))
            @test isapprox(r.v, f(x); rtol = 1e-15) && isapprox(r.d, 2*reference(f, x); atol = 1e-8, rtol = 1e-8)
        end
    end
    @test abs(N(-2.0, 1.0)).d == -1.0
    # the terms of a zero derivative don't count where a function has none
    @test (N(0.0)^N(0.5)).d == 0.0 && (N(0.0, 1.0)^2).d == 0.0 && (N(-2.0, 1.0)^2).d == -4.0 && (N(0.0)^N(0.5, 1.0)).d == 0.0
    @test sqrt(N(0.0)).d == 0.0
end

@testset "sylvester3" begin
    # c with real and complex eigenvalues, a 2 x 2 block at the first, at an inner and at the last columns; more columns than rows of a
    rotation(r, θ) = r*[cos(θ) sin(θ); -sin(θ) cos(θ)]
    blocks = ([rotation(0.9, 0.7), [0.5;;], [-0.3;;]], [[0.95;;], rotation(0.8, 1.1), [0.2;;]], [[0.1;;], [0.6;;], rotation(0.7, 2.0)],
              [rotation(0.9, 0.3), rotation(0.5, 1.3), rotation(0.3, 2.3)], [[1.0;;]])
    for (s, b) in enumerate(blocks), n in (1, 3, 7)
        m = sum(size.(b, 1))
        c = cat(b...; dims = (1, 2)) + triu([0.05*sin(3i + 7j + s) for i in 1:m, j in 1:m], 2)
        Q = Matrix(qr([cos(i*j + s) + (i == j) for i in 1:m, j in 1:m]).Q)
        c = Q*c*Q'
        a = [(i == j)*2.0 + 0.3*sin(i + 2j + s) for i in 1:n, j in 1:n]
        bb = [0.4*cos(2i + j*s)/sqrt(n) for i in 1:n, j in 1:n]
        d = [sin(i + 3j + 5k) for i in 1:n, j in 1:m, k in 1:4]
        x = Dynare.sylvester3(a, bb, c, d)
        @test maximum(maximum(abs, a*x[:, :, k] + bb*x[:, :, k]*c - d[:, :, k]) for k in 1:4) < 1e-12
    end
    @test size(Dynare.sylvester3(ones(2, 2), ones(2, 2), zeros(0, 0), zeros(2, 0, 3))) == (2, 0, 3)
end
