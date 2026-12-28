# Parity test: the command model_comparison against MATLAB Dynare 7.2 (stock files). Cases: cases.txt; fixtures: fixtures.csv,
# info.csv, tables.txt, matlab_results/, *_mode.mat (make_fixtures.m, run by run_matlab.sh). What is compared: README.md.
# The .mod files run through dynare() in a temporary folder.
using Dynare
using Dynare.Printf: @printf
using Test
include(joinpath(@__DIR__, "..", "preprocessor_binary.jl"))   # pp_last_error_message

const MC_DIR = @__DIR__
const MC_TOL = 1e-9              # |Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)
const MC_TOL_OWN_MODE = 1e-2     # Laplace approximation at Dynare.jl's own mode (../hessian/test_hessian.jl)

mc_lines(file) = [l for l in eachline(joinpath(MC_DIR, file)) if !startswith(l, "# ") && !isempty(strip(l))]

# case => model => field => value
const MC_FX = let d = Dict{String, Dict{String, Dict{String, Float64}}}()
    for l in mc_lines("fixtures.csv")
        case, model, field, value = String.(split(l, ','))
        get!(get!(d, case, Dict()), model, Dict())[field] = parse(Float64, value)
    end
    d
end
const MC_INFO = Dict((String(f[1]), String(f[2])) => String(f[3]) for f in (split(l, ','; limit = 3) for l in mc_lines("info.csv")))
const MC_TABLES = let d = Dict{String, String}()
    for block in split(read(joinpath(MC_DIR, "tables.txt"), String), r"^## "m)[2:end]
        case, text = split(block, '\n'; limit = 2)
        # (MATLAB prints "I cant't find", Dynare.jl "I can't find")
        d[String(case)] = replace(String(strip(text)), "cant't" => "can't")
    end
    d
end

mc_gap(x, m) = isequal(x, m) ? 0.0 : isfinite(x) && isfinite(m) ? abs(x - m) / max(1, abs(m)) : Inf

# the largest gap of the fields of oo_.Model_Comparison of the models of `r`; Inf if MATLAB doesn't have the same fields
function mc_gaps(r, fx)
    gap = 0.0
    for model in r.models
        haskey(fx, model) || return Inf
        fields = r[model]
        Set(String.(keys(fields))) == Set(keys(fx[model])) || return Inf
        for (k, v) in pairs(fields)
            gap = max(gap, mc_gap(v, fx[model][String(k)]))
        end
    end
    return gap
end

# runs f with the standard output in a file; what it printed, and its value or the exception
function mc_capture(f)
    mktemp() do path, io
        value = redirect_stdout(io) do
            try f() catch e; e end
        end
        flush(io)
        (value, read(path, String))
    end
end

# what is printed after the preprocessor's messages, by a file that has no other command that prints
mc_printed(out) = strip(last(split(out, "Preprocessing completed.")))

mc_dynare(tmp, name) = cd(() -> dynare(joinpath(tmp, name * ".mod"), "stoponerror"), tmp)
mc_laplace(ctx) = ctx.results.model_results[1].estimation.marginal_density["LaplaceApproximation"]
mc_results(ctx) = get(ctx.workspaces, :model_comparison, nothing)

# MATLAB's results file of `model` as that of <folder>
function mc_put_matlab_results(model, folder; name = model)
    mkpath(joinpath(folder, "Output"))
    cp(joinpath(MC_DIR, "matlab_results", model * "_results.mat"), joinpath(folder, "Output", name * "_results.mat"))
end

mc_matlab_density(model) = Dynare.MAT.matread(joinpath(MC_DIR, "matlab_results", model * "_results.mat"))["oo_"]["MarginalDensity"]

const MC_MATLAB_ERRORS = ("no_file", "extension", "folder", "same_model_twice")

@testset "model_comparison (MATLAB Dynare 7.2)" begin
    D = Dynare

    @testset "MATLAB's results files" begin
        host = read(joinpath(MC_DIR, "host.mod"), String)
        largest = 0.0
        # the cases of model_comparison.m called with no priors, which no .mod file does
        cases = [Tuple(String.(split(l, '|'))) for l in readlines(joinpath(MC_DIR, "cases.txt")) if !startswith(l, "#")]
        @test Set(c for (c, k) in keys(MC_INFO) if k == "failed") == Set([first.(cases); "empty_priors"; "empty_priors_harmonic_mean"])
        @test Set(c for ((c, k), v) in MC_INFO if k == "failed" && v == "1") == Set(MC_MATLAB_ERRORS)
        mktempdir() do tmp
            for m in ("cmp_a", "cmp_b", "cmp_nan", "cmp_ml", "cmp_compare")
                mc_put_matlab_results(m, joinpath(tmp, m))
            end
            mc_put_matlab_results("cmp_a", joinpath(tmp, "sub", "cmp_a"))
            mc_put_matlab_results("cmp_b", joinpath(tmp, "sub", "cmp_compare"); name = "cmp_compare")
            for (case, current, commands) in cases
                # the current model with MATLAB's densities: a line of the .mod file that Dynare.jl evaluates
                densities = current == "host" ? "" :
                    join("context.results.model_results[1].estimation.marginal_density[\"$k\"] = $v;\n" for (k, v) in mc_matlab_density(current))
                write(joinpath(tmp, current * ".mod"), host * densities * replace(commands, "; " => ";\n") * "\n")
                value, out = mc_capture(() -> mc_dynare(tmp, current))
                rm(joinpath(tmp, current, "output", current * ".jls"); force = true)
                if case == "no_file"
                    # MATLAB: load's error
                    @test occursin("no_such_model", MC_INFO[(case, "message")])
                    @test value isa ErrorException && occursin("no results of model no_such_model", value.msg)
                    continue
                end
                if case == "same_model_twice"
                    # the preprocessor's error
                    @test occursin("preprocessing failed", MC_INFO[(case, "message")])
                    @test value == [] && occursin("cmp_a", pp_last_error_message())
                    continue
                end
                @test value isa Dynare.Context
                value isa Dynare.Context || (println(case, ": ", value); continue)
                r = mc_results(value)
                if case in ("extension", "folder")
                    # MATLAB can't read the file of a model named with an extension or a folder; Dynare.jl reads it: the
                    # results are those without
                    @test occursin("_results.mat", MC_INFO[(case, "message")])
                    @test r.models == ["cmp_a", "cmp_b"]
                    fx = MC_FX["two_no_priors"]
                elseif case == "current_name_in_folder"
                    # MATLAB takes the current model for sub/cmp_compare without a word (its names have no folder);
                    # Dynare.jl reads sub/cmp_compare, which holds the results of cmp_b
                    @test MC_FX[case]["cmp_compare"]["Log_Marginal_Density"] == mc_matlab_density("cmp_compare")["LaplaceApproximation"]
                    @test r["cmp_compare"].Log_Marginal_Density == mc_matlab_density("cmp_b")["LaplaceApproximation"]
                    @test mc_gap(r["cmp_a"].Posterior_Model_Probability, MC_FX["two_no_priors"]["cmp_a"]["Posterior_Model_Probability"]) <= MC_TOL
                    continue
                elseif !haskey(MC_FX, case)
                    # MATLAB's message, no results
                    @test startswith(MC_TABLES[case], "MODEL_COMPARISON: ")
                    @test r === nothing
                    @test mc_printed(out) == MC_TABLES[case]
                    continue
                else
                    fx = MC_FX[case]
                end
                gap = mc_gaps(r, fx)
                largest = max(largest, gap)
                gap <= MC_TOL || println(case, ": gap ", gap)
                @test gap <= MC_TOL
                # models of an earlier command of the file stay in MATLAB's structure
                case == "estimator_reset" || @test Set(keys(fx)) == Set(r.models)
                haskey(MC_TABLES, case) && @test mc_printed(out) == MC_TABLES[case]
            end

            @testset "no prior probabilities: $case" for (case, current, models, density) in
                    (("empty_priors", "host", ["cmp_b", "cmp_a", "cmp_compare"], "laplace"),
                     ("empty_priors_harmonic_mean", "cmp_compare", ["cmp_a", "cmp_compare"], "modifiedharmonicmean"))
                write(joinpath(tmp, current * ".mod"), host)
                ctx, _ = mc_capture(() -> mc_dynare(tmp, current))
                current == "host" || merge!(ctx.results.model_results[1].estimation.marginal_density, mc_matlab_density(current))
                r, out = mc_capture(() -> D.model_comparison!(ctx, models; marginal_density = density))
                gap = mc_gaps(r, MC_FX[case])
                largest = max(largest, gap)
                @test gap <= MC_TOL
                @test haskey(MC_FX[case]["cmp_a"], "Posterior_Odds_Ratio")
                @test strip(out) == MC_TABLES[case]
                @test_throws ErrorException D.model_comparison!(ctx, models; marginal_density = "chib")
                @test_throws ErrorException D.model_comparison!(ctx, models; priors = [1.0])
                @test_throws ErrorException D.model_comparison!(ctx, models; priors = [-1.0; ones(length(models) - 1)])
                @test_throws ErrorException D.model_comparison!(ctx, String[])
            end
        end
        @printf("  MATLAB's densities: largest gap %.1e\n", largest)
    end

    @testset "Dynare.jl's estimations at MATLAB's modes: $case" for (case, first_model, second_model) in
            (("sw", "sw_full", "sw_restricted"), ("nkm", "nkm_linear", "nkm_occbin"))
        mktempdir() do tmp
            for f in ("sw_full.mod", "sw_restricted.mod", "nkm_linear.mod", "nkm_occbin.mod", "sw_full_mode.mat", "sw_restricted_mode.mat",
                      "nkm_linear_mode.mat", "../sw2007/usmodel_data.csv", "../occbin_nkm/nkm_data.csv", "../occbin_nkm/NKM_common.inc",
                      "../occbin_nkm/full_7.2/NKM_mh_mode_saved.mat")
                cp(joinpath(MC_DIR, f), joinpath(tmp, basename(f)))
            end
            write(joinpath(tmp, "sw2007_model.inc"),
                  split(read(joinpath(MC_DIR, "..", "sw2007", "sw2007_common.inc"), String), r"^estimated_params;"m)[1])
            nkm = read(joinpath(tmp, "NKM_common.inc"), String)
            nkm = replace(nkm, r"^[^\n]*bind='zlb'.*?inomlb\*exp\(mp\);[^\n]*\n"ms => "", ", relax='zlb'" => "",
                          r"^occbin_constraints;.*?^end;[^\n]*\n"ms => "")
            write(joinpath(tmp, "NKM_linear.inc"), nkm)
            c1, _ = mc_capture(() -> mc_dynare(tmp, first_model))
            c2, _ = mc_capture(() -> mc_dynare(tmp, second_model))
            @test c1 isa Dynare.Context && c2 isa Dynare.Context
            r = mc_results(c2)
            fx = MC_FX[case]
            @test r.models == [first_model, second_model]
            @test r.log_marginal_density == [mc_laplace(c1), mc_laplace(c2)]
            @test r.sources == [joinpath(dirname(r.sources[1]), first_model * ".jls"), ""]
            @test isfile(r.sources[1])
            gap = mc_gaps(r, fx)
            @printf("  %s: log marginal densities %.6f, %.6f, probabilities %.6g, %.6g; largest gap %.1e\n", case,
                    r.log_marginal_density..., r.posterior_model_probability..., gap)
            @test gap <= MC_TOL
        end
    end

    @testset "Dynare.jl's estimations with their own modes, and a harmonic mean" begin
        mktempdir() do tmp
            for f in ("cmp_a.mod", "cmp_b.mod", "cmp_compare.mod", "cmp_data.mat")
                cp(joinpath(MC_DIR, f), joinpath(tmp, f))
            end
            D.Random.seed!(20261228)
            a, _ = mc_capture(() -> mc_dynare(tmp, "cmp_a"))
            b, _ = mc_capture(() -> mc_dynare(tmp, "cmp_b"))
            c, out = mc_capture(() -> mc_dynare(tmp, "cmp_compare"))
            @test all(x -> x isa Dynare.Context, (a, b, c))
            density(ctx) = ctx.results.model_results[1].estimation.marginal_density
            # six tables and, for cmp_b, which has no MCMC, a message
            @test count("Model Comparison (based on Laplace approximation)", out) == 5
            @test count("Model Comparison (based on Modified Harmonic Mean Estimator)", out) == 1
            @test occursin(MC_TABLES["no_harmonic_mean"], out)
            # the last command with results: cmp_a(0.25) cmp_compare(0.75), harmonic mean
            r = mc_results(c)
            @test r.estimator == "ModifiedHarmonicMean" && r.prior == [0.25, 0.75]
            @test r.log_marginal_density == [density(a)["ModifiedHarmonicMean"], density(c)["ModifiedHarmonicMean"]]
            # the commands with the Laplace approximation
            fields = D.read_preprocessor_json(joinpath(tmp, "cmp_compare", "model", "json", "modfile.json"))["statements"]
            fields = [s for s in fields if s["statementName"] == "model_comparison"]
            @test length(fields) == 7
            delete!(c.workspaces, :mc_marginal_density)
            largest = 0.0
            for k in 1:5
                r, _ = mc_capture(() -> D.model_comparison!(c, fields[k]))
                fx = MC_FX["cmp_compare_$k"]
                @test r.log_marginal_density == [density(m == "cmp_a" ? a : m == "cmp_b" ? b : c)["LaplaceApproximation"] for m in r.models]
                for m in r.models
                    g = abs(r[m].Log_Marginal_Density - fx[m]["Log_Marginal_Density"])
                    largest = max(largest, g)
                    @test g <= MC_TOL_OWN_MODE
                    @test abs(r[m].Prior - fx[m]["Prior"]) <= 1e-15
                    # (a probability moves by less than the densities)
                    @test abs(r[m].Posterior_Model_Probability - fx[m]["Posterior_Model_Probability"]) <= MC_TOL_OWN_MODE
                end
            end
            @printf("  own modes: largest gap of the Laplace approximations %.1e\n", largest)

            # a model with both files: Dynare.jl's is read
            mc_put_matlab_results("cmp_nan", joinpath(tmp, "cmp_b"); name = "cmp_b")
            r, _ = mc_capture(() -> D.model_comparison!(c, ["cmp_b", "cmp_compare"]))
            @test r["cmp_b"].Log_Marginal_Density == density(b)["LaplaceApproximation"] && endswith(r.sources[1], "cmp_b.jls")
            # a saved context cut short, and a file that holds something else
            file = joinpath(tmp, "cmp_a", "output", "cmp_a.jls")
            write(file, read(file)[1:200])
            e, _ = mc_capture(() -> D.model_comparison!(c, ["cmp_a"]))
            @test e isa ErrorException && occursin("can't read", e.msg)
            D.serialize(file, "no context")
            e, _ = mc_capture(() -> D.model_comparison!(c, ["cmp_a"]))
            @test e isa ErrorException && occursin("not a Dynare.jl saved context", e.msg)
        end
    end
end
