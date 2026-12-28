# Parity test: bvar_density, bvar_forecast and bvar_irf against MATLAB Dynare 7.2 (stock files). Cases: cases.txt; fixtures: fixtures.csv,
# info.csv, and the random draws of MATLAB, draws.csv (make_fixtures.m, run by run_matlab.sh). README.md.
# The .mod files run through dynare() in a temporary folder; the random commands run again on MATLAB's draws.
using Dynare
using LinearAlgebra
using Test
using Dynare.Random: MersenneTwister
using Dynare: mean, var

const BVAR_DIR = @__DIR__
const BVAR_COMMANDS = ("bvar_density", "bvar_forecast", "bvar_irf")

bvar_lines(file) = [l for l in eachline(joinpath(BVAR_DIR, file)) if !startswith(l, "#") && !isempty(strip(l))]

const BVAR_CASE_LIST = [NamedTuple{(:name, :model, :varobs, :commands)}(Tuple(String.(split(l, '|')))) for l in bvar_lines("cases.txt")]
# case => command => quantity => values
const BVAR_FX = let d = Dict{String, Dict{Int, Dict{String, Vector{Float64}}}}()
    for l in bvar_lines("fixtures.csv")
        f = split(l, ',')
        get!(() -> Dict{String, Vector{Float64}}(), get!(() -> Dict{Int, Dict{String, Vector{Float64}}}(), d, f[1]),
             parse(Int, f[2]))[f[3]] = parse.(Float64, f[4:end])
    end
    d
end
const BVAR_INFO = Dict(String(f[1]) => (failed = f[2] == "1", message = String(f[3])) for f in split.(bvar_lines("info.csv"), ','; limit = 3))
const BVAR_DRAWS = parse.(Float64, bvar_lines("draws.csv"))

# MATLAB's randn after rng(1, 'twister'): each call takes the next numbers of the sequence
mutable struct BvarReplay
    used::Int
end
function (r::BvarReplay)(m, n)
    x = reshape(BVAR_DRAWS[r.used .+ (1:m*n)], m, n)
    r.used += m*n
    return x
end

# |Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|); where all the values of a quantity are below 1, relative to the largest
function bvar_agrees(julia, matlab)
    length(julia) == length(matlab) || return false
    scale = min(1.0, maximum(abs, matlab))
    ok = all(abs(j - m) <= 1e-9*max(scale, abs(m)) for (j, m) in zip(julia, matlab))
    ok || println(stderr, "  largest difference: ", maximum(abs(j - m)/max(scale, abs(m)) for (j, m) in zip(julia, matlab)))
    return ok
end

function bvar_modfile(c)
    v = split(c.varobs)
    model = c.model == "-" ? "var $(c.varobs);\nvarexo e;\nmodel;\n" * join("$x = 0.5*$x(-1) + e;\n" for x in v) * "end;\nvarobs $(c.varobs);\n" :
            read(joinpath(BVAR_DIR, c.model), String)
    return model * join(split(c.commands, " / "), "\n") * "\n"
end

# runs f in a temporary folder with the data files, without the output (returned with the value)
function bvar_run(f)
    mktempdir() do folder
        for file in ("bvar_data.mat", "bvar_sample.csv", "with_missing.csv", "../sw2007/usmodel_data.csv")
            cp(joinpath(BVAR_DIR, file), joinpath(folder, basename(file)))
        end
        cd(folder) do
            open("output.txt", "w") do io
                redirect_stdout(io) do
                    f()
                end
            end
        end
    end
end

# the commands of the .mod file again, one by one, on MATLAB's draws; k: the rank of the command among the BVAR commands
function bvar_replay!(f, context, modelname)
    statements = Dynare.parseJSON(modelname)["statements"]
    for key in (:bvar, :bvar_options, :bvar_last_statement)
        delete!(context.workspaces, key)
    end
    context.workspaces[:persistent_graph_options] = (nograph = true, nodisplay = true, graph_format = ["eps"], plot_priors = false)
    k = 0
    for s in statements
        s["statementName"] in BVAR_COMMANDS || continue
        k += 1
        replay = BvarReplay(0)
        Dynare.bvar_command!(context, s, statements; normal = replay)
        f(k, s["statementName"], Dynare.bvar_results(context), replay.used)
    end
end

# the results of a command under the names of fixtures.csv
function bvar_quantities(command, r, varobs)
    q = Dict{String, Any}()
    if command == "bvar_density"
        q["log_marginal_data_density"] = r.log_marginal_data_density
        for (name, list) in (("posterior", r.posterior), ("prior", r.prior)), (p, d) in enumerate(list), f in (:df, :S, :XXi, :PhiHat)
            q["$name.$p.$f"] = vec(collect(getfield(d, f)))
        end
    elseif command == "bvar_forecast"
        for (name, t) in (("with_shocks", r.with_shocks), ("no_shock", r.no_shock)), (s, byname) in t, (v, x) in byname
            q["$name.$s.$v"] = x
        end
        for (v, x) in r.rmse
            q["rmse.$v"] = [x]
        end
        q["sims_with_shocks.last"] = vec(r.sims_with_shocks[:, :, end])
        q["sims_no_shock.last"] = vec(r.sims_no_shock[:, :, end])
    else
        for (s, byname) in r.irf, (v, byshock) in byname, (e, x) in byshock
            q["$s.$v.$e"] = x
        end
        q["sampled_irfs.last"] = vec(r.sampled_irfs[:, :, :, end])
    end
    return q
end

# MATLAB's own errors (indexing, colon operator, svd, ...), whose text Dynare.jl doesn't repeat
const BVAR_OTHER_MESSAGES = Dict("error_no_first_obs" => "the first_obs option is needed",
                                 "error_nobs_range" => "several values of nobs are not supported",
                                 "error_replic" => "bvar_replic = 1 is too small",
                                 "error_no_datafile" => "the datafile option is missing",
                                 "error_missing_variable" => "pinfobz not found in",
                                 "error_missing_value" => "the sample has missing observations")

# MATLAB doesn't stop, but its posterior distribution is NaN (and it prints a finite marginal density): an error in Dynare.jl
const BVAR_NO_RESULT = ("error_missing_value",)
const BVAR_IMPROPER_PRIOR = ("sw3_no_lambda", "sw3_negative_lambda", "pyd_lambda0", "pyd_negative")

@testset "BVAR commands against MATLAB" begin
    @testset "$(c.name)" for c in BVAR_CASE_LIST
        info = BVAR_INFO[c.name]
        if info.failed || c.name in BVAR_NO_RESULT
            message = bvar_run() do
                write("$(c.name).mod", bvar_modfile(c))
                try
                    dynare(c.name, "stoponerror")
                    ""
                catch e
                    sprint(showerror, e)
                end
            end
            expected = get(BVAR_OTHER_MESSAGES, c.name, info.message)
            occursin(expected, message) || println(stderr, "  message: ", message)
            @test occursin(expected, message)
            info.failed || @test all(isnan, BVAR_FX[c.name][1]["posterior.1.S"]) && isfinite(only(BVAR_FX[c.name][1]["log_marginal_data_density"]))
            continue
        end
        bvar_run() do
            write("$(c.name).mod", bvar_modfile(c))
            context = dynare(c.name, "stoponerror")
            random = [split(x, '(')[1] for x in split(c.commands, " / ") if startswith(x, "bvar_") && !startswith(x, "bvar_density")]
            for command in random
                @test isfile("$(c.name)/$command/simulations.mat")
            end
            r = Dynare.bvar_results(context)
            # (nograph of an earlier command stays in force)
            graphs = !occursin("nograph", c.commands)
            @test length(r.forecast_graphs) == (graphs && "bvar_forecast" in random)
            @test length(r.irf_graphs) == (graphs && "bvar_irf" in random ? length(split(c.varobs)) : 0)
            @test all(isfile, vcat((g.files for g in [r.forecast_graphs; r.irf_graphs])...))
            commands = 0
            bvar_replay!(context, c.name) do k, command, r, used
                commands = k
                fixture = BVAR_FX[c.name][k]
                julia = bvar_quantities(command, r, split(c.varobs))
                @test Set(keys(julia)) == Set(keys(fixture))
                @test (used > 0) == (command != "bvar_density")
                # an improper prior (cases with bvar_prior_lambda <= 0 and no training sample): MATLAB's prior is NaN (or Inf), and its
                # marginal density a number that means nothing; NaN in Dynare.jl (README.md)
                improper = any(!isfinite, get(fixture, "prior.1.XXi", [0.0]))
                @test improper == (c.name in BVAR_IMPROPER_PRIOR)
                for (q, m) in fixture
                    haskey(julia, q) || continue
                    if improper && (q == "log_marginal_data_density" || occursin(r"^prior\.\d+\.(S|XXi|PhiHat)", q))
                        @test all(isnan, julia[q]) && length(julia[q]) == length(m)
                        continue
                    end
                    if c.name == "sw3_one_period" && occursin(r"^with_shocks.(Mean|Median|Var)|^no_shock.Var", q)
                        # forecast = 1: MATLAB returns a value per draw (the draws, and variances of one number), not
                        # the statistic (README.md)
                        i = findfirst(==(split(q, '.')[3]), split(c.varobs))
                        draws = r.sims_with_shocks[1, i, :]
                        @test length(julia[q]) == 1 && length(m) == size(r.sims_with_shocks, 3)
                        @test bvar_agrees(occursin("Var", q) ? zero(draws) : draws, m)
                        occursin("with_shocks.Mean", q) && @test only(julia[q]) ≈ mean(m) rtol = 1e-9
                        continue
                    end
                    ok = bvar_agrees(julia[q], m)
                    ok || println(stderr, "  $(c.name), command $k, $q")
                    @test ok
                end
            end
            @test commands == length(BVAR_FX[c.name])
        end
    end
end

# With Dynare.jl's own draws: the first forecast period, whose distribution is known. Without shocks y = x*Phi has mean x*PhiHat and variance
# x*XXi*x' * S/(df - ny - 1); with shocks (1 + x*XXi*x') * S/(df - ny - 1). 20001 draws; the mean within 4.5 standard errors, the
# variance within 5 % (its relative standard error is about sqrt(2/20001) = 1 %)
@testset "BVAR forecasts on Dynare.jl's draws" begin
    c = only(filter(c -> c.name == "sw3_noconstant", BVAR_CASE_LIST))
    bvar_run() do
        write("model.mod", bvar_modfile((c..., commands = "bvar_density(datafile = usmodel_data, first_obs = 71, nobs = 60) 1;")))
        context = dynare("model", "stoponerror")
        options = Dynare.BvarOptions(datafile = "usmodel_data", first_obs = 71, nobs = [60], forecast = 1, bvar_replic = 20000, irf = 2)
        varobs = String.(split(c.varobs))
        t = Dynare.bvar_toolbox(options, varobs, 2)
        r = Dynare.bvar_forecast!(context, 2; options = options, rng = MersenneTwister(1))
        x = [t.initval[2, :]; t.initval[1, :]; 1.0]
        V = t.posterior.S ./ (t.posterior.df - t.ny - 1)
        xx = dot(x, t.posterior.XXi, x)
        for (i, v) in enumerate(varobs), (s, factor) in ((r.no_shock, xx), (r.with_shocks, 1 + xx))
            variance = factor*V[i, i]
            @test abs(only(s["Mean"][v]) - dot(x, t.posterior.PhiHat[:, i])) <= 4.5*sqrt(variance/20001)
            @test abs(only(s["Var"][v])/variance - 1) <= 0.05
        end
        # the same draws give the same results
        r1 = deepcopy(Dynare.bvar_irf!(context, 2; options = options, rng = MersenneTwister(2)).irf)
        @test r1 == Dynare.bvar_irf!(context, 2; options = options, rng = MersenneTwister(2)).irf
    end
end

@testset "BVAR statements" begin
    function error_of(text, args...; name = "model")
        bvar_run() do
            write("$name.mod", text)
            try
                dynare(name, "stoponerror", args...)
                ""
            catch e
                sprint(showerror, e)
            end
        end
    end
    head = "var dy robs;\nvarexo e;\nmodel;\ndy = 0.5*dy(-1) + e;\nrobs = 0.5*robs(-1) + e;\nend;\nvarobs dy robs;\n"
    density = "bvar_density(datafile = usmodel_data, first_obs = 71) 1;\n"
    # the number of lags comes from a second run of the preprocessor, with dynare's -D
    guarded = head * "@#ifndef LAGS\n@#define LAGS = 1\n@#endif\nbvar_density(datafile = usmodel_data, first_obs = 71) @{LAGS};\n"
    unguarded = head * "bvar_density(datafile = usmodel_data, first_obs = 71) @{LAGS};\n"
    lags(text, args...) = bvar_run() do
        write("common.inc", head)
        write("model.mod", text)
        length(Dynare.bvar_results(dynare("model", "stoponerror", args...)).posterior)
    end
    @test lags(guarded, "-DLAGS=2") == 2
    @test lags(unguarded, "-DLAGS=2") == 2
    @test lags(guarded) == 1
    @test lags("@#include \"common.inc\"\n@#define LAGS = 3\nbvar_density(datafile = usmodel_data, first_obs = 71) @{LAGS};\n") == 3
    # options
    @test occursin("option xls_sheet is not supported", error_of(head * "bvar_density(datafile = usmodel_data, first_obs = 71, xls_sheet = a) 1;\n"))
    # options_ lines that another command could read, or that no BVAR command follows, are refused as before
    @test occursin("Unrecognized statement", error_of(head * "options_.irf = 5;\nstoch_simul(order = 1);\n" * density))
    @test occursin("Unrecognized statement", error_of(head * density * "options_.irf = 5;\n"))
    # a file without a model block, such as Dynare's own bvar_standalone.mod: both preprocessors accept it, but Dynare.jl can't set up a
    # model without equations (LinearRationalExpectations.Indices takes a maximum over no variable: ArgumentError), before any command
    # runs. (Models without lags are built since 2026-12-28; this is another case.)
    standalone = "var dy robs;\nvarobs dy robs;\n" * density
    @test Dynare.preprocessor_accepts(standalone)
    @test_broken bvar_run() do
        write("model.mod", standalone)
        length(Dynare.bvar_results(dynare("model", "stoponerror")).posterior) == 1
    end
end
