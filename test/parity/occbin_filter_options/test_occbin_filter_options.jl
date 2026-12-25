# Parity test: kalman_algo, lik_init, diffuse_filter and presample of the estimation command with OccBin constraints
# (piecewise Kalman filter, inversion filter and their smoothers) against MATLAB Dynare 7.2. Fixtures, criteria and
# how to regenerate them: README.md here.
using Dynare
using CSV
using Dynare.Printf: @printf   # Printf is not a test dependency
using Test

include(joinpath(@__DIR__, "..", "measured_noise.jl"))

const OFO_DIR = @__DIR__
const OFO_PARITY = joinpath(@__DIR__, "..")
const OFO_TOL = 1e-9
const OFO_INPUTS = [joinpath(OFO_PARITY, "occbin_nkm", "NKM_common.inc"), joinpath(OFO_PARITY, "occbin_nkm", "nkm_data.csv"),
                    joinpath(OFO_PARITY, "occbin_nkm", "full_7.2", "NKM_mh_mode_saved.mat"),
                    joinpath(OFO_PARITY, "occbin_ivf", "nkm_data_missing_ivf.csv"), joinpath(OFO_DIR, "nkm_rw.inc"),
                    (joinpath(OFO_DIR, "occopt_rw_$d.csv") for d in ("full", "late", "start", "gap"))...]

# Points of part b that are ill conditioned (the measured-noise criterion, ../measured_noise.jl): the piecewise Kalman
# filter with lik_init = 2. The initial variance is 10 for states whose standard deviations are near 0.005, and the forecast
# error variances of the first periods lose up to 10 digits: MATLAB's own objective moves by 2e-6 to 1e-2 there when the
# parameters move by 1e-13 (row `move`, measured at every point; for the terms of the periods the column `move` of
# fixtures_dlik.csv). Every point with that setting is listed, whatever its gap on the machine of the fixtures (first, only
# those that missed the plain tolerance on the Apple M4 were: other points missed it on the 2013 Mac Pro). The criterion
# keeps the plain rule wherever 10 * move doesn't exceed it.
ofo_ill_conditioned(filter, setting) = filter == "pkf" && startswith(setting, "lik2")
# the same for the variances of the smoother (part c, MATLAB's movement: rows `variance_move`)
const OFO_ILL_CONDITIONED_VARIANCES = ("pkf_lik2", "ivf_pkf_lik2", "rw_lik2")

# The variances of part c that MATLAB gets wrong: missing_DiffuseKalmanSmootherH3_Z.m leaves N_1 unchanged at an
# observation with Finf = 0 in a diffuse period. (case, variable, period) => MATLAB with that line corrected, where it
# differs from stock MATLAB by more than the tolerance (both from fixtures_fixed_n1.csv, whatever Dynare.jl gives). Tested with
# @test_broken here, and against the corrected MATLAB in test_occbin_fixed_n1.jl
function ofo_wrong_variances()
    values = Dict{NTuple{3, String}, Vector{Float64}}()
    for l in eachline(joinpath(OFO_DIR, "fixtures_fixed_n1.csv"))
        f = split(l, ',')
        !startswith(l, "#") && f[3] == "variance" && (values[(f[1], f[4], f[2])] = parse.(Float64, f[5:end]))
    end
    wrong = Dict{Tuple{String, String, Int}, Float64}()
    for ((case, var, variant), stock) in values
        variant == "stock" || continue
        for (t, (a, b)) in enumerate(zip(stock, values[(case, var, "fixed")]))
            abs(a - b) > OFO_TOL * max(1, abs(a)) && (wrong[(case, var, t)] = b)
        end
    end
    return wrong
end

ofo_fixture(file; kw...) = CSV.File(joinpath(OFO_DIR, file); comment = "#", stringtype = String, missingstring = "", kw...)
ofo_gap(j, m) = abs(j - m) / max(1, abs(m))
ofo_text(x) = coalesce(x, "")
ofo_clean(s) = strip(replace(replace(String(s), '"' => '\''), r"\s+" => " "))

# {name => lines} of each '=== name | description' section
function ofo_cases(file)
    cases = Pair{String, Vector{String}}[]
    for l in eachline(joinpath(OFO_DIR, file))
        if startswith(l, "===")
            push!(cases, strip(split(l[4:end], "|")[1]) => String[])
        elseif !startswith(l, "#") && !isempty(strip(l))
            push!(cases[end].second, l)
        end
    end
    return cases
end

# runs `lines` as a .mod file in a temporary folder with the input files: (context or nothing, error message)
function ofo_run(name, lines)
    mktempdir() do tmp
        foreach(f -> cp(f, joinpath(tmp, basename(f))), OFO_INPUTS)
        write(joinpath(tmp, name * ".mod"), join(lines, "\n") * "\n")
        redirect_stdout(devnull) do
            try
                cd(() -> dynare(joinpath(tmp, name * ".mod"), "stoponerror"), tmp), ""
            catch e
                nothing, String(ofo_clean(sprint(showerror, e)))
            end
        end
    end
end

@testset "OccBin with the options of the filter (MATLAB Dynare 7.2)" begin
    D = Dynare
    ofo_setup = Dict("pkf" => "likelihood_piecewise_kalman_filter", "ivf" => "likelihood_inversion_filter")

    @testset "part a: the estimation command" begin
        fx = ofo_fixture("fixtures_commands.csv")
        for (name, (inc, data, options)) in ofo_cases("cases_commands.txt"), filter in ("pkf", "ivf")
            at(q) = ofo_text(only(r.text for r in fx if r.case == name && r.filter == filter && r.quantity == q))
            setup = ofo_setup[filter] * (filter == "ivf" ? ", smoother_inversion_filter" : "")
            context, msg = ofo_run("a_$(name)_$filter",
                                   ["@#include \"$inc\"", "occbin_setup($setup);",
                                    "estimation(datafile='$data', nobs=20, mode_compute=0, mh_replic=0, nograph, plot_priors=0, $options);"])
            same = (context === nothing ? "error" : "ok") == at("status") && occursin(at("message"), msg)
            same || println("  $name $filter: MATLAB $(at("status")) $(at("message")); Julia: $(first(msg, 300))")
            @test same
        end
    end

    @testset "part b: the likelihoods" begin
        fx = ofo_fixture("fixtures_likelihood.csv"; types = Dict(:value => Float64))
        fd = ofo_fixture("fixtures_dlik.csv"; types = Dict(:value => Float64, :move => Float64))
        settings = Dict("default" => (0, 1, false, 0), "algo1" => (1, 1, false, 0), "algo3" => (3, 1, false, 0),
                        "lik2" => (0, 2, false, 0), "lik3" => (0, 3, false, 0), "diffuse" => (0, 1, true, 0),
                        "presample4" => (0, 1, false, 4), "presample50" => (0, 1, false, 50),
                        "lik2_presample4" => (1, 2, false, 4), "algo3_presample4" => (3, 1, false, 4))
        settings_rw = merge(settings, Dict("presample2" => (0, 3, false, 2), "presample4" => (3, 3, false, 4)))
        me = ["shocks;", "var pi; stderr 0.001;", "var ylev; stderr 0.002;", "end;"]
        files = Dict(("nkm", "full") => "nkm_data.csv", ("nkm", "missing") => "nkm_data_missing_ivf.csv")
        rows = Dict{NTuple{5, String}, Dict{String, Float64}}()
        for r in fx
            (ismissing(r.model) || r.quantity == "init_error" || r.quantity == "error") && continue
            get!(Dict{String, Float64}, rows, (r.model, r.filter, r.data, r.setting, r.point))[r.quantity] = r.value
        end
        dlik = Dict{NTuple{4, String}, Vector{NTuple{2, Float64}}}()
        for r in fd
            push!(get!(Vector{NTuple{2, Float64}}, dlik, (r.model, r.data, r.setting, r.point)), (r.value, coalesce(r.move, NaN)))
        end
        maxgap = 0.0
        ncompared = 0
        nill = 0
        nlistable = 0
        for (model, inc, extra, filters) in (("nkm", "NKM_common.inc", String[], ("pkf", "ivf")), ("rw", "nkm_rw.inc", String[], ("pkf", "ivf")),
                                             ("rwgap", "nkm_rw.inc", String[], ("pkf",)), ("rwme", "nkm_rw.inc", me, ("pkf",))), filter in filters
            context, msg = ofo_run("b_$(model)_$filter", ["@#include \"$inc\""; extra; "occbin_setup($(ofo_setup[filter]));"])
            @test context isa D.Context
            context isa D.Context || (println("  ", msg); continue)
            D.set_occbin_likelihood_trap!(context, false)     # stock Dynare 7.2 (PORTING_STATUS.md, "Local patches")
            varobs = context.work.observed_variables
            names = D.get_parameter_names(context.work.estimated_parameters)
            keys_ = sort!([k for k in keys(rows) if k[1] == model && k[2] == filter && !(k[4] in ("lik4", "lik5"))])
            @test !isempty(keys_)
            for data in unique(k[3] for k in keys_)
                file = get(files, (model, data), "occopt_rw_$data.csv")
                Y = D.get_transposed_data!(context, only(f for f in OFO_INPUTS if basename(f) == file), D.EstimationOptions().data,
                                           varobs, D.Undated(typemin(Int)), D.Undated(typemin(Int)), 120)
                objective = D.newrat_objective(context, Y, varobs)
                for k in keys_
                    k[3] == data || continue
                    ka, li, df, pre = (model == "nkm" ? settings : settings_rw)[k[4]]
                    context.work.likelihood = D.check_likelihood_options(
                        D.LikelihoodOptions(kalman_algo = ka, lik_init = li, diffuse_filter = df, presample = pre))
                    θ = [only(r.value for r in fx if ismissing(r.model) && r.point == k[5] && r.name == n) for n in names]
                    m = rows[k]
                    fval, code, penalty, lik = objective(θ)
                    g = isfinite(m["fval"]) ? ofo_gap(fval, m["fval"]) : (fval == m["fval"] ? 0.0 : Inf)
                    id = (k[1], k[3], k[4], k[5])
                    ill = ofo_ill_conditioned(filter, k[4]) && m["info1"] == 0 && isfinite(m["fval"])
                    isfinite(g) && !ill && (maxgap = max(maxgap, g))
                    ncompared += 1
                    ok = code == m["info1"] && ofo_gap(penalty, m["info4"]) <= OFO_TOL && (ill || g <= OFO_TOL)
                    ok || @printf("  %s: MATLAB info %d, %.17g, fval %.14g (moves by %.1e); Julia info %d, %.17g, fval %.14g; gap %.1e\n",
                                  join(k, " "), m["info1"], m["info4"], m["fval"], get(m, "move", NaN), code, penalty, fval, g)
                    @test code == m["info1"]
                    @test ofo_gap(penalty, m["info4"]) <= OFO_TOL
                    # the posterior density (the MCMC's)
                    lp = D.DSGELogPosteriorDensity(context, Y, varobs)(θ)
                    @test m["info1"] == 0 ? ofo_gap(-lp, fval) <= OFO_TOL : !isfinite(lp)
                    # the terms of each period (newrat's outer product of gradients)
                    d = get(dlik, id, NTuple{2, Float64}[])
                    compare = filter == "pkf" && !isempty(d)
                    compare && @test length(lik) - 1 == length(d)
                    if ill
                        c = measured_noise_check(join(k, " "), fval, m["fval"], get(m, "move", NaN))
                        nill += 1
                        nlistable += c.listable
                        @test c.ok
                        compare && @test measured_noise_check(join(k, " ") * " terms", lik[2:end], first.(d), last.(d)).ok
                    else
                        @test g <= OFO_TOL
                        compare && @test maximum(ofo_gap.(lik[2:end], first.(d))) <= OFO_TOL
                    end
                end
            end
        end
        @printf("  part b: %d evaluations, largest gap %.2e at the plain tolerance; %d points with lik_init = 2 (PKF), MATLAB's own movement above a tenth of the plain tolerance at %d\n",
                ncompared, maxgap, nill, nlistable)
        # the listing rests on MATLAB's measured movement
        @test nlistable > nill / 2
    end

    @testset "part c: the smoother" begin
        fx = ofo_fixture("fixtures_smoother.csv")
        fr = ofo_fixture("fixtures_smoother_regimes.csv")
        fs = ofo_fixture("fixtures_smoother_status.csv"; types = Dict(:value => Float64))
        vars = collect(propertynames(fx))[5:end]
        maxgap = 0.0
        wrong = ofo_wrong_variances()
        @test !isempty(wrong)
        nwrong = 0
        for (name, lines) in ofo_cases("cases_smoother.txt")
            context, msg = ofo_run("c_" * name, lines[2:end])
            status = ofo_text(only(r.text for r in fs if r.case == name && r.quantity == "status"))
            @test (context === nothing ? "error" : "ok") == status
            context === nothing && (println("  $name: ", first(msg, 500)); continue)
            s = context.results.model_results[1].estimation.smoother
            o = context.results.model_results[1].occbin.smoother
            for q in ("error_flag", "warning_flag"), r in fs
                r.case == name && r.quantity == q && @test getproperty(o, Symbol(q)) == r.value
            end
            endo, exo = String.(s.endogenous_names), String.(s.exogenous_names)
            gaps = Dict{String, Float64}()
            moves = Dict((r.period, v) => getproperty(r, v) for r in fx if r.case == name && r.quantity == "variance_move" for v in vars)
            noisy = NTuple{3, Float64}[]       # Julia, MATLAB, MATLAB's movement
            for r in fx
                (r.case == name && r.quantity != "variance_move") || continue
                for v in vars
                    x = getproperty(r, v)
                    ismissing(x) && continue
                    i = findfirst(==(String(v)), endo)
                    jl = if r.quantity == "smoothed"
                        i === nothing ? s.smoothed_shocks[r.period, findfirst(==(String(v)), exo)] : s.smoothed_variables[r.period, i]
                    elseif r.quantity == "updated"
                        s.updated_variables[r.period, i]
                    elseif r.quantity == "filtered"
                        s.filtered_variables_k_step_ahead[findfirst(==(r.step), s.filter_step_ahead), i, r.period]
                    else
                        s.state_uncertainty[i, i, r.period]
                    end
                    if r.quantity == "variance" && name in OFO_ILL_CONDITIONED_VARIANCES
                        push!(noisy, (jl, x, moves[(r.period, v)]))
                        continue
                    end
                    if r.quantity == "variance" && haskey(wrong, (name, String(v), r.period))
                        nwrong += 1
                        @test_broken ofo_gap(jl, x) <= OFO_TOL      # MATLAB's N_1 line (ofo_wrong_variances)
                        continue
                    end
                    gaps[r.quantity] = max(get(gaps, r.quantity, 0.0), ofo_gap(jl, x))
                end
            end
            for q in ("regime_history", "realtime_regime_history")
                rs = sort([r for r in fr if r.case == name && r.quantity == q], by = r -> r.period)
                isempty(rs) && continue
                ints(x) = parse.(Int, split(string(x)))
                hist = getproperty(o, Symbol(q))
                @test [(ints(r.regime), ints(r.start)) for r in rs] == [(Int.(h.regime[1]), Int.(h.regimestart[1])) for h in hist]
            end
            @test !isempty(gaps)
            maxgap = max(maxgap, maximum(values(gaps)))
            println("  $name: ", join(["$q $(round(g, sigdigits = 2))" for (q, g) in sort!(collect(gaps))], ", "))
            for (q, g) in gaps
                @test g <= OFO_TOL
            end
            if name in OFO_ILL_CONDITIONED_VARIANCES
                @test !isempty(noisy)
                c = measured_noise_check("$name variances", first.(noisy), getindex.(noisy, 2), last.(noisy))
                @test c.listable
                @test c.ok
            end
        end
        @printf("  part c: largest gap %.2e; %d variances that MATLAB's N_1 line makes wrong (@test_broken)\n", maxgap, nwrong)
    end
end
