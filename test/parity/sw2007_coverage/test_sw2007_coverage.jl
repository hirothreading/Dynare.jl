# Parity test: Smets and Wouters (2007) against MATLAB Dynare 7.2 for features otherwise tested on fs2000: missing
# observations in the linear likelihood and smoother, the filter options (kalman_algo, diffuse_filter, presample),
# smoother2histval(outfile) + histval_file + forecast, smoother_redux and frequentist_smoother = false.
# Fixtures, cases and how to regenerate them: README.md here (make_fixtures.m, run_matlab.sh).
# Tolerance: |Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|), the same NaN pattern.
using Dynare
using Dynare.Printf: @printf
using Test
include(joinpath(@__DIR__, "..", "preprocessor_binary.jl"))   # PP_72, PP_JULIA_SYNTAX

const SWC_DIR = @__DIR__
const SWC_TOL = 1e-9

# (run, object, name) => values
const SWC_FX = let d = Dict{Tuple{String, String, String}, Vector{Float64}}()
    for line in eachline(joinpath(SWC_DIR, "fixtures_values.csv"))
        startswith(line, "#") && continue
        f = split(line, ',')
        d[(String(f[1]), String(f[2]), String(f[3]))] = parse.(Float64, f[4:end])
    end
    d
end
# (run, kind, name) => value
const SWC_INFO = let d = Dict{Tuple{String, String, String}, String}()
    for line in eachline(joinpath(SWC_DIR, "fixtures_info.csv"))
        (startswith(line, "#") || startswith(line, "run,kind")) && continue
        f = split(line, ','; limit = 4)
        d[(String(f[1]), String(f[2]), String(f[3]))] = String(f[4])
    end
    d
end

function swc_gap(j, m)
    length(j) == length(m) || return Inf
    g = 0.0
    for (x, y) in zip(j, m)
        xn, yn = ismissing(x) || isnan(x), isnan(y)
        xn && yn && continue
        (xn || yn) && return Inf
        g = max(g, x == y ? 0.0 : abs(x - y) / max(1.0, abs(y)))
    end
    return g
end

swc_fx(run, object, name) = SWC_FX[(run, object, name)]
# the names of the fixture rows of an object of a run
swc_names(run, object) = sort([k[3] for k in keys(SWC_FX) if k[1] == run && k[2] == object])

function swc_report(run, what, g, n = 0)
    @printf("  %-22s %-34s gap %.1e%s\n", run, what, g, n > 0 ? " ($n series)" : "")
    return g
end

swc_error_message(f) =
    try
        f()
        nothing
    catch e
        sprint(showerror, e)
    end

function swc_inputs(tmp)
    for f in readdir(SWC_DIR)
        (endswith(f, ".mod") || f == "usmodel_data_missing.csv" || f == "matlab_sw_cov_hv.mat") &&
            cp(joinpath(SWC_DIR, f), joinpath(tmp, f))
    end
    S = joinpath(SWC_DIR, "..", "sw2007")
    for f in ("sw2007_common.inc", "usmodel_data.csv", "usmodel_mode.mat")
        cp(joinpath(S, f), joinpath(tmp, f))
    end
end

swc_dynare(tmp, name) = redirect_stdout(devnull) do
    cd(() -> dynare(joinpath(tmp, name * ".mod"), "stoponerror"), tmp)
end

# the observations (variable × period) of a data file, in the order of varobs
function swc_observations(tmp, context, datafile)
    D = Dynare
    varobs = context.work.observed_variables
    table = D.read_datafile(joinpath(tmp, datafile), varobs)
    names = D.column_labels(table)
    data = Matrix(table)
    Y = Matrix{Union{Missing, Float64}}(undef, length(varobs), size(data, 1))
    for (i, v) in enumerate(varobs), k in axes(data, 1)
        x = data[k, findfirst(==(Symbol(v)), names)]
        Y[i, k] = (ismissing(x) || isnan(x)) ? missing : Float64(x)
    end
    return Y, table
end

# θ in Dynare.jl's order from a fixture point (MATLAB's order, the parameter rows of `run`)
function swc_theta(context, run, x)
    D = Dynare
    n = count(k -> k[1] == run && k[2] == "parameter", keys(SWC_INFO))
    mnames = [SWC_INFO[(run, "parameter", string(i))] for i in 1:n]
    jnames = D.matlab_parameter_name.(D.get_parameter_names(context.work.estimated_parameters))
    return [x[findfirst(==(m), mnames)] for m in jnames]
end

# 1. the likelihood at fixed points: the variants of make_fixtures.m (kalman_algo, lik_init,
# use_univariate_filters_if_singularity_is_detected, presample, riccati_tol), with MATLAB's switch period
const SWC_VARIANTS = Dict(
    "ka0_rf" => (0, 1, true, 0, -1.0), "ka0_r6" => (0, 1, true, 0, 1e-6), "ka0_r3" => (0, 1, true, 0, 1e-3),
    "ka0_r2" => (0, 1, true, 0, 1e-2), "ka2_rf" => (2, 1, true, 0, -1.0), "ka2_r6" => (2, 1, true, 0, 1e-6),
    "ka2_r3" => (2, 1, true, 0, 1e-3), "ka2_r2" => (2, 1, true, 0, 1e-2), "li3_ka0_r6" => (0, 3, true, 0, 1e-6),
    "li3_ka4_r2" => (4, 3, true, 0, 1e-2),
    "ka1_rf" => (1, 1, true, 0, -1.0), "ka1_nouni_rf" => (1, 1, false, 0, -1.0),
    "ka2_nouni_rf" => (2, 1, false, 0, -1.0), "ka3_rf" => (3, 1, true, 0, -1.0), "ka4_rf" => (4, 1, true, 0, -1.0),
    "ka2_pre4_rf" => (2, 1, true, 4, -1.0), "ka0_pre4_rf" => (0, 1, true, 4, -1.0),
    "li3_ka3_r6" => (3, 3, true, 0, 1e-6), "li3_ka0_nouni_r6" => (0, 3, false, 0, 1e-6),
    "li3_ka3_pre4_r6" => (3, 3, true, 4, 1e-6), "li3_ka4_pre4_r6" => (4, 3, true, 4, 1e-6),
    "li3_ka1_r6" => (1, 3, true, 0, 1e-6), "li3_ka2_r6" => (2, 3, true, 0, 1e-6))

function swc_likelihood(tmp, run, datafile)
    D = Dynare
    src = read(joinpath(tmp, run * ".mod"), String)
    est = match(r"estimation\(([^;]*)\);", src)
    write(joinpath(tmp, "jl_" * run * ".mod"), replace(src, est.match => ""))
    context = swc_dynare(tmp, "jl_" * run)
    varobs = context.work.observed_variables
    Y, table = swc_observations(tmp, context, datafile)
    context.work.data = D.AxisArrayTable(Matrix(transpose(Y)), D.row_labels(table), Symbol.(varobs))
    nobs = size(Y, 2)
    ssws = D.SSWs(context, Y, varobs)
    tags = sort(unique([k[3] for k in keys(SWC_INFO) if k[1] == run && k[2] in ("info", "error")]))
    maxgap = 0.0
    for tag in tags
        variant, point = split(tag, '/')
        ka, li, uni, pre, rt = SWC_VARIANTS[variant]
        context.work.likelihood = D.LikelihoodOptions(kalman_algo = ka, lik_init = li,
                                                      use_univariate_filters_if_singularity_is_detected = uni,
                                                      presample = pre, riccati_tol = rt)
        θ = swc_theta(context, run, swc_fx(run, "point", String(point)))
        if haskey(SWC_INFO, (run, "error", tag))
            msg = swc_error_message(() -> D.loglikelihood(θ, context, Y, ssws))
            @test msg !== nothing && occursin(SWC_INFO[(run, "error", tag)], replace(msg, ',' => ';'))
            continue
        end
        @test SWC_INFO[(run, "info", tag)] == "0"
        ll = D.loglikelihood(θ, context, Y, ssws)
        sw = SWC_INFO[(run, "switch", tag)]
        start = sw == "none" ? nobs + 1 : parse(Int, last(split(sw))[2:end])
        g = swc_gap([ll], swc_fx(run, "loglik", tag))
        ref = swc_fx(run, "dlik", tag)
        gl = swc_gap(ssws.lik, ref)
        maxgap = max(maxgap, g, gl)
        if g > SWC_TOL || gl > SWC_TOL || ssws.steady_state_start[] != start
            @printf("  %-20s %-32s loglik Julia %.12g MATLAB %.12g gap %.2e; contributions gap %.2e (%d vs %d); steady state from %d (MATLAB %s)\n",
                    run, tag, ll, swc_fx(run, "loglik", tag)[1], g, gl, length(ssws.lik), length(ref),
                    ssws.steady_state_start[], sw)
        end
        @test g <= SWC_TOL
        @test gl <= SWC_TOL
        @test ssws.steady_state_start[] == start
    end
    @printf("  %-22s %d evaluations, largest gap %.2e\n", run, length(tags), maxgap)
end

# 2.-4. the smoother output of an estimation command: every series MATLAB's fixture of `run` has
function swc_smoother(context, run)
    s = context.results.model_results[1].estimation.smoother
    @test s !== nothing
    s === nothing && return
    idx = Dict(n => i for (i, n) in enumerate(s.endogenous_names))
    xidx = Dict(n => i for (i, n) in enumerate(s.exogenous_names))
    series = Dict("SmoothedVariables" => n -> s.smoothed_variables[:, idx[n]],
                  "UpdatedVariables" => n -> s.updated_variables[:, idx[n]],
                  "FilteredVariables" => n -> s.filtered_variables[:, idx[n]],
                  "SmoothedShocks" => n -> s.smoothed_shocks[:, xidx[n]],
                  "kstep1" => n -> s.filtered_variables_k_step_ahead[findfirst(==(1), s.filter_step_ahead), idx[n], :],
                  "kstep2" => n -> s.filtered_variables_k_step_ahead[findfirst(==(2), s.filter_step_ahead), idx[n], :],
                  "State_uncertainty" => n -> s.state_uncertainty[idx[n], idx[n], :])
    for (object, value) in sort(collect(series); by = first)
        names = swc_names(run, object)
        isempty(names) && continue
        g, worst = 0.0, ""
        for n in names
            gn = swc_gap(value(n), swc_fx(run, object, n))
            gn >= g && (worst = n)
            g = max(g, gn)
        end
        swc_report(run, object, g, length(names))
        g <= SWC_TOL || println("    largest gap: $worst, Julia ", first(value(worst), 3), " MATLAB ",
                                first(swc_fx(run, object, worst), 3), ", lengths ", length(value(worst)), " ",
                                length(swc_fx(run, object, worst)))
        @test g <= SWC_TOL
    end
end

# an estimation command with the smoother: options, smoother, Laplace approximation and log likelihood
function swc_estimation(tmp, run, datafile; θmode = nothing)
    D = Dynare
    context = swc_dynare(tmp, run)
    swc_smoother(context, run)
    lo = context.work.likelihood
    option(k) = parse(Float64, SWC_INFO[(run, "option", k)])
    @test lo.lik_init == option("lik_init")
    @test lo.kalman_algo == option("kalman_algo")
    @test lo.presample == option("presample")
    @test lo.use_univariate_filters_if_singularity_is_detected == (option("use_univariate_filters_if_singularity_is_detected") == 1)
    @test lo.riccati_tol == option("riccati_tol")
    g = swc_gap([context.results.model_results[1].estimation.marginal_density["LaplaceApproximation"]],
                swc_fx(run, "laplace", "all"))
    @test swc_report(run, "Laplace approximation", g) <= SWC_TOL
    Y, _ = swc_observations(tmp, context, datafile)
    θ = swc_theta(context, "sw_cov_lik", swc_fx("sw_cov_lik", "point", "mode"))
    ll = D.loglikelihood(θ, context, Y, D.SSWs(context, Y, context.work.observed_variables))
    g = swc_gap([ll], swc_fx(run, "loglik", "mode"))
    g <= SWC_TOL || println("    loglik Julia ", ll, " MATLAB ", swc_fx(run, "loglik", "mode"))
    @test swc_report(run, "log likelihood at the mode", g) <= SWC_TOL
    return context
end

# the forecast command after smoother2histval: M_.endo_histval, M_.exo_histval and oo_.forecast
function swc_histval_forecast(context, run)
    D = Dynare
    endo = String.(D.get_endogenous(context.symboltable))
    exo = String.(D.get_exogenous(context.symboltable))
    h = context.work.histval
    hv(j) = Float64[ismissing(x) ? NaN : x for x in h[:, j]]
    for (object, names, offset) in (("endo_histval", endo, 0), ("exo_histval", exo, length(endo)))
        @test sort(names) == swc_names(run, object)
        g, worst = 0.0, ""
        for (j, n) in enumerate(names)
            gj = swc_gap(hv(offset + j), swc_fx(run, object, n))
            gj >= g && (worst = n)
            g = max(g, gj)
        end
        swc_report(run, object, g, length(names))
        j = findfirst(==(worst), names)
        g <= SWC_TOL || println("    $worst: Julia ", hv(offset + j), " MATLAB ", swc_fx(run, object, worst))
        @test g <= SWC_TOL
    end
    fr = D.forecast_results(context)
    @test fr isa D.ForecastResults
    fr isa D.ForecastResults || return
    @test fr.task == "simul"
    @test fr.horizon == 8
    for object in ("Mean", "HPDinf", "HPDsup", "HPDinf_ME", "HPDsup_ME")
        key = (run, "forecast_vars", object)
        jl = getfield(fr, Symbol(object))
        if !haskey(SWC_INFO, key)
            @test isempty(jl)
            continue
        end
        vars = split(SWC_INFO[key])
        @test sort(collect(keys(jl))) == sort(vars)
        g = maximum(haskey(jl, v) ? swc_gap(jl[v], swc_fx(run, "forecast." * object, String(v))) : Inf for v in vars)
        swc_report(run, "forecast " * object, g, length(vars))
        g <= SWC_TOL || println("    y: Julia ", get(jl, "y", nothing), " MATLAB ", swc_fx(run, "forecast." * object, "y"))
        @test g <= SWC_TOL
    end
end

@testset verbose = true "Smets and Wouters (2007) coverage (MATLAB Dynare 7.2)" begin
    D = Dynare
    tmp = mktempdir()
    swc_inputs(tmp)

    @testset "likelihood with missing observations" begin
        swc_likelihood(tmp, "sw_cov_lik_missing", "usmodel_data_missing.csv")
    end

    @testset "likelihood: filter options" begin
        swc_likelihood(tmp, "sw_cov_lik", "usmodel_data.csv")
    end

    @testset "estimation with missing observations: $run" for run in ("sw_cov_missing", "sw_cov_missing_ka2",
                                                                      "sw_cov_missing_redux")
        swc_estimation(tmp, run, "usmodel_data_missing.csv")
    end

    @testset "estimation: filter options: $run" for run in ("sw_cov_ka1", "sw_cov_ka2", "sw_cov_ka2_pre4",
                                                             "sw_cov_ka3", "sw_cov_ka4", "sw_cov_diffuse")
        swc_estimation(tmp, run, "usmodel_data.csv")
    end

    @testset "estimation: errors: $run" for run in ("sw_cov_err_diffuse_ka1", "sw_cov_err_diffuse_ka2",
                                                     "sw_cov_err_li2_ka3", "sw_cov_err_li2_diffuse")
        msg = swc_error_message(() -> swc_dynare(tmp, run))
        expected = SWC_INFO[(run, "error", "dynare")]
        ok = msg !== nothing && occursin(expected, replace(msg, ',' => ';'))
        ok || println("    $run: MATLAB \"$expected\", Dynare.jl ", msg === nothing ? "no error" : first(msg, 300))
        @test ok
    end

    @testset "smoother2histval, histval_file and forecast" begin
        local context = nothing
        @testset "estimation" begin
            context = swc_estimation(tmp, "sw_cov_s2h", "usmodel_data.csv")
        end
        @testset "the file smoother2histval wrote" begin
            jl = D.MAT.matread(joinpath(tmp, "sw_cov_hv.mat"))
            ml = D.MAT.matread(joinpath(tmp, "matlab_sw_cov_hv.mat"))
            @test sort(collect(keys(jl))) == sort(collect(keys(ml)))
            @test jl["INIT__"] == ml["INIT__"] == "1Y"
            @test jl["FREQ__"] == ml["FREQ__"] == 1
            jnames = String.(vec(jl["NAMES__"]))
            @test sort(jnames) == sort(String.(vec(ml["NAMES__"])))
            @test size(jl["DATA__"]) == size(ml["DATA__"])
            g = maximum(swc_gap(jl["DATA__"][:, i], swc_fx("sw_cov_s2h", "file", n)) for (i, n) in enumerate(jnames))
            @test swc_report("sw_cov_s2h", "file sw_cov_hv.mat", g, length(jnames)) <= SWC_TOL
        end
        @testset "histval_file and forecast" begin
            swc_histval_forecast(context, "sw_cov_s2h")
        end
        @testset "histval_file on MATLAB's file, and forecast" begin
            src = read(joinpath(tmp, "sw_cov_s2h.mod"), String)
            write(joinpath(tmp, "jl_s2h_matlab_file.mod"),
                  replace(src, "histval_file(datafile='sw_cov_hv.mat')" => "histval_file(datafile='matlab_sw_cov_hv.mat')"))
            swc_histval_forecast(swc_dynare(tmp, "jl_s2h_matlab_file"), "sw_cov_s2h")
        end
    end

    @testset "smoother2histval without outfile and forecast" begin
        local context = nothing
        @testset "estimation" begin
            context = swc_estimation(tmp, "sw_cov_s2h_direct", "usmodel_data.csv")
        end
        @testset "histval and forecast" begin
            swc_histval_forecast(context, "sw_cov_s2h_direct")
        end
    end

    @testset "smoother_redux" begin
        swc_estimation(tmp, "sw_cov_redux", "usmodel_data.csv")
    end

    @testset "frequentist_smoother = false" begin
        # MATLAB stores no smoother field (fixtures_info.csv: present = 0), with smoother and
        # filter_step_ahead given; with forecast = 4 it stops in forecasts.run ("Unrecognized field name")
        @test all(SWC_INFO[("sw_cov_nofreq", "present", f)] == "0"
                  for f in ("SmoothedVariables", "UpdatedVariables", "FilteredVariables", "SmoothedShocks"))
        @test haskey(SWC_INFO, ("sw_cov_nofreq_fc", "error", "dynare"))
        for run in ("sw_cov_nofreq", "sw_cov_nofreq_fc")
            src = read(joinpath(tmp, run * ".mod"), String)
            if PP_72
                write(joinpath(tmp, "jl_" * run * ".mod"), src)
                msg = swc_error_message(() -> (context = swc_dynare(tmp, "jl_" * run)))
                if run == "sw_cov_nofreq"
                    @test msg === nothing
                    msg === nothing && @test swc_dynare(tmp, "jl_" * run).results.model_results[1].estimation.smoother === nothing
                else
                    @test msg !== nothing && occursin("frequentist_smoother", msg)
                end
                continue
            end
            # the pinned preprocessor (7.0) rejects the option: a syntax error where MATLAB 7.2 runs
            # (sw_cov_nofreq), or instead of the error about frequentist_smoother (sw_cov_nofreq_fc,
            # where MATLAB stops too)
            if run == "sw_cov_nofreq"
                @test_broken swc_dynare(tmp, run) isa D.Context
            else
                @test_broken occursin("frequentist_smoother", something(swc_error_message(() -> swc_dynare(tmp, run)), ""))
            end
            # the same statement with the option added to the parsed estimation command
            write(joinpath(tmp, "jl_" * run * ".mod"), replace(src, ", frequentist_smoother=false" => "",
                                                               ", forecast=4" => ""))
            context = swc_dynare(tmp, "jl_" * run)
            field = only(st for st in D.JSON.parsefile(joinpath(tmp, "jl_" * run, "model", "json", "modfile.json");
                                                       dicttype = Dict{String, Any})["statements"]
                         if st["statementName"] == "estimation")
            field["options"]["frequentist_smoother"] = false
            run == "sw_cov_nofreq_fc" && (field["options"]["forecast"] = 4)
            results = context.results.model_results[1].estimation
            results.smoother = nothing
            msg = swc_error_message(() -> redirect_stdout(() -> cd(() -> D.estimation!(context, field), tmp), devnull))
            if run == "sw_cov_nofreq"
                @test msg === nothing
                @test results.smoother === nothing
                g = swc_gap([results.marginal_density["LaplaceApproximation"]], swc_fx(run, "laplace", "all"))
                @test swc_report(run, "Laplace approximation", g) <= SWC_TOL
            else
                @test msg !== nothing && occursin("frequentist_smoother", msg)
                msg === nothing || println("    $run: ", first(msg, 200))
            end
        end
    end
end
