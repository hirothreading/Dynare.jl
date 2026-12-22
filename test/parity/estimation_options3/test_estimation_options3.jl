# Parity test: the smoother of the estimation command with the diffuse filter (lik_init = 3) and
# smoother2histval(outfile = ...) against MATLAB Dynare 7.2. Fixtures, cases and how to regenerate
# them: README.md here (make_fixtures.m, run_matlab.sh). Each fixture .mod runs through dynare() in a
# temporary folder, with `options_.riccati_tol = -1;` before its estimation command, as the copy
# MATLAB ran.
using Dynare
using LinearAlgebra
using Dynare.Printf: @printf
using Test
include(joinpath(@__DIR__, "..", "preprocessor_binary.jl"))   # PP_STOCK_72

const EO3_DIR = @__DIR__
const EO3_PARITY = joinpath(EO3_DIR, "..")
const EO3_TOL = 1e-9     # |Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)

function eo3_read_values(path)
    fx = Dict{Tuple{String, String, String}, Vector{Float64}}()
    for line in eachline(path)
        startswith(line, "#") && continue
        f = split(line, ',')
        fx[(String(f[1]), String(f[2]), String(f[3]))] = parse.(Float64, f[4:end])
    end
    return fx
end

function eo3_read_info(path)
    rows = NamedTuple{(:run, :kind, :name, :value), NTuple{4, String}}[]
    for line in eachline(path)
        (startswith(line, "#") || startswith(line, "run,kind")) && continue
        f = split(line, ','; limit = 4)
        push!(rows, (run = String(f[1]), kind = String(f[2]), name = String(f[3]), value = length(f) > 3 ? String(f[4]) : ""))
    end
    return rows
end

function eo3_full_filter(modfile)
    text = read(modfile, String)
    count("estimation(", text) == 1 || error("one estimation command expected in $modfile")
    write(modfile, replace(text, "estimation(" => "options_.riccati_tol = -1;\nestimation("))
end

# the inputs in `tmp`; each .mod gets MATLAB's `options_.riccati_tol = -1;` before its estimation
# command (the full Kalman filter in every period), as make_fixtures.m writes the copies MATLAB ran
# (there in a verbatim block)
function eo3_inputs(tmp)
    for f in readdir(EO3_DIR)
        any(endswith(f, e) for e in (".mod", ".inc", ".csv", ".mat")) && cp(joinpath(EO3_DIR, f), joinpath(tmp, f))
        endswith(f, ".mod") && eo3_full_filter(joinpath(tmp, f))
    end
    cp(joinpath(EO3_PARITY, "fs2000_likelihood", "fs2000_data.csv"), joinpath(tmp, "fs2000_data.csv"))
    cp(joinpath(EO3_PARITY, "mode_file", "fs2000_rho005_mode.mat"), joinpath(tmp, "fs2000_rho005_mode.mat"))
    cp(joinpath(EO3_PARITY, "trend_models", "data.csv"), joinpath(tmp, "data.csv"))
end

eo3_dynare(tmp, name) = cd(() -> dynare(joinpath(tmp, name * ".mod"), "stoponerror"), tmp)

function eo3_error_message(f)
    try
        f()
    catch e
        return sprint(showerror, e)
    end
    return nothing
end

eo3_gap(a, b) = length(a) != length(b) ? Inf :
    maximum((isnan(x) && isnan(y)) ? 0.0 : (isnan(x) || isnan(y)) ? Inf : abs(x - y) / max(1.0, abs(y))
            for (x, y) in zip(a, b); init = 0.0)

# the Julia value of a fixture row of the smoother
function eo3_smoother_value(context, object, name)
    results = context.results.model_results[1]
    s = results.estimation.smoother
    si = results.estimation.smoother_info
    idx(v) = findfirst(==(v), s.endogenous_names)
    if object == "SmoothedVariables"
        return s.smoothed_variables[:, idx(name)]
    elseif object == "UpdatedVariables"
        return s.updated_variables[:, idx(name)]
    elseif object == "FilteredVariables"
        return s.filtered_variables[:, idx(name)]
    elseif object == "SmoothedShocks"
        return s.smoothed_shocks[:, findfirst(==(name), s.exogenous_names)]
    elseif object == "Smoother.Constant"
        return [si.constant[idx(name)]]
    elseif object == "Smoother.SteadyState"
        return si.steady_state
    elseif object == "Smoother.TrendCoeffs"
        return si.trend_coeffs
    elseif object == "Smoother.Trend"
        # store_smoother_results.m: g (first_obs + t - 1) for the observed variables, 0 for the others
        i = idx(name)
        observed = name in s.observed_names
        return [observed ? si.trend_coeffs[i] * (si.first_obs + t - 1) : 0.0 for t in 1:si.nobs]
    elseif startswith(object, "FilteredVariablesKStepAhead.step")
        k = parse(Int, object[length("FilteredVariablesKStepAhead.step")+1:end])
        return s.filtered_variables_k_step_ahead[findfirst(==(k), s.filter_step_ahead), idx(name), :]
    end
    return nothing
end

const EO3_SMOOTHER_OBJECTS = ("SmoothedVariables", "UpdatedVariables", "FilteredVariablesKStepAhead", "FilteredVariables",
                              "SmoothedShocks", "Smoother.Constant", "Smoother.SteadyState", "Smoother.TrendCoeffs",
                              "Smoother.Trend")

eo3_object_group(o) = (k = findfirst(p -> startswith(o, p), EO3_SMOOTHER_OBJECTS)) === nothing ? nothing :
                      EO3_SMOOTHER_OBJECTS[k]

# compares every smoother row of `fixture_run` with the smoother of `context`; returns the largest gap
function eo3_check_smoother(context, fx, fixture_run; label = fixture_run)
    gaps = Dict{String, Float64}()
    rows = sort([k for k in keys(fx) if k[1] == fixture_run && eo3_object_group(k[2]) !== nothing])
    @test !isempty(rows)
    for k in rows
        v = eo3_smoother_value(context, k[2], k[3])
        g = v === nothing ? Inf : eo3_gap(v, fx[k])
        group = eo3_object_group(k[2])
        gaps[group] = max(get(gaps, group, 0.0), g)
        g <= EO3_TOL || @printf("    %s %s %s: gap %.2e\n", label, k[2], k[3], g)
        @test g <= EO3_TOL
    end
    for (group, g) in sort(collect(gaps))
        @printf("  %-24s %-30s max gap %.1e\n", label, group, g)
    end
    return maximum(values(gaps))
end

function eo3_check_likelihood(context, fx, info, run, datafile)
    D = Dynare
    ep = context.work.estimated_parameters
    names = D.matlab_parameter_name.(D.get_parameter_names(ep))
    pnames = [r.value for r in sort([r for r in info if r.run == run && r.kind == "parameter"], by = r -> parse(Int, r.name))]
    @test sort(pnames) == sort(names)
    perm = [findfirst(==(n), pnames) for n in names]
    varobs = context.work.observed_variables
    obs = D.get_transposed_data!(context, datafile, D.EstimationOptions().data, varobs,
                                 D.Undated(2), D.Undated(typemin(Int)), 100)
    ssws = D.SSWs(context, obs, varobs)
    for p in ("initial_values", "prior_mean")
        θ = fx[(run, "point.$p", "all")][perm]
        logprior = D.logpriordensity(θ, ep)
        loglik = D.loglikelihood(θ, context, obs, ssws)
        g = (eo3_gap([logprior], fx[(run, "logprior", p)]), eo3_gap([loglik], fx[(run, "loglik", p)]),
             eo3_gap([logprior + loglik], fx[(run, "logpost", p)]))
        @printf("  %-24s %-30s gaps prior %.1e, loglik %.1e, posterior %.1e\n", run, "at $p", g...)
        @test all(g .<= EO3_TOL)
    end
end

@testset "estimation smoother with the diffuse filter, smoother2histval(outfile) (MATLAB Dynare 7.2)" begin
    D = Dynare
    fx = eo3_read_values(joinpath(EO3_DIR, "fixtures_values.csv"))
    info = eo3_read_info(joinpath(EO3_DIR, "fixtures_info.csv"))
    mktempdir() do tmp
        eo3_inputs(tmp)

        @testset "diffuse filter on the trend model (observation trends, a unit root)" begin
            # tm_est: diffuse_filter (multivariate: missing_DiffuseKalmanSmootherH1_Z.m in MATLAB);
            # tm_est_ka4: kalman_algo = 4 (MATLAB's univariate missing_DiffuseKalmanSmootherH3_Z.m;
            # Dynare.jl's multivariate smoother gives the same values); tm_est_2obs: two observed
            # variables, one unit root: MATLAB switches to the univariate smoother (H3_Z), KalmanFilterTools
            # takes its univariate steps where Finf is singular
            for run in ("tm_est", "tm_est_ka4", "tm_est_2obs")
                context = eo3_dynare(tmp, run)
                results = context.results.model_results[1]
                @test context.work.likelihood.lik_init == 3
                @test results.estimation.smoother_info.kalman_algo == (run == "tm_est_ka4" ? 4 : 3)
                eo3_check_smoother(context, fx, run)
                eo3_check_likelihood(context, fx, info, run, joinpath(tmp, "data.csv"))
                # not available on this path (MATLAB's oo_.Smoother.Init_State_Vector): the smoothed
                # state in period 0 of the diffuse smoother is not returned by KalmanFilterTools
                @test_broken eo3_gap(results.estimation.smoother.initial_state, fx[(run, "Smoother.Init_State_Vector", "all")]) <= EO3_TOL
            end
        end

        @testset "diffuse filter on fs2000 (stationary: no diffuse period)" begin
            context = eo3_dynare(tmp, "fs_diffuse")
            @test context.work.likelihood.lik_init == 3
            g1 = eo3_check_smoother(context, fx, "fs_diffuse")
            # MATLAB's own diffuse and non-diffuse smoothers agree, and so does Dynare.jl's
            g2 = eo3_check_smoother(context, fx, "fs_nodiffuse"; label = "fs_diffuse vs nodiffuse")
            g3 = maximum(eo3_gap(fx[k], fx[("fs_nodiffuse", k[2], k[3])]) for k in keys(fx)
                         if k[1] == "fs_diffuse" && eo3_object_group(k[2]) !== nothing)
            @printf("  MATLAB fs_diffuse vs fs_nodiffuse: max gap %.1e\n", g3)
            @test g3 <= EO3_TOL
        end

        @testset "frequentist_smoother = false: no classical smoother" begin
            # dynare_estimation_1.m (Dynare 7.2, lines 596-609): without an MCMC the smoothed
            # variables come from the classical smoother, which this option turns off (no MATLAB
            # fixture: MATLAB then stores no oo_.SmoothedVariables; the default is tested above).
            # The 7.2 preprocessor accepts the option; the pinned one rejects it (syntax error), so
            # the estimation statement of fs_nodiffuse.mod is run again with the option added
            text = read(joinpath(tmp, "fs_nodiffuse.mod"), String)
            @test occursin("smoother, consider_all_endogenous", text)
            write(joinpath(tmp, "fs_nofreq.mod"), replace(text, "smoother, consider_all_endogenous" =>
                                                          "smoother, frequentist_smoother=false, consider_all_endogenous"))
            if PP_STOCK_72
                # the 7.2 preprocessor (DYNARE_PREPROCESSOR): the option from the .mod file
                ctx = eo3_dynare(tmp, "fs_nofreq")
                @test ctx isa D.Context
                @test ctx isa D.Context && ctx.results.model_results[1].estimation.smoother === nothing
            else
                # (a preprocessor error is printed and dynare returns no context)
                @test_broken eo3_dynare(tmp, "fs_nofreq") isa D.Context
            end
            write(joinpath(tmp, "fs_nofreq.mod"), text)
            ctx = eo3_dynare(tmp, "fs_nofreq")
            @test ctx.results.model_results[1].estimation.smoother !== nothing
            field = only(st for st in D.JSON.parsefile(joinpath(tmp, "fs_nofreq", "model", "json", "modfile.json");
                                                       dicttype = Dict{String, Any})["statements"]
                         if st["statementName"] == "estimation")
            field["options"]["frequentist_smoother"] = false
            # the first run's results are removed, to see that this run stores none
            ctx.results.model_results[1].estimation.smoother = nothing
            cd(() -> D.estimation!(ctx, field), tmp)
            @test ctx.results.model_results[1].estimation.smoother === nothing
        end

        @testset "what the diffuse smoother doesn't support raises an error" begin
            text = read(joinpath(tmp, "fs_diffuse.mod"), String)
            for (option, message) in
                ("filter_covariance" => "filter_covariance, filter_decomposition and smoothed_state_uncertainty with the diffuse filter",
                 "smoothed_state_uncertainty" => "filter_covariance, filter_decomposition and smoothed_state_uncertainty with the diffuse filter",
                 "smoother_redux" => "smoother_redux with the diffuse filter",
                 "forecast=4" => "the forecast option with the diffuse filter",
                 "moments_varendo" => "moments_varendo with the diffuse filter",
                 "mh_replic=10" => "the smoother after an MCMC (smoother or filter_step_ahead with mh_replic > 0) with the diffuse filter")
                name = "jl_diffuse_" * replace(option, "=" => "_")
                mod = option == "mh_replic=10" ? replace(text, "mh_replic=0" => option) :
                      replace(text, "diffuse_filter," => "diffuse_filter, $option,")
                write(joinpath(tmp, name * ".mod"), mod)
                msg = eo3_error_message(() -> eo3_dynare(tmp, name))
                ok = msg !== nothing && occursin(message, msg)
                ok || println("    $option: ", msg === nothing ? "no error" : first(msg, 300))
                @test ok
            end
            # trends without the diffuse filter: still an error
            ttext = read(joinpath(tmp, "tm_est.mod"), String)
            write(joinpath(tmp, "jl_trend_nodiffuse.mod"), replace(ttext, "diffuse_filter, " => "lik_init=2, "))
            msg = eo3_error_message(() -> eo3_dynare(tmp, "jl_trend_nodiffuse"))
            @test msg !== nothing && occursin("estimation: models with deterministic or observation trends are not supported yet", msg)
        end

        @testset "smoother2histval(outfile = ...)" begin
            context = eo3_dynare(tmp, "fs_s2h")
            for f in ("fs_hv_42", "fs_hv_swap", "fs_hv_last")
                jl = D.MAT.matread(joinpath(tmp, f * ".mat"))
                ml = D.MAT.matread(joinpath(tmp, "matlab_" * f * ".mat"))
                # the same variables of the file (dseries.save) and the same values
                @test sort(collect(keys(jl))) == sort(collect(keys(ml)))
                @test jl["INIT__"] == ml["INIT__"] == "1Y"
                @test jl["FREQ__"] == ml["FREQ__"] == 1
                jnames = String.(vec(jl["NAMES__"]))
                mnames = String.(vec(ml["NAMES__"]))
                # MATLAB orders the default variables as its decision rule (fieldnames of
                # oo_.SmoothedVariables), Dynare.jl in declaration order
                @test sort(jnames) == sort(mnames)
                @test size(jl["DATA__"]) == size(ml["DATA__"])
                g = 0.0
                for (i, n) in enumerate(jnames)
                    g = max(g, eo3_gap(jl["DATA__"][:, i], fx[("fs_s2h", "file.$f", n)]))
                end
                @printf("  %-24s %-30s max gap %.1e (%d variables)\n", "fs_s2h", f * ".mat", g, length(jnames))
                @test g <= EO3_TOL
            end
            # invars and outvars: the columns are named after invars, as MATLAB
            @test String.(vec(D.MAT.matread(joinpath(tmp, "fs_hv_swap.mat"))["NAMES__"])) == ["k", "c", "e_a"]
            # the round trip: histval_file reads the file back (MATLAB's M_.endo_histval and exo_histval)
            h = context.work.histval
            endo = D.get_endogenous(context.symboltable)
            exo = D.get_exogenous(context.symboltable)
            g = 0.0
            hv(j) = Float64[ismissing(x) ? NaN : x for x in h[:, j]]
            for (j, n) in enumerate(endo)
                haskey(fx, ("fs_s2h", "endo_histval", n)) || continue
                gj = eo3_gap(hv(j), fx[("fs_s2h", "endo_histval", n)])
                if startswith(n, "AUX_ENDO_LEAD")
                    # histval_file (src/initialization.jl): MATLAB's dynamic_set_auxiliary_series
                    # leaves an auxiliary variable for a lead NaN (it can't be computed from the
                    # file's single row), Dynare.jl stores 0; the value is never used by a simulation
                    @test_broken gj <= EO3_TOL
                    continue
                end
                gj <= EO3_TOL || println("    endo_histval $n: Julia ", hv(j), " MATLAB ", fx[("fs_s2h", "endo_histval", n)])
                g = max(g, gj)
            end
            for (j, n) in enumerate(exo)
                gj = eo3_gap(hv(length(endo) + j), fx[("fs_s2h", "exo_histval", n)])
                gj <= EO3_TOL || println("    exo_histval $n: Julia ", hv(length(endo) + j), " MATLAB ", fx[("fs_s2h", "exo_histval", n)])
                g = max(g, gj)
            end
            @printf("  %-24s %-30s max gap %.1e\n", "fs_s2h", "histval_file(fs_hv_42.mat)", g)
            @test g <= EO3_TOL
            # MATLAB's own file read by Dynare.jl's histval_file gives the same initial conditions
            text = read(joinpath(tmp, "fs_s2h.mod"), String)
            write(joinpath(tmp, "jl_s2h_matlab_file.mod"), replace(text, "histval_file(datafile='fs_hv_42.mat');" =>
                                                                     "histval_file(datafile='matlab_fs_hv_42.mat');"))
            context2 = eo3_dynare(tmp, "jl_s2h_matlab_file")
            @test isequal(context2.work.histval[:, 1:length(endo)], h[:, 1:length(endo)]) ||
                  eo3_gap(Float64.(vec(context2.work.histval)), Float64.(vec(h))) <= EO3_TOL
            msg = eo3_error_message(() -> begin
                write(joinpath(tmp, "jl_s2h_ext.mod"), replace(text, "outfile=fs_hv_last" => "outfile='fs_hv_last.csv'"))
                eo3_dynare(tmp, "jl_s2h_ext")
            end)
            @test msg !== nothing && occursin("if outfile has an extension, it must be .mat", msg)
        end

        @testset "smoother2histval(outfile = ...) after the OccBin smoother (NKM)" begin
            # ../occbin_nkm/nkm_pkf_smoother_histval_outfile.mod wrote MATLAB's
            # ../small_commands/nkm_histval_42.mat (see the README there)
            nkm = joinpath(EO3_PARITY, "occbin_nkm")
            dir = mkpath(joinpath(tmp, "nkm"))
            for f in ("NKM_common.inc", "nkm_data.csv", "nkm_pkf_smoother_histval_outfile.mod")
                cp(joinpath(nkm, f), joinpath(dir, f))
            end
            cp(joinpath(nkm, "full_7.2", "NKM_mh_mode_saved.mat"), joinpath(dir, "NKM_mh_mode_saved.mat"))
            cd(() -> dynare(joinpath(dir, "nkm_pkf_smoother_histval_outfile.mod"), "stoponerror"), dir)
            jl = D.MAT.matread(joinpath(dir, "nkm_histval_42.mat"))
            ml = D.MAT.matread(joinpath(EO3_PARITY, "small_commands", "nkm_histval_42.mat"))
            @test sort(collect(keys(jl))) == sort(collect(keys(ml)))
            jnames = String.(vec(jl["NAMES__"]))
            mnames = String.(vec(ml["NAMES__"]))
            @test sort(jnames) == sort(mnames)
            @test size(jl["DATA__"]) == size(ml["DATA__"])
            g = maximum(eo3_gap(jl["DATA__"][:, i], ml["DATA__"][:, findfirst(==(n), mnames)]) for (i, n) in enumerate(jnames))
            @printf("  %-24s %-30s max gap %.1e (%d variables)\n", "nkm", "nkm_histval_42.mat", g, length(jnames))
            @test g <= EO3_TOL
        end
    end
end
