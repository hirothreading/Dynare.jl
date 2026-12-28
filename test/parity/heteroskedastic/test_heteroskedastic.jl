# Parity test: the block heteroskedastic_shocks and the option heteroskedastic_filter against MATLAB Dynare 7.2, for the
# likelihood, the smoother of estimation, calib_smoother and shock_decomposition, and the piecewise Kalman filter and
# smoother of OccBin. The runs are the lines of cases.txt; the fixtures and how they were made: README.md here.
using Dynare
using LinearAlgebra
using Dynare.Printf: @printf   # Printf is not a test dependency
using Test

include(joinpath(@__DIR__, "..", "preprocessor_binary.jl"))
include(joinpath(@__DIR__, "..", "measured_noise.jl"))

const HET_DIR = @__DIR__
const HET_PARITY = joinpath(HET_DIR, "..")
const HET_TOL = 1e-9     # |Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)

# the variants of make_fixtures.m: kalman_algo, lik_init, use_univariate_filters_if_singularity_is_detected, presample
const HET_VARIANTS = Dict("ka0" => (0, 1, true, 0), "ka0_nouni" => (0, 1, false, 0), "ka1" => (1, 1, true, 0),
                          "ka2" => (2, 1, true, 0), "ka0_pre4" => (0, 1, true, 4), "ka2_pre4" => (2, 1, true, 4),
                          "li2_ka0" => (0, 2, true, 0), "li2_ka2" => (2, 2, true, 0), "li3_ka0" => (0, 3, true, 0),
                          "li3_ka0_nouni" => (0, 3, false, 0), "li3_ka3" => (3, 3, true, 0), "li3_ka4" => (4, 3, true, 0),
                          "li3_ka3_pre1" => (3, 3, true, 1), "li3_ka4_pre3" => (4, 3, true, 3), "li3_ka0_pre2" => (0, 3, true, 2), "li4_ka0" => (0, 4, true, 0),
                          "li5_ka0" => (0, 5, true, 0))
const HET_COMMON = "mode_compute=0, mh_replic=0, plot_priors=0, nograph, nodiagnostic, consider_all_endogenous, "

const HET_CASES = [String.(strip.(split(l, " | "))) for l in eachline(joinpath(HET_DIR, "cases.txt"))
                   if !isempty(strip(l)) && !startswith(l, "#")]

const HET_FX = let fx = Dict{String, Vector{Tuple{String, String, Vector{Float64}}}}()
    for line in eachline(joinpath(HET_DIR, "fixtures_values.csv"))
        startswith(line, "#") && continue
        f = split(line, ',')
        push!(get!(() -> [], fx, String(f[1])), (String(f[2]), String(f[3]), parse.(Float64, f[4:end])))
    end
    fx
end
const HET_INFO = [String.(split(l, ','; limit = 4)) for l in eachline(joinpath(HET_DIR, "fixtures_info.csv")) if !startswith(l, "#")]
het_info(run, kind) = [(r[3], r[4]) for r in HET_INFO if r[1] == run && r[2] == kind]

# NaN in MATLAB (a measurement error where the variable is not observed) must be NaN here
het_gap(j::Real, m::Real) = isnan(m) ? (isnan(j) ? 0.0 : Inf) : isnan(j) ? Inf : abs(j - m) / max(1.0, abs(m))
het_gap(j, m) = length(j) == length(m) ? maximum(het_gap(a, b) for (a, b) in zip(j, m); init = 0.0) : Inf

# writes the .mod file of a case as make_fixtures.m writes it, and runs it in `tmp`
function het_run(case, tmp)
    name, includes, _, statements, commands = case
    text = join(("@#include \"$f\"\n" for f in split(includes))) * statements * "\n" *
           replace(commands, r"est\{([^}]*)\}" => SubstitutionString("estimation(" * HET_COMMON * "\\1);")) * "\n"
    write(joinpath(tmp, name * ".mod"), text)
    return cd(() -> dynare(name * ".mod", "stoponerror"), tmp)
end

function het_inputs(tmp)
    files = [joinpath(HET_DIR, f) for f in readdir(HET_DIR) if endswith(f, ".inc") || (endswith(f, ".csv") && !startswith(f, "fixtures"))]
    append!(files, joinpath.(HET_PARITY, ["sw2007/sw2007_common.inc", "sw2007/usmodel_data.csv", "estimation_options2/fs2000_common.inc",
                                          "fs2000_likelihood/fs2000_data.csv", "likelihood_filters/tr_common.inc",
                                          "likelihood_filters/data.csv", "likelihood_filters/tr_data_missing.csv",
                                          "occbin_nkm/NKM_common.inc", "occbin_nkm/nkm_data.csv",
                                          "occbin_filter_options/nkm_rw.inc", "occbin_filter_options/occopt_rw_full.csv"]))
    for f in files
        cp(f, joinpath(tmp, basename(f)); force = true)
    end
    # Dynare.jl's reader of CSV files (src/data.jl) takes the year 1901 as `1901`, not as Dynare's `1901Y`
    f = joinpath(tmp, "fsdat_simul_dates.csv")
    write(f, replace(read(f, String), r"^([0-9]+)Y,"m => s"\1,"))
end

# the observations of the last command (variable × period)
function het_observations(context)
    data = context.work.data
    names = Dynare.column_labels(data)
    Y = Matrix{Union{Missing, Float64}}(undef, length(context.work.observed_variables), size(data, 1))
    for (i, v) in enumerate(context.work.observed_variables), t in axes(Y, 2)
        x = data[t, findfirst(==(Symbol(v)), names)]
        Y[i, t] = (ismissing(x) || isnan(x)) ? missing : Float64(x)
    end
    return Y
end

# a point of the fixtures (MATLAB's order) in Dynare.jl's order of the estimated parameters
function het_theta(context, run, x)
    names = last.(sort(het_info(run, "parameter"), by = r -> parse(Int, r[1])))
    jnames = Dynare.matlab_parameter_name.(Dynare.get_parameter_names(context.work.estimated_parameters))
    return [x[findfirst(==(n), names)] for n in jnames]
end

# The points compared with the measured-noise criterion (../measured_noise.jl), listed by their cause, that of
# ../occbin_filter_options (ofo_ill_conditioned): the piecewise Kalman filter with lik_init = 2, an initial variance of 10
# for states whose standard deviations are near 0.005. MATLAB's own movement: rows loglik_move and dlik_move
het_ill_conditioned(context, lik_init) = !isempty(context.work.occbin.constraints) && lik_init == 2

# and the smoother at the calibration of Smets and Wouters (2007) (movement: rows <object>_move)
het_calibrated(run) = run in ("cs_sw", "sd_sw", "sd_sw_option")

# the likelihood variants of a run: the log likelihood and the terms of each period
function het_check_likelihood(context, run)
    D = Dynare
    Y = het_observations(context)
    loglinear = context.work.likelihood.loglinear
    loglinear && (Y = log.(Y))
    points = Dict(n => het_theta(context, run, v) for (o, n, v) in HET_FX[run] if o == "point")
    ref = Dict((o, n) => v for (o, n, v) in HET_FX[run] if o in ("loglik", "dlik", "loglik_move", "dlik_move"))
    occbin = !isempty(context.work.occbin.constraints)
    saved = context.work.likelihood
    ssws = D.SSWs(context, Y, context.work.observed_variables)
    # lik_init = 4: MATLAB on the Mac mini has no solver of the Riccati equation and takes lik_init = 1 (../lik_init45/README.md)
    D.set_riccati_solver!(context, false)
    tags = [het_info(run, "info"); het_info(run, "likelihood_error")]
    @test !isempty(tags)
    worst = 0.0
    for (tag, info) in tags
        variant, point = split(tag, '/')
        ka, li, uni, pre = HET_VARIANTS[variant]
        context.work.likelihood = D.LikelihoodOptions(kalman_algo = ka, lik_init = li, presample = pre, loglinear = loglinear,
                                                      use_univariate_filters_if_singularity_is_detected = uni)
        dlik = Float64[]
        ll = if !occbin
            l = D.loglikelihood(points[point], context, Y, ssws)
            dlik = ssws.lik
            @test ssws.steady_state_start[] == size(Y, 2) + 1      # never the steady-state filter
            l
        elseif context.work.occbin.inversion_filter
            D.occbin_ivf_loglikelihood(points[point], context, Y)
        else
            l, trace = D.occbin_pkf_loglikelihood(points[point], context, Y; trace = true)
            dlik = trace.lik
            l
        end
        @test info == "0"
        g = het_gap(ll, only(ref[("loglik", tag)]))
        if het_ill_conditioned(context, li)
            @test measured_noise_check("$run $tag", ll, only(ref[("loglik", tag)]), only(ref[("loglik_move", tag)])).ok
            haskey(ref, ("dlik", tag)) &&
                @test measured_noise_check("$run $tag terms", dlik, ref[("dlik", tag)], ref[("dlik_move", tag)]).ok
            continue
        end
        haskey(ref, ("dlik", tag)) && !isempty(ref[("dlik", tag)]) && (g = max(g, het_gap(dlik, ref[("dlik", tag)])))
        g > HET_TOL && @printf("  %-14s %-22s log likelihood %.12g, MATLAB %.12g, largest gap %.2e\n", run, tag, ll,
                               only(ref[("loglik", tag)]), g)
        @test g <= HET_TOL
        worst = max(worst, g)
    end
    context.work.likelihood = saved
    D.set_riccati_solver!(context, true)
    return worst
end

# oo_.forecast.<field>.<variable>, and a component (shocks, initial values, smoothed variable) of oo_.shock_decomposition
het_forecast(field, v) = getfield(Dynare.forecast_results(), Symbol(field))[v]
het_shock_decomposition(r, context, v, k) =
    r.estimation.shock_decomposition.shock_decomposition[context.symboltable[v].orderintype, k, :]

# the results of the smoother and of the forecast: the largest gap of each object
function het_result_gaps(context, run; reference = run)
    r = context.results.model_results[1]
    s = r.estimation.smoother
    cs = startswith(run, "cs_") || run == "nkm_cs" ? r.estimation.calib_smoother : r.estimation.smoother_info
    n(v) = findfirst(==(v), s.endogenous_names)
    e(v) = findfirst(==(v), s.exogenous_names)
    step(o) = findfirst(==(parse(Int, last(split(o, '.')))), s.filter_step_ahead)
    gaps = Dict{String, Float64}()
    moves = Dict((String(chopsuffix(o, "_move")), v) => m for (o, v, m) in HET_FX[reference] if endswith(o, "_move"))
    noisy = Dict{String, NTuple{3, Vector{Float64}}}()
    for (o, v, ref) in HET_FX[reference]
        (o in ("point", "loglik", "dlik") || endswith(o, "_move")) && continue
        x = o == "SmoothedVariables" ? s.smoothed_variables[:, n(v)] :
            o == "UpdatedVariables" ? s.updated_variables[:, n(v)] :
            o == "FilteredVariables" ? s.filtered_variables[:, n(v)] :
            o == "SmoothedShocks" ? s.smoothed_shocks[:, e(v)] :
            o == "SmoothedMeasurementErrors" ? s.smoothed_measurement_errors[:, findfirst(==(v), s.observed_names)] :
            startswith(o, "KStep.") ? s.filtered_variables_k_step_ahead[step(o), n(v), :] :
            startswith(o, "KStepVariances.") ? cs.k_step_ahead_variances[step(o), n(v), n(v), :] :
            o == "Variance" ? cs.variance[n(v), n(v), :] :
            o == "State_uncertainty" ? s.state_uncertainty[n(v), n(v), :] :
            startswith(o, "Decomposition.") ? cs.filter_decomposition[step(o), n(s.observed_names[1]), e(v), :] :
            startswith(o, "forecast.") ? het_forecast(last(split(o, '.')), v) :
            startswith(o, "shock_decomposition.") ? het_shock_decomposition(r, context, last(split(o, '.')), parse(Int, v)) :
            error("unknown object $o")
        if het_calibrated(run)
            append!.(get!(() -> (Float64[], Float64[], Float64[]), noisy, o), (x, ref, moves[(o, v)]))
        else
            gaps[o] = max(get(gaps, o, 0.0), het_gap(x, ref))
        end
    end
    for (o, (x, ref, move)) in sort!(collect(noisy); by = first)
        # 0 or Inf: the criterion decides
        gaps[o] = measured_noise_check("$run $o", x, ref, move).ok ? 0.0 : Inf
    end
    return gaps
end

# the mode search (csminwel): Dynare.jl's objective at MATLAB's mode, and the value that Dynare.jl's own search reaches
# (the tolerance of the free runs of ../newrat)
function het_check_mode(context, run)
    x = het_theta(context, run, only(v for (o, n, v) in HET_FX[run] if o == "mode" && n == "x"))
    ref = only(only(v for (o, n, v) in HET_FX[run] if o == "mode" && n == "log_density"))
    density = Dynare.DSGELogPosteriorDensity(context, het_observations(context), context.work.observed_variables)
    mode = context.results.model_results[1].estimation.posterior_mode
    reached = density(mode)
    @printf("  %-18s log posterior at MATLAB's mode: gap %.1e; Dynare.jl's search ends %.1e from it, largest relative gap of a parameter %.1e\n",
            run, het_gap(density(x), ref), reached - ref, het_gap(mode, x))
    @test het_gap(density(x), ref) <= HET_TOL
    @test abs(reached - ref) <= 1e-6
end

@testset verbose = true "heteroskedastic_shocks (MATLAB Dynare 7.2)" begin
    only_runs = split(get(ENV, "HET_ONLY", ""), ','; keepempty = false)
    mktempdir() do tmp
        het_inputs(tmp)
        for case in HET_CASES
            run = case[1]
            isempty(only_runs) || run in only_runs || continue
            @testset "$run" begin
                # new in Dynare 7.x, rejected by the pinned preprocessor: dates in the block, the option of shock_decomposition
                new_syntax = occursin(r"periods [0-9]+[YQ]", case[4]) ? "dates are not allowed in the 'periods' keyword" :
                             run == "sd_sw_option" ? "unexpected HETEROSKEDASTIC_FILTER" : ""
                if !isempty(new_syntax) && !PP_72
                    @test !(het_run(case, tmp) isa Dynare.Context)
                    @test occursin(new_syntax, pp_last_error_message())
                    continue
                end
                if run == "tr_mecorr_ka3"
                    # MATLAB: compute_Pinf_Pstar.m gets the three-dimensional covariance matrices when DsgeSmoother.m switches to the
                    # univariate smoother with correlated measurement errors. Dynare.jl gives the smoother of kalman_algo = 4
                    @test length(het_info(run, "error")) == 1
                    gaps = het_result_gaps(het_run(case, tmp), run; reference = "tr_mecorr")
                    @test !isempty(gaps) && maximum(values(gaps)) <= HET_TOL
                    @printf("  %-18s MATLAB stops (%s); largest gap with its kalman_algo = 4 %.1e\n", run,
                            last(only(het_info(run, "error"))), maximum(values(gaps)))
                    continue
                end
                err = het_info(run, "error")
                if !isempty(err)
                    e = try
                        het_run(case, tmp)
                        nothing
                    catch e
                        e
                    end
                    @test e isa ErrorException
                    @test e isa ErrorException && replace(e.msg, ',' => ';', '\n' => ' ') == last(only(err))
                    continue
                end
                context = het_run(case, tmp)
                if startswith(run, "mode_")
                    het_check_mode(context, run)
                    continue
                end
                worst = case[3] == "-" ? 0.0 : het_check_likelihood(context, run)
                gaps = het_result_gaps(context, run)
                if run == "sw_redux"
                    # with smoother_redux, MATLAB's multivariate smoother takes the covariance matrix of the shocks of period 1
                    # for the updated shocks and for the state uncertainty of every period (missing_DiffuseKalmanSmootherH1_Z.m,
                    # QRt and Q): its updated variables and uncertainty are not those of the same command without
                    # smoother_redux (run sw_noredux), which are Dynare.jl's
                    full = het_result_gaps(context, run; reference = "sw_noredux")
                    for o in ("UpdatedVariables", "State_uncertainty")
                        @test gaps[o] > 1e-5
                        gaps[o] = full[o]
                    end
                end
                @test !isempty(gaps)
                for (o, g) in sort!(collect(gaps))
                    g > HET_TOL && @printf("  %-14s %-28s gap %.2e\n", run, o, g)
                    @test g <= HET_TOL
                end
                @printf("  %-18s largest gap: likelihood %.1e, results %.1e (%d objects)\n", run, worst,
                        maximum(values(gaps)), length(gaps))
            end
        end
    end
end
