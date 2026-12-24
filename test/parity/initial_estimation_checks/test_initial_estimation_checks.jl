# Parity test against MATLAB Dynare 7.2: matlab/estimation/initial_estimation_checks.m, and the likelihood at an
# indefinite covariance matrix of the shocks (Sigma_e) or of the measurement errors (H) that no check
# rejects (dsge_likelihood.m's info 46 and the finite values, kalman_filter.m,
# missing_observations_kalman_filter.m, +occbin/IVF_posterior.m, +occbin/kalman_update_algo_1.m). Dynare.jl:
# src/estimation/initial_estimation_checks.jl, filter_loglikelihood! (likelihood.jl), KalmanFilterTools'
# kalman_likelihood. Cases, fixtures and how to regenerate them: README.md here.
# Tolerance: |Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|) for every number; codes and messages exactly.
using Dynare
using CSV
using Dynare.Printf: @printf
using Test

include(joinpath(@__DIR__, "..", "measured_noise.jl"))

const IEC_DIR = @__DIR__
const IEC_PARITY = joinpath(IEC_DIR, "..")
const IEC_TOL = 1e-9
const IEC_INPUTS = vcat([joinpath(IEC_DIR, f) for f in readdir(IEC_DIR) if endswith(f, ".inc") || startswith(f, "iec_")],
                        [joinpath(IEC_PARITY, "covariance_checks", "cc_model.inc"),
                         joinpath(IEC_PARITY, "covariance_checks", "cc_data.csv"),
                         joinpath(IEC_PARITY, "occbin_nkm", "NKM_common.inc"),
                         joinpath(IEC_PARITY, "occbin_nkm", "nkm_data.csv")])

# make_fixtures.m's clean(): one line, no double quotes
iec_clean(s) = strip(replace(replace(s, '"' => '\''), r"\s+" => " "))
iec_gap(julia, matlab) = julia == matlab ? 0.0 : abs(julia - matlab) / max(1.0, abs(matlab))

# make_fixtures.m's read_cases(): name => lines of each '=== name | description' section
function iec_cases(file)
    cases = Pair{String, Vector{String}}[]
    for l in eachline(joinpath(IEC_DIR, file))
        if startswith(l, "===")
            push!(cases, String(strip(split(l[4:end], '|')[1])) => String[])
        elseif !startswith(l, "#") && !isempty(strip(l))
            push!(cases[end][2], l)
        end
    end
    return cases
end

iec_fixture(file) = [(; (k => (v = getproperty(r, k); ismissing(v) ? "" : v) for k in propertynames(r))...)
                     for r in CSV.File(joinpath(IEC_DIR, file); comment = "#", stringtype = String)]
const IEC_CHECKS = iec_fixture("fixtures_checks.csv")
const IEC_INDEFINITE = iec_fixture("fixtures_indefinite.csv")
const IEC_OCCBIN = iec_fixture("fixtures_occbin.csv")
const IEC_KALMAN_ALGO = iec_fixture("fixtures_kalman_algo.csv")

# runs `lines` as a .mod file in a temporary folder with the input files: (context or nothing, error
# message, warnings, printed text)
function iec_run(name, lines)
    mktempdir() do tmp
        foreach(f -> cp(f, joinpath(tmp, basename(f)); force = true), IEC_INPUTS)
        write(joinpath(tmp, name * ".mod"), join(lines, "\n") * "\n")
        out = joinpath(tmp, "out.txt")
        logger = Test.TestLogger(min_level = Base.CoreLogging.Warn)
        context, msg = open(out, "w") do io
            redirect_stdout(io) do
                try
                    Base.CoreLogging.with_logger(() -> cd(() -> dynare(joinpath(tmp, name * ".mod"), "stoponerror"), tmp), logger), ""
                catch e
                    nothing, sprint(showerror, e)
                end
            end
        end
        return context, String(iec_clean(msg)), [String(iec_clean(string(l.message))) for l in logger.logs], read(out, String)
    end
end

function iec_observations(context, datafile, nobs)
    D = Dynare
    u = D.Undated(typemin(Int))
    return D.get_transposed_data!(context, datafile, D.EstimationOptions().data, context.work.observed_variables, u, u, nobs)
end

function iec_theta(context, rows)
    D = Dynare
    names = D.matlab_parameter_name.(D.get_parameter_names(context.work.estimated_parameters))
    @assert sort(names) == sort([r.text for r in rows if r.quantity == "param"])
    return [only(r.value for r in rows if r.quantity == "param" && r.text == n) for n in names]
end

# (code, penalty, minus the log posterior) from the likelihood itself: the mode search's objective takes no
# missing observations without OccBin
function iec_linear_objective(context, Y, θ)
    D = Dynare
    ssws = D.SSWs(context, Y, context.work.observed_variables)
    ll = try
        D.loglikelihood(θ, context, Y, ssws)
    catch e
        e isa D.ComplexLikelihoodError || rethrow()
        return 46, 0.1, Inf
    end
    isnan(ll) && return 45, 0.1, Inf
    isfinite(ll) || return 50, 0.1, Inf
    return 0, 0.0, -ll - D.logpriordensity(θ, context.work.estimated_parameters)
end

# where Dynare.jl's run differs from MATLAB's, with the reason (README.md, "Known differences"): tested with
# @test_broken. "message": the end of the run; "printed": the printed lines.
const IEC_KNOWN = Dict{Tuple{String, String}, String}(
    ("nkm_ivf_missing2", "printed") => "MATLAB pairs the names wrongly when several series have missing observations " *
                                       "(fprintf takes all the series, then all the shocks); Dynare.jl prints each series with its shock")

# Points of part c listed as ill conditioned (the measured-noise criterion, ../measured_noise.jl): with two
# variances of -1 the forecast error variance is nearly singular in period 9, whose term is 98% of the
# value (-2.4e5); MATLAB's own movement under perturbations of 1e-13 is in the fixture (row `move`).
const IEC_ILL_CONDITIONED = [("nkm_negvar2", "full", "pkf")]

# the lines of initial_estimation_checks.m itself (dynare_estimation_1.m adds its advice on use_calibration
# after an error)
iec_printed(lines) = filter(l -> !occursin("There was an error in computing", l) && !occursin("If this is not a problem with", l) &&
                                 !occursin("you should try using the calibrated", l) && !occursin("this, add an empty estimated_params_init", l) &&
                                 !occursin("command (and after the estimated_params", l), lines)

@testset "initial_estimation_checks (MATLAB Dynare 7.2)" begin
    D = Dynare

    @testset "part a: $name" for (name, lines) in iec_cases("cases_checks.txt")
        rows(q) = [r.text for r in IEC_CHECKS if r.case == name && r.quantity == q]
        status = only(rows("status"))
        msg = only(rows("message"))
        context, jmsg, jwarnings, jout = iec_run(name, lines)
        jstatus = context === nothing ? "error" : "ok"
        same = jstatus == status && (status == "ok" ? true : occursin(msg, jmsg))
        same || @printf("  %-22s MATLAB %-5s %s\n  %-22s Julia  %-5s %s\n", name, status, msg, "", jstatus, first(jmsg, 300))
        if haskey(IEC_KNOWN, (name, "message"))
            println("    known difference: ", IEC_KNOWN[(name, "message")])
            @test_broken same
        else
            @test same
        end
        # MATLAB's warnings, but that of the steady command (not one of these checks)
        warnings = filter(w -> !occursin("when using steady.", w), rows("warning"))
        @test filter(w -> occursin("Your prior allows", w) || occursin("The steady state file", w) || occursin("have no value", w), jwarnings) == warnings
        printed = iec_printed(rows("printed"))
        jlines = String.(iec_clean.(split(jout, '\n')))
        jprinted = filter(l -> startswith(l, "ESTIMATION_CHECKS:") || startswith(l, "initial_estimation_checks::") ||
                               startswith(l, "The conditional_variance_decomposition-option") || startswith(l, "Error in computing likelihood") ||
                               startswith(l, "The prior density evaluated"), jlines)
        jprinted == printed || println("  $name printed: MATLAB $printed\n  Julia $jprinted")
        if haskey(IEC_KNOWN, (name, "printed"))
            println("    known difference: ", IEC_KNOWN[(name, "printed")])
            @test_broken jprinted == printed
        else
            @test jprinted == printed
        end
    end

    # name => (kalman_algo, riccati_tol, use_univariate_filters_if_singularity_is_detected, presample), as
    # make_fixtures.m
    settings = Dict("full_filter" => (0, -1.0, true, 0), "default" => (0, 1e-6, true, 0), "nouni" => (0, 1e-6, false, 0),
                    "univariate" => (2, 1e-6, true, 0), "presample4" => (0, 1e-6, true, 4))
    datafiles = Dict("full" => joinpath(IEC_PARITY, "covariance_checks", "cc_data.csv"),
                     "missing" => joinpath(IEC_DIR, "iec_data_missing.csv"), "early" => joinpath(IEC_DIR, "iec_data_early.csv"))
    maxgap = 0.0
    @testset "part b: $name" for (name, lines) in iec_cases("cases_indefinite.txt")
        context, jmsg, _, _ = iec_run("b_$name", ["@#include \"cc_model.inc\""; lines])
        @test context isa D.Context
        for data in ("full", "missing", "early")
            Y = iec_observations(context, datafiles[data], 200)
            for (setting, (ka, riccati, uni, pre)) in settings
                rows = [r for r in IEC_INDEFINITE if r.case == name && r.data == data && r.setting == setting]
                m1, m4, mf = (only(r.value for r in rows if r.quantity == q) for q in ("info1", "info4", "fval"))
                context.work.likelihood = D.LikelihoodOptions(kalman_algo = ka, riccati_tol = riccati, presample = pre,
                                                              use_univariate_filters_if_singularity_is_detected = uni)
                θ = iec_theta(context, rows)
                code, penalty, fval = iec_linear_objective(context, Y, θ)
                g = isfinite(mf) ? iec_gap(fval, mf) : (fval == mf ? 0.0 : Inf)
                isfinite(g) && (maxgap = max(maxgap, g))
                (code == m1 && g <= IEC_TOL) ||
                    @printf("  %-13s %-8s %-12s MATLAB info %d fval %.12g; Julia info %d fval %.12g\n", name, data, setting, m1, mf, code, fval)
                @test code == m1
                @test iec_gap(penalty, m4) <= IEC_TOL
                @test g <= IEC_TOL
                # the posterior density (the MCMC's) and, without missing observations, the mode search's objective
                lp = D.DSGELogPosteriorDensity(context, Y, context.work.observed_variables)(θ)
                @test m1 == 0 ? iec_gap(-lp, mf) <= IEC_TOL : !isfinite(lp)
                if data == "full"
                    f, c, p, _ = D.newrat_objective(context, Y, context.work.observed_variables)(θ)
                    @test (c, p) == (m1, m4) && (isfinite(mf) ? iec_gap(f, mf) <= IEC_TOL : f == mf)
                end
            end
        end
        # (after the likelihoods: another .mod file replaces the functions of the model)
        for data in ("full", "missing", "early")
            est = [r for r in IEC_INDEFINITE if r.case == name && r.data == data && r.setting == "estimation"]
            status, msg = (only(r.text for r in est if r.quantity == q) for q in ("status", "message"))
            command = "estimation(datafile='$(basename(datafiles[data]))', mode_compute=0, mh_replic=0, nograph, plot_priors=0);"
            jcontext, jmsg, _, _ = iec_run("b_$(name)_est", ["@#include \"cc_model.inc\""; lines; command])
            same = (jcontext === nothing ? "error" : "ok") == status && (status == "ok" || occursin(msg, jmsg))
            same || println("  $name $data estimation: MATLAB $status $msg; Julia: $(first(jmsg, 200))")
            @test same
        end
    end
    @printf("  part b: largest gap %.2e\n", maxgap)

    nobs = Dict("pkf" => 10, "ivf" => 120)
    setups = Dict("pkf" => "likelihood_piecewise_kalman_filter", "ivf" => "likelihood_inversion_filter")
    datafiles_nkm = Dict("full" => joinpath(IEC_PARITY, "occbin_nkm", "nkm_data.csv"), "missing" => joinpath(IEC_DIR, "iec_nkm_missing.csv"))
    maxgap = 0.0
    @testset "part c: $name, $filter" for (name, lines) in iec_cases("cases_occbin.txt"), filter in ("pkf", "ivf")
        mod = ["@#include \"NKM_common.inc\""; lines; "occbin_setup($(setups[filter]));"]
        context, jmsg, _, _ = iec_run("c_$(name)_$filter", mod)
        @test context isa D.Context
        # stock Dynare 7.2 has no bound on the likelihood (PORTING_STATUS.md, "Local patches")
        D.set_occbin_likelihood_trap!(context, false)
        for data in ("full", "missing")
            rows = [r for r in IEC_OCCBIN if r.case == name && r.data == data && r.setting == filter]
            m1, m4, mf = (only(r.value for r in rows if r.quantity == q) for q in ("info1", "info4", "fval"))
            Y = iec_observations(context, datafiles_nkm[data], nobs[filter])
            θ = iec_theta(context, rows)
            fval, code, penalty, _ = D.newrat_objective(context, Y, context.work.observed_variables)(θ)
            g = isfinite(mf) ? iec_gap(fval, mf) : (fval == mf ? 0.0 : Inf)
            isfinite(g) && !((name, data, filter) in IEC_ILL_CONDITIONED) && (maxgap = max(maxgap, g))
            (code == m1 && g <= IEC_TOL) ||
                @printf("  %-12s %-8s %s MATLAB info %d fval %.12g; Julia info %d fval %.12g gap %.1e\n", name, data, filter, m1, mf, code, fval, g)
            @test code == m1
            @test iec_gap(penalty, m4) <= IEC_TOL
            if (name, data, filter) in IEC_ILL_CONDITIONED
                move = only(r.value for r in rows if r.quantity == "move")
                @test only(r.value for r in rows if r.quantity == "move_base") == mf
                c = measured_noise_check("$name $data $filter", fval, mf, move)
                @test c.listable
                @test c.ok
            else
                @test g <= IEC_TOL
            end
        end
        for data in ("full", "missing")
            est = [r for r in IEC_OCCBIN if r.case == name && r.data == data && r.setting == filter * "_estimation"]
            command, status, msg = (only(r.text for r in est if r.quantity == q) for q in ("command", "status", "message"))
            jcontext, jmsg, _, _ = iec_run("c_$(name)_$(filter)_est", [mod; command])
            same = (jcontext === nothing ? "error" : "ok") == status && (status == "ok" || occursin(msg, jmsg))
            same || println("  $name $data $filter estimation: MATLAB $status $msg; Julia: $(first(jmsg, 200))")
            @test same
        end
    end
    @printf("  part c: largest gap %.2e\n", maxgap)

    maxgap = 0.0
    @testset "part d: kalman_algo = $ka with the inversion filter" for ka in (0, 2, 4)
        all_rows = [r for r in IEC_KALMAN_ALGO if r.kalman_algo == ka]
        for smoother in ("ivf", "pkf")
            option = smoother == "ivf" ? "smoother_inversion_filter" : "smoother_piecewise_kalman_filter"
            context, jmsg, _, _ = iec_run("d_$(ka)_$smoother", ["@#include \"NKM_common.inc\"";
                "occbin_setup(likelihood_inversion_filter, $option);";
                "estimation(datafile='nkm_data.csv', nobs=20, mode_compute=0, mh_replic=0, nograph, plot_priors=0, smoother, consider_all_endogenous, kalman_algo=$ka);"])
            context === nothing && println("  ", jmsg)
            @test context isa D.Context
            context isa D.Context || continue
            s = context.results.model_results[1].estimation.smoother
            values = Dict(("SmoothedVariables", n) => s.smoothed_variables[:, i] for (i, n) in enumerate(String.(s.endogenous_names)))
            merge!(values, Dict(("SmoothedShocks", n) => s.smoothed_shocks[:, i] for (i, n) in enumerate(String.(s.exogenous_names))))
            rows = [r for r in all_rows if r.smoother == smoother]
            @test !isempty(rows)
            g = maximum(iec_gap(values[(r.quantity, r.name)][r.period], r.value) for r in rows)
            @printf("  kalman_algo %d, %s smoother: gap %.1e\n", ka, smoother, g)
            maxgap = max(maxgap, g)
            @test g <= IEC_TOL
            smoother == "ivf" || continue
            Y = iec_observations(context, joinpath(IEC_PARITY, "occbin_nkm", "nkm_data.csv"), 20)
            for point in ("initial", "bk")
                at(q) = only(r.value for r in all_rows if r.quantity == "$(q)_$point")
                params = [(quantity = "param", text = r.name, value = r.value) for r in all_rows if r.quantity == "param_$point"]
                fval, code, penalty, _ = D.newrat_objective(context, Y, context.work.observed_variables)(iec_theta(context, params))
                @printf("  kalman_algo %d, %s: info %d (MATLAB %d), penalty %.17g (%.17g), fval %.12g (%.12g)\n", ka, point, code, at("info1"), penalty, at("info4"), fval, at("fval"))
                @test code == at("info1")
                @test iec_gap(penalty, at("info4")) <= IEC_TOL
                @test isfinite(at("fval")) ? iec_gap(fval, at("fval")) <= IEC_TOL : fval == at("fval")
            end
        end
    end
    @printf("  part d: largest gap %.2e\n", maxgap)
end
