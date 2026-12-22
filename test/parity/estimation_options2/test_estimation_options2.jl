# Parity test: the estimation options prefilter, loglinear, logdata, filtered_vars, filter_covariance,
# filter_decomposition and mode_check against MATLAB Dynare 7.2. Fixtures, cases and how to
# regenerate them: README.md here (make_fixtures.m, run_matlab.sh). Each fixture .mod runs through
# dynare() in a temporary folder, with `options_.riccati_tol = -1;` before its estimation command
# (the full Kalman filter in every period), as the copy MATLAB ran.
using Dynare
using LinearAlgebra
using Dynare.Printf: @printf, @sprintf
using Test

const EO2_DIR = @__DIR__
const EO2_PARITY = joinpath(EO2_DIR, "..")
const EO2_TOL = 1e-9     # |Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)
include(joinpath(EO2_PARITY, "measured_noise.jl"))

# fixtures_values.csv: ragged rows run,object,name,v1,...
function eo2_read_values(path)
    fx = Dict{Tuple{String, String, String}, Vector{Float64}}()
    for line in eachline(path)
        startswith(line, "#") && continue
        f = split(line, ',')
        fx[(String(f[1]), String(f[2]), String(f[3]))] = parse.(Float64, f[4:end])
    end
    return fx
end

# fixtures_info.csv: run,kind,name,value
function eo2_read_info(path)
    rows = NamedTuple{(:run, :kind, :name, :value), NTuple{4, String}}[]
    for line in eachline(path)
        (startswith(line, "#") || startswith(line, "run,kind")) && continue
        f = split(line, ','; limit = 4)
        push!(rows, (run = String(f[1]), kind = String(f[2]), name = String(f[3]), value = length(f) > 3 ? String(f[4]) : ""))
    end
    return rows
end

function eo2_full_filter(modfile)
    text = read(modfile, String)
    count("estimation(", text) == 1 || error("one estimation command expected in $modfile")
    write(modfile, replace(text, "estimation(" => "options_.riccati_tol = -1;\nestimation("))
end

# the inputs in `tmp`; each .mod gets MATLAB's `options_.riccati_tol = -1;` before its estimation
# command (the full Kalman filter in every period), as make_fixtures.m writes the copies MATLAB ran
# (there in a verbatim block)
function eo2_inputs(tmp)
    for f in readdir(EO2_DIR)
        (endswith(f, ".mod") || endswith(f, ".inc") || endswith(f, ".csv")) && cp(joinpath(EO2_DIR, f), joinpath(tmp, f))
        endswith(f, ".mod") && eo2_full_filter(joinpath(tmp, f))
    end
    for f in (joinpath("sw2007", "sw2007_common.inc"), joinpath("sw2007", "usmodel_data.csv"),
              joinpath("sw2007", "usmodel_mode.mat"), joinpath("fs2000_likelihood", "fs2000_data.csv"),
              joinpath("mode_file", "fs2000_rho005_mode.mat"))
        cp(joinpath(EO2_PARITY, f), joinpath(tmp, basename(f)))
    end
end

eo2_dynare(tmp, name) = cd(() -> dynare(joinpath(tmp, name * ".mod"), "stoponerror"), tmp)

function eo2_error_message(f)
    try
        f()
    catch e
        return sprint(showerror, e)
    end
    return nothing
end

# relative gap; NaN equal to NaN only
eo2_gap(a, b) = length(a) != length(b) ? Inf :
    maximum((isnan(x) && isnan(y)) ? 0.0 : (isnan(x) || isnan(y)) ? Inf : abs(x - y) / max(1.0, abs(y))
            for (x, y) in zip(a, b); init = 0.0)

# the Julia value of a fixture row of the smoother
function eo2_smoother_value(context, object, name)
    results = context.results.model_results[1]
    s = results.estimation.smoother
    si = results.estimation.smoother_info
    idx(v) = findfirst(==(v), s.endogenous_names)
    step_index(o) = (k = parse(Int, match(r"step(\d+)", o).captures[1]); findfirst(==(k), si.filter_step_ahead))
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
    elseif object == "Smoother.Init_State_Vector"
        return s.initial_state
    elseif object == "Smoother.Variance.diag"
        return si.variance[idx(name), idx(name), :]
    elseif startswith(object, "Smoother.Variance.period")
        return vec(si.variance[:, :, parse(Int, object[length("Smoother.Variance.period")+1:end])])
    elseif startswith(object, "FilteredVariablesKStepAhead.step")
        return s.filtered_variables_k_step_ahead[step_index(object), idx(name), :]
    elseif startswith(object, "FilteredVariablesKStepAheadVariances.step")
        if endswith(object, ".diag")
            return si.k_step_ahead_variances[step_index(object), idx(name), idx(name), :]
        else
            a, b = split(name, '|')
            return si.k_step_ahead_variances[step_index(object), idx(a), idx(b), :]
        end
    elseif startswith(object, "FilteredVariablesShockDecomposition.step")
        shock = split(object, '.')[3]
        return si.filter_decomposition[step_index(object), idx(name), findfirst(==(shock), s.exogenous_names), :]
    end
    return nothing
end

const EO2_SMOOTHER_OBJECTS = ("SmoothedVariables", "UpdatedVariables", "FilteredVariables", "SmoothedShocks",
                              "Smoother.Constant", "Smoother.SteadyState", "Smoother.Init_State_Vector",
                              "Smoother.Variance", "FilteredVariablesKStepAhead",
                              "FilteredVariablesKStepAheadVariances", "FilteredVariablesShockDecomposition")

eo2_object_group(o) = (k = findfirst(p -> startswith(o, p), reverse(EO2_SMOOTHER_OBJECTS))) === nothing ? nothing :
                      reverse(EO2_SMOOTHER_OBJECTS)[k]

# compares every smoother row of `run`; returns the largest gap per group of objects
function eo2_check_smoother(context, fx, run)
    gaps = Dict{String, Float64}()
    rows = sort([k for k in keys(fx) if k[1] == run && eo2_object_group(k[2]) !== nothing])
    @test !isempty(rows)
    for k in rows
        v = eo2_smoother_value(context, k[2], k[3])
        g = v === nothing ? Inf : eo2_gap(v, fx[k])
        group = eo2_object_group(k[2])
        gaps[group] = max(get(gaps, group, 0.0), g)
        g <= EO2_TOL || @printf("    %s %s %s: gap %.2e\n", run, k[2], k[3], g)
        @test g <= EO2_TOL
    end
    for (group, g) in sort(collect(gaps))
        @printf("  %-12s %-38s max gap %.1e\n", run, group, g)
    end
    return gaps
end

# the observations of the estimation as estimation! prepares them (makedataset.m)
function eo2_observations(context, datafile, nobs; loglinear = false, logdata = false, prefilter = 0)
    D = Dynare
    varobs = context.work.observed_variables
    obs = D.get_transposed_data!(context, joinpath(dirname(context.modfileinfo.modfilepath), datafile), D.EstimationOptions().data, varobs,
                                 D.Undated(typemin(Int)), D.Undated(typemin(Int)), nobs)
    loglinear && !logdata && D.log_observations!(obs)
    prefilter == 1 && D.demean_observations!(obs)
    return obs
end

# log likelihood, log prior, log posterior at the points of `run`
function eo2_check_likelihood(context, fx, info, run, obs)
    D = Dynare
    ep = context.work.estimated_parameters
    names = D.matlab_parameter_name.(D.get_parameter_names(ep))
    pnames = [r.value for r in sort([r for r in info if r.run == run && r.kind == "parameter"], by = r -> parse(Int, r.name))]
    @test sort(pnames) == sort(names)
    perm = [findfirst(==(n), pnames) for n in names]     # Julia position -> MATLAB position
    varobs = context.work.observed_variables
    ssws = D.SSWs(context, obs, varobs)
    for p in sort(unique(k[2][7:end] for k in keys(fx) if k[1] == run && startswith(k[2], "point.")))
        θ = fx[(run, "point.$p", "all")][perm]
        logprior = D.logpriordensity(θ, ep)
        loglik = D.loglikelihood(θ, context, obs, ssws)
        g = (eo2_gap([logprior], fx[(run, "logprior", p)]), eo2_gap([loglik], fx[(run, "loglik", p)]),
             eo2_gap([logprior + loglik], fx[(run, "logpost", p)]))
        @printf("  %-12s %-38s gaps prior %.1e, loglik %.1e, posterior %.1e\n", run, "at $p", g...)
        @test all(g .<= EO2_TOL)
    end
end

# Grid points of mode_check where Dynare.jl's log posterior differs from MATLAB's (run, MATLAB's
# parameter name, point): each is a @test_broken with its measured gap, printed when the test runs.
# The MATLAB side was checked by a diagnostic run of dsge_likelihood at these points (README
# finding 8, 2026-12-21):
# - mst < 0 (fs2000's grid of mst, a normal prior, runs from -10 to 2 mst + 10): MATLAB evaluates
#   the model in complex arithmetic. Dynare.jl does too since 2026-12-22 (the fallback of
#   src/dynare_functions.jl; it raised a DomainError before, NaN at every mst < 0), and the points
#   where MATLAB returns a log posterior (mst = -1.92, -0.089, -0.007) are tested. mst = -1.19
#   (point 9 of fs_mc and fs_mc_inf) is in EO2_MODE_CHECK_NAN_UNDETERMINED below.
# - (gam = 8 to 10 of fs_mc were in this list until 2026-12-21: MATLAB's multivariate filter finds
#   a singular forecast error variance there and dsge_likelihood.m reruns the univariate filter;
#   ported since, ../likelihood_filters, and the three points are tested.)
# - (alp = 0.68 and 0.74 of fs_mc_inf were in this list until 2026-12-22: they are checked with the
#   measured-noise criterion since, EO2_MODE_CHECK_ILL_CONDITIONED below.) alp = 0.81 (MATLAB's
#   info 7, an eigenvalue close to 0/0, NaN on both sides) is tested.
const EO2_MODE_CHECK_EXCEPTIONS = Tuple{String, String, Int}[]

# Grid points where MATLAB's own NaN is not determined (run, MATLAB's parameter name, point): checked
# with measured_noise_nan_check (../measured_noise.jl). mst = -1.19: the steady state has k, n < 0 and
# the imaginary parts of the Jacobian (evaluated in complex arithmetic) are pure rounding, exactly 0 in
# exact arithmetic; stochastic_solvers.m rejects the Jacobian when one reaches 1e-15 (info 6, NaN).
# MATLAB's largest is 1.33e-15 in its base run (NaN), Dynare.jl's 8.9e-16 (a finite log posterior):
# MATLAB's complex power of a negative number differs from Julia's and from the C library's in the
# last bits (../complex_fallback/experiments/exp_fs9.m). With every parameter moved by 1e-13
# relative, MATLAB itself returns a value in all 4 runs (make_noise.m, rows nan_flips, nan_flip_min,
# nan_flip_max: about -2927192.12, spread 1.6e-6), and Dynare.jl's value is compared
# with those. Before the complex-arithmetic fallback both sides gave NaN here (Julia's from a
# DomainError). MATLAB's NaN also moves at mst points 1 to 8; Dynare.jl returns NaN there, as
# MATLAB's base run, so they need no listing.
const EO2_MODE_CHECK_NAN_UNDETERMINED = [("fs_mc", "mst", 9), ("fs_mc_inf", "mst", 9)]

# Grid points of mode_check listed as ill conditioned (run, MATLAB's parameter name, point): checked
# with the measured-noise criterion (../measured_noise.jl: |Julia - MATLAB| <= 10 move + 1e-9
# max(1, |MATLAB|), move = how far MATLAB's own value moves when the parameters are nudged by 1e-13
# relative; make_noise.m, fixtures_mode_check_noise.csv), log posterior and log likelihood kernel.
# alp = 0.68 and 0.74 with mode_check_neighbourhood_size = Inf (the steady state explodes as alp
# grows: k = 2.2e4 and 5e5): the first-order solution is not determined at the tolerance there.
# Under perturbations of the QZ pencil of the size a backward-stable QZ allows, the root near 0.99
# moves by 7.8e-7 (0.68) and 8.7e-3 (0.74). At 0.74 the exact root is 0.9945862-0.9945864; MATLAB
# returns 0.9945297 and Dynare.jl, which builds MATLAB's pencil since LinearRationalExpectations
# 0.5.10-DEV, MATLAB's value or another one depending on the last bits and on the LAPACK (log
# posterior, MATLAB 577.8745: 577.8733 on the M4 with Julia 1.12, 577.8786 on x86_64 with Julia
# 1.13, 506.82 with Julia 1.10). At 0.68 the gap is 2.4e-10 on the M4 and about 3e-8 on x86_64
# (README finding 8c; PORTING_STATUS.md). Measured moves (M4, MATLAB R2026a, 2026-12-22), log
# posterior and log likelihood kernel alike: 9.9e-5 at 0.68 (bound 9.9e-4) and 8.6e-2 at 0.74
# (bound 0.86). (Two grid points of mst are listable too, fs_mc_opts 8 and fs_mc_inf 11, move 35 at
# log posteriors of -2e10: not listed, they meet the plain tolerance since the model is evaluated
# in MATLAB's complex arithmetic there.)
const EO2_MODE_CHECK_ILL_CONDITIONED = [("fs_mc_inf", "alp", 16), ("fs_mc_inf", "alp", 17)]
const EO2_NOISE = eo2_read_values(joinpath(EO2_DIR, "fixtures_mode_check_noise.csv"))
# Listed points that are outside MATLAB's measured noise on a platform: a genuine open discrepancy
# there, @test_broken with the gap printed by the criterion. alp = 0.74 with Julia 1.10 on x86_64
# (2013 Mac Pro, Julia 1.10.12, measured 2026-12-22): log posterior 506.82 against MATLAB's 577.87, a
# gap of 71 against a bound of 0.86. Julia 1.13 on the same machine (gap 4.1e-3) and Julia 1.12 on
# the Apple M4 (1.2e-3) are inside the bound: the QZ of that Julia's LAPACK returns another root
# near 0.99 (PORTING_STATUS.md, "First-order solver").
const EO2_MODE_CHECK_OUT_OF_NOISE = Tuple{String, String, Int}[]
VERSION < v"1.11" && Sys.ARCH == :x86_64 && push!(EO2_MODE_CHECK_OUT_OF_NOISE, ("fs_mc_inf", "alp", 17))

# mode_check against the fixture rows of `run`
function eo2_check_mode_check(mc, fx, info, run)
    D = Dynare
    names = D.matlab_parameter_name.(mc.names)
    pnames = [r.value for r in sort([r for r in info if r.run == run && r.kind == "parameter"], by = r -> parse(Int, r.name))]
    gaps = zeros(4)
    nan_ok = true
    for (i, pn) in enumerate(pnames)
        k = findfirst(==(pn), names)
        npoints = parse(Int, only(r.value for r in info if r.run == run && r.kind == "mode_check_points" && r.name == string(i)))
        @test length(mc.grid[k]) == npoints
        gaps[1] = max(gaps[1], eo2_gap(mc.grid[k], fx[(run, "mode_check.grid", string(i))]))
        keep = trues(length(mc.grid[k]))
        for (r, p, t) in Iterators.flatten((EO2_MODE_CHECK_EXCEPTIONS, EO2_MODE_CHECK_ILL_CONDITIONED,
                                            EO2_MODE_CHECK_NAN_UNDETERMINED))
            r == run && p == pn && t <= length(keep) && (keep[t] = false)
        end
        lp = fx[(run, "mode_check.logpost", string(i))]
        lk = fx[(run, "mode_check.loglik_kernel", string(i))]
        if length(lp) == length(keep)
            gaps[2] = max(gaps[2], eo2_gap(mc.log_posterior[k][keep], lp[keep]))
            gaps[3] = max(gaps[3], eo2_gap(mc.log_likelihood_kernel[k][keep], lk[keep]))
        else
            gaps[2] = gaps[3] = Inf
        end
        gaps[4] = max(gaps[4], eo2_gap([mc.mode[k]], fx[(run, "mode_check.mode", string(i))]))
        jl = copy(mc.log_posterior[k])
        ml = fx[(run, "mode_check.logpost", string(i))]
        for (r, p, t) in EO2_MODE_CHECK_EXCEPTIONS
            if r == run && p == pn && length(jl) == length(ml)
                g = eo2_gap([jl[t]], [ml[t]])
                @printf("    %s %s point %d (%s = %.6g): Julia %.10g, MATLAB %.10g, gap %.1e (known, @test_broken)\n",
                        run, pn, t, pn, mc.grid[k][t], jl[t], ml[t], g)
                @test_broken g <= EO2_TOL
                jl[t] = ml[t]
            end
        end
        for (r, p, t) in EO2_MODE_CHECK_NAN_UNDETERMINED
            (r == run && p == pn && length(jl) == length(ml)) || continue
            @test measured_noise_machine(joinpath(EO2_DIR, "fixtures_mode_check_noise.csv")) ==
                  measured_noise_machine(joinpath(EO2_DIR, "fixtures_values.csv")) !== nothing
            @test isnan(ml[t]) && EO2_NOISE[(run, "mode_check.noise_status", string(i))][t] == 1    # MATLAB's base run: NaN
            flips = EO2_NOISE[(run, "mode_check.nan_flips", string(i))][t]
            for (what, julia, rows) in (("logpost", mc.log_posterior[k], ("nan_flip_min", "nan_flip_max")),
                                        ("loglik_kernel", mc.log_likelihood_kernel[k], ("nan_flip_kernel_min", "nan_flip_kernel_max")))
                lo = EO2_NOISE[(run, "mode_check." * rows[1], string(i))][t]
                hi = EO2_NOISE[(run, "mode_check." * rows[2], string(i))][t]
                c = measured_noise_nan_check(@sprintf("%s %s point %d (%s = %.6g) %s", run, pn, t, pn, mc.grid[k][t], what),
                                             julia[t], flips, lo, hi)
                @test c.listable
                @test c.ok
            end
            jl[t] = ml[t]    # not part of the NaN pattern compared below
        end
        for (r, p, t) in EO2_MODE_CHECK_ILL_CONDITIONED
            (r == run && p == pn) || continue
            # the noise must come from the machine of the fixtures (MATLAB differs in the last bits between platforms)
            @test measured_noise_machine(joinpath(EO2_DIR, "fixtures_mode_check_noise.csv")) ==
                  measured_noise_machine(joinpath(EO2_DIR, "fixtures_values.csv")) !== nothing
            for (what, julia) in (("logpost", mc.log_posterior[k]), ("loglik_kernel", mc.log_likelihood_kernel[k]))
                matlab = fx[(run, "mode_check.$what", string(i))]
                move = EO2_NOISE[(run, "mode_check.$what.move", string(i))]
                @test EO2_NOISE[(run, "mode_check.noise_status", string(i))][t] == 0    # measured
                c = measured_noise_check(@sprintf("%s %s point %d (%s = %.6g) %s", run, pn, t, pn, mc.grid[k][t], what),
                                         julia[t], matlab[t], move[t])
                @test c.listable
                if (r, p, t) in EO2_MODE_CHECK_OUT_OF_NOISE
                    @test_broken c.ok
                else
                    @test c.ok
                end
            end
        end
        same_nan = isnan.(jl) == isnan.(ml)
        same_nan || @printf("    %s %s: NaN at Julia %s, MATLAB %s\n", run, pn, findall(isnan, mc.log_posterior[k]),
                            findall(isnan, fx[(run, "mode_check.logpost", string(i))]))
        nan_ok &= same_nan
    end
    @printf("  %-12s %-38s gaps grid %.1e, log posterior %.1e, log lik kernel %.1e, mode %.1e\n", run, "mode_check", gaps...)
    @test nan_ok
    @test all(gaps .<= EO2_TOL)
end

@testset "estimation options prefilter, loglinear, filter_covariance, filter_decomposition, mode_check (MATLAB Dynare 7.2)" begin
    D = Dynare
    fx = eo2_read_values(joinpath(EO2_DIR, "fixtures_values.csv"))
    info = eo2_read_info(joinpath(EO2_DIR, "fixtures_info.csv"))
    matlab_error(run) = only(r.value for r in info if r.run == run && r.kind == "error")
    mktempdir() do tmp
        eo2_inputs(tmp)

        @testset "MATLAB's errors" begin
            # dynare_estimation_init.m: prefilter = 1 needs a zero steady state of the observed
            # variables (its log with loglinear)
            for run in ("fs_pref_error", "fs_loglin_pref_error", "sw_pref_error")
                msg = eo2_error_message(() -> eo2_dynare(tmp, run))
                @test msg !== nothing && occursin(replace(matlab_error(run), ';' => ','), msg)
            end
        end

        @testset "Dynare.jl's errors" begin
            # the trends of the measurement equation are not ported for the estimation (its
            # likelihood and smoother would start the trend index at 1 whatever first_obs is)
            text = read(joinpath(tmp, "fs_filt.mod"), String)
            k = findfirst("estimation(", text)
            write(joinpath(tmp, "jl_obs_trends.mod"),
                  text[1:first(k)-1] * "observation_trends;\ngy_obs (0.001);\nend;\n\n" * text[first(k):end])
            msg = eo2_error_message(() -> eo2_dynare(tmp, "jl_obs_trends"))
            @test msg !== nothing && occursin("estimation: models with deterministic or observation trends are not supported yet", msg)
            # MATLAB stores no decomposition without k-step ahead forecasts: an error, as calib_smoother
            write(joinpath(tmp, "jl_dec_nosteps.mod"), replace(text, "filtered_vars, " => ""))
            msg = eo2_error_message(() -> eo2_dynare(tmp, "jl_dec_nosteps"))
            @test msg !== nothing && occursin("estimation: filter_decomposition needs filter_step_ahead (or filtered_vars)", msg)
        end

        @testset "prefilter = 1, fs2000 with demeaned measurement equations" begin
            context = eo2_dynare(tmp, "fs_pref")
            @test context.work.likelihood.prefilter == 1
            eo2_check_smoother(context, fx, "fs_pref")
            eo2_check_likelihood(context, fx, info, "fs_pref", eo2_observations(context, "fs2000_data.csv", 192; prefilter = 1))
        end

        @testset "prefilter = 1, Smets and Wouters (2007) without constants, at the initial values" begin
            context = eo2_dynare(tmp, "sw_pref")
            eo2_check_smoother(context, fx, "sw_pref")
            eo2_check_likelihood(context, fx, info, "sw_pref", eo2_observations(context, "usmodel_data.csv", 230; prefilter = 1))
        end

        @testset "loglinear (data in levels) and loglinear, logdata (data in logs), fs2000 in gross rates" begin
            for (run, file, logdata) in (("fs_loglin", "fs2000_gross_data.csv", false), ("fs_logdata", "fs2000_log_data.csv", true))
                context = eo2_dynare(tmp, run)
                @test context.work.likelihood.loglinear
                eo2_check_smoother(context, fx, run)
                eo2_check_likelihood(context, fx, info, run,
                                     eo2_observations(context, file, 192; loglinear = true, logdata = logdata))
            end
        end

        @testset "filtered_vars, filter_step_ahead, filter_covariance, filter_decomposition" begin
            for run in ("fs_filt", "fs_filt3", "sw_filt")
                context = eo2_dynare(tmp, run)
                eo2_check_smoother(context, fx, run)
            end
        end

        @testset "mode_check" begin
            # fs_mc_inf: mode_check_neighbourhood_size = Inf in the .mod file (the preprocessor
            # writes a bare Inf, repaired by Dynare.jl's JSON reader: src/preprocessor_json.jl)
            for run in ("fs_mc", "fs_mc_opts", "fs_mc_loglin", "sw_mc", "fs_mc_inf")
                context = eo2_dynare(tmp, run)
                mc = context.results.model_results[1].estimation.mode_check
                @test mc isa D.ModeCheckResults
                eo2_check_mode_check(mc, fx, info, run)
                if run == "fs_mc"
                    # mode_check_neighbourhood_size = Inf: the preprocessor writes Inf, which is not
                    # JSON; MATLAB's grid over the whole domain, from the API
                    varobs = context.work.observed_variables
                    mc_inf = D.mode_check(context, mc.mode, eo2_observations(context, "fs2000_data.csv", 192), varobs;
                                          neighbourhood_size = Inf, symmetric_plots = false, display = false)
                    eo2_check_mode_check(mc_inf, fx, info, "fs_mc_inf")
                    # the plots (no MATLAB fixture can cover graphs): one file per 9 parameters
                    files = D.plot_mode_check(mc; context = context)
                    @test length(files) == 1 && all(isfile, files)
                end
            end
        end

        @testset "after a mode search (Dynare.jl's own consistency; the modes differ from MATLAB's in the last digits)" begin
            text = read(joinpath(tmp, "fs_filt3.mod"), String)
            write(joinpath(tmp, "jl_search.mod"),
                  replace(text, "mode_compute=0" => "mode_compute=5", "filter_decomposition" =>
                          "filter_decomposition, mode_check, mode_check_number_of_points=4"))
            context = eo2_dynare(tmp, "jl_search")
            results = context.results.model_results[1]
            mode = collect(Float64, results.estimation.posterior_mode)
            mc = results.estimation.mode_check
            @test mc.mode == mode
            @test all(length.(mc.grid) .== 5)
            # the grid holds the mode: there, the log posterior is the objective at the mode
            varobs = context.work.observed_variables
            obs = eo2_observations(context, "fs2000_data.csv", 192)
            problem = D.DSGELogPosteriorDensity(context, obs, varobs)
            k = findfirst(==(mode[1]), mc.grid[1])
            @test k !== nothing && isapprox(mc.log_posterior[1][k], problem(mode); rtol = 1e-12)
            # the stored filter moments are those of the smoother at the mode
            si = results.estimation.smoother_info
            @test si.filter_step_ahead == [1, 2, 3]
            problem(mode)
            s = D.dsge_smoother(context, obs, varobs; filter_step_ahead = [1, 2, 3])
            m = D.estimation_filter_moments(context, obs, varobs, s; loglinear = false, observed_constant = nothing,
                                            filter_step_ahead = [1, 2, 3], covariance = true, decomposition = true)
            @test s.smoothed_variables ≈ results.estimation.smoother.smoothed_variables rtol = 1e-12
            @test m.P ≈ si.variance rtol = 1e-12
            @test m.PK ≈ si.k_step_ahead_variances rtol = 1e-12
            @test m.decomp ≈ si.filter_decomposition rtol = 1e-12 atol = 1e-15
        end

        @testset "commands after an estimation with loglinear or prefilter = 1" begin
            paths = "\nconditional_forecast_paths;\nvar gy_obs;\nperiods 1:2;\nvalues 0.01;\nend;\n"
            for (i, (base, command, message)) in enumerate(
                (("fs_loglin", "forecast(periods=4);", "forecast: after an estimation with loglinear or prefilter = 1 is not supported yet"),
                 ("fs_pref", "forecast(periods=4);", "forecast: after an estimation with loglinear or prefilter = 1 is not supported yet"),
                 ("fs_pref", paths * "conditional_forecast(parameter_set=calibration, controlled_varexo=(e_a), replic=10);",
                  "conditional_forecast: Conditional forecasting does not support the prefiltering option"),
                 ("fs_loglin", paths * "conditional_forecast(parameter_set=calibration, controlled_varexo=(e_a), replic=10);",
                  "conditional_forecast: after an estimation with loglinear is not supported yet"),
                 ("fs_pref", "calib_smoother(datafile='fs2000_data.csv');",
                  "calib_smoother: after an estimation with loglinear or prefilter = 1 is not supported yet"),
                 ("fs_loglin", "shock_decomposition y;", "after an estimation with loglinear or prefilter = 1 is not supported yet")))
                name = "jl_after_$i"
                write(joinpath(tmp, name * ".mod"), read(joinpath(tmp, base * ".mod"), String) * "\n" * command * "\n")
                msg = eo2_error_message(() -> eo2_dynare(tmp, name))
                ok = msg !== nothing && occursin(message, msg)
                ok || println("    $base then $command: ", msg === nothing ? "no error" : first(msg, 300))
                @test ok
            end
            # smoother2histval.m: the exponential of the smoothed variables of a loglinear estimation
            write(joinpath(tmp, "jl_after_loglin_s2h.mod"), read(joinpath(tmp, "fs_loglin.mod"), String) * "\nsmoother2histval;\n")
            context = eo2_dynare(tmp, "jl_after_loglin_s2h")
            s = context.results.model_results[1].estimation.smoother
            h = context.work.histval
            j = findfirst(==("k"), s.endogenous_names)
            @test h[end, j] == exp(s.smoothed_variables[end, j])
        end
    end
end
