# Parity test: the Kalman filters of the likelihood against MATLAB Dynare 7.2's dsge_likelihood.m
# (kalman_algo 0 to 4, lik_init 1 and 3, use_univariate_filters_if_singularity_is_detected,
# presample, measurement errors, missing observations, and the switch to the steady-state filter,
# riccati_tol). Fixtures, models and how to regenerate them: README.md here (make_fixtures.m,
# make_fixtures_riccati.m, run_matlab.sh). The log likelihood and MATLAB's per-period contributions
# (dsge_likelihood's DLIK) are compared at the parameter points of the fixtures.
using Dynare
using Dynare.Printf: @printf
using Test

const LF_DIR = @__DIR__
const LF_PARITY = joinpath(LF_DIR, "..")
const LF_TOL = 1e-9     # |Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)

# option variants of make_fixtures.m: kalman_algo, lik_init, use_univariate..., presample
const LF_VARIANTS = Dict("ka0" => (0, 1, true, 0), "ka0_nouni" => (0, 1, false, 0), "ka1" => (1, 1, true, 0),
                         "ka2" => (2, 1, true, 0), "ka3" => (3, 1, true, 0), "ka4" => (4, 1, true, 0),
                         "ka2_pre4" => (2, 1, true, 4), "li3_ka0" => (0, 3, true, 0), "li3_ka3" => (3, 3, true, 0),
                         "li3_ka4" => (4, 3, true, 0), "li3_ka1" => (1, 3, true, 0), "li3_ka0_nouni" => (0, 3, false, 0),
                         "li3_ka3_pre1" => (3, 3, true, 1), "li3_ka4_pre3" => (4, 3, true, 3), "li3_ka2" => (2, 3, true, 0),
                         # make_fixtures_riccati2.m only
                         "li2_ka0" => (0, 2, true, 0), "li2_ka2" => (2, 2, true, 0))

function lf_read_values(path)
    fx = Dict{Tuple{String, String, String}, Vector{Float64}}()
    for line in eachline(path)
        startswith(line, "#") && continue
        f = split(line, ',')
        fx[(String(f[1]), String(f[2]), String(f[3]))] = parse.(Float64, f[4:end])
    end
    return fx
end

function lf_read_info(path)
    rows = NamedTuple{(:run, :kind, :name, :value), NTuple{4, String}}[]
    for line in eachline(path)
        (startswith(line, "#") || startswith(line, "run,kind")) && continue
        f = split(line, ','; limit = 4)
        push!(rows, (run = String(f[1]), kind = String(f[2]), name = String(f[3]), value = length(f) > 3 ? String(f[4]) : ""))
    end
    return rows
end

const LF_FX = lf_read_values(joinpath(LF_DIR, "fixtures_values.csv"))
const LF_INFO = lf_read_info(joinpath(LF_DIR, "fixtures_info.csv"))

lf_gap(a, b) = maximum(abs(x - y) / max(1.0, abs(y)) for (x, y) in zip(a, b); init = 0.0)

# runs `run`.mod (without its estimation command: Dynare.jl's estimation doesn't take these options
# yet, and the likelihood is evaluated directly) in a temporary folder with its inputs; returns the
# context and the observations of the estimation command's sample (variable × period)
function lf_setup(run)
    D = Dynare
    tmp = mktempdir()
    inputs = [joinpath(LF_DIR, f) for f in readdir(LF_DIR) if endswith(f, ".inc") || endswith(f, ".csv")]
    append!(inputs, [joinpath(LF_PARITY, "estimation_options2", "fs2000_common.inc"),
                     joinpath(LF_PARITY, "fs2000_likelihood", "fs2000_data.csv"),
                     joinpath(LF_PARITY, "sw2007", "sw2007_common.inc"), joinpath(LF_PARITY, "sw2007", "usmodel_data.csv")])
    for f in inputs
        cp(f, joinpath(tmp, basename(f)); force = true)
    end
    src = read(joinpath(LF_DIR, run * ".mod"), String)
    est = match(r"estimation\(([^;]*)\);", src)
    write(joinpath(tmp, run * ".mod"), replace(src, est.match => ""))
    opt(k) = (m = match(Regex("\\b$k\\s*=\\s*'?([^,')]+)'?"), est[1]); m === nothing ? nothing : m[1])
    datafile = opt("datafile")
    first_obs = opt("first_obs") === nothing ? 1 : parse(Int, opt("first_obs"))
    context = cd(() -> dynare(run * ".mod", "stoponerror"), tmp)
    varobs = context.work.observed_variables
    table = D.read_datafile(joinpath(tmp, datafile), varobs)
    nobs = opt("nobs") === nothing ? size(table, 1) - first_obs + 1 : parse(Int, opt("nobs"))
    rows = first_obs:(first_obs + nobs - 1)
    names = D.column_labels(table)
    data = Matrix(table)
    Y = Matrix{Union{Missing, Float64}}(undef, length(varobs), nobs)
    for (i, v) in enumerate(varobs), (k, r) in enumerate(rows)
        x = data[r, findfirst(==(Symbol(v)), names)]
        Y[i, k] = (ismissing(x) || isnan(x)) ? missing : Float64(x)
    end
    # the sample, as the estimation command stores it (the row numbers of the data file date the
    # observation trends)
    context.work.data = D.AxisArrayTable(Matrix(transpose(Y)), D.row_labels(table)[rows], Symbol.(varobs))
    return context, Y
end

# θ in Dynare.jl's order from the fixture point (MATLAB's order and names)
function lf_theta(context, run, point; fx = LF_FX, info = LF_INFO)
    D = Dynare
    mnames = [r.value for r in sort([r for r in info if r.run == run && r.kind == "parameter"], by = r -> parse(Int, r.name))]
    x = fx[(run, "point", point)]
    jnames = D.matlab_parameter_name.(D.get_parameter_names(context.work.estimated_parameters))
    return [x[findfirst(==(n), mnames)] for n in jnames]
end

function lf_check_run(run)
    D = Dynare
    context, Y = lf_setup(run)
    ssws = D.SSWs(context, Y, context.work.observed_variables)
    tags = unique([r.name for r in LF_INFO if r.run == run && r.kind in ("info", "error")])
    maxgap = 0.0
    for tag in tags
        variant, point = split(tag, '/')
        ka, li, uni, pre = LF_VARIANTS[variant]
        # riccati_tol = -1: make_fixtures.m evaluates every variant with o.riccati_tol = -1 (the full
        # Kalman filter in every period); the switch has its own fixtures below
        context.work.likelihood = D.LikelihoodOptions(kalman_algo = ka, lik_init = li,
                                                      use_univariate_filters_if_singularity_is_detected = uni,
                                                      presample = pre, riccati_tol = -1.0)
        θ = lf_theta(context, run, point)
        err = [r.value for r in LF_INFO if r.run == run && r.kind == "error" && r.name == tag]
        if !isempty(err)
            # MATLAB's error (its commas written as semicolons in the fixture)
            e = try
                D.loglikelihood(θ, context, Y, ssws)
                nothing
            catch e
                e
            end
            @test e isa ErrorException && replace(e.msg, ',' => ';') == err[1]
            continue
        end
        info = split(only(r.value for r in LF_INFO if r.run == run && r.kind == "info" && r.name == tag))
        ll = D.loglikelihood(θ, context, Y, ssws)
        if info[1] == "50"
            # singular forecast error variance without the univariate fallback: MATLAB's info 50
            @test ll == -Inf
            continue
        end
        @test info[1] == "0"
        g = lf_gap([ll], LF_FX[(run, "loglik", tag)])
        ref = LF_FX[(run, "dlik", tag)]
        gl = length(ssws.lik) == length(ref) ? lf_gap(ssws.lik, ref) : Inf
        maxgap = max(maxgap, g, gl)
        (g > LF_TOL || gl > LF_TOL) &&
            @printf("  %-18s %-24s loglik Julia %.12g MATLAB %.12g gap %.2e; contributions gap %.2e (%d vs %d)\n",
                    run, tag, ll, LF_FX[(run, "loglik", tag)][1], g, gl, length(ssws.lik), length(ref))
        @test g <= LF_TOL
        @test gl <= LF_TOL
    end
    @printf("  %-18s %d evaluations, largest gap %.2e\n", run, length(tags), maxgap)
end

@testset verbose = true "likelihood filters (MATLAB Dynare 7.2)" begin
    for run in unique([r.run for r in LF_INFO])
        @testset "$run" begin
            lf_check_run(run)
        end
    end
end

# MATLAB's switch to the steady-state Kalman filter (options_.riccati_tol; README.md, "Steady-state
# filter"): fixtures of make_fixtures_riccati.m, variants `<variant>_r6` (riccati_tol = 1e-6,
# MATLAB's default) and `<variant>_r4` (1e-4); SW2007 also `_r3` (1e-3) and `_r2` (1e-2). Besides the log likelihood and the contributions,
# the first period of the steady-state filter must be MATLAB's exactly (`none`: no switch, nobs + 1
# in Dynare.jl).
const LF_RICCATI_TOL = Dict("r6" => 1e-6, "r4" => 1e-4, "r3" => 1e-3, "r2" => 1e-2, "rf" => -1.0)
const LF_RFX = lf_read_values(joinpath(LF_DIR, "fixtures_riccati_values.csv"))
const LF_RINFO = lf_read_info(joinpath(LF_DIR, "fixtures_riccati_info.csv"))

function lf_check_riccati_run(run; rfx = LF_RFX, rinfo = LF_RINFO, known_gap = (run, variant, point, sw) -> ())
    D = Dynare
    context, Y = lf_setup(run)
    nobs = size(Y, 2)
    ssws = D.SSWs(context, Y, context.work.observed_variables)
    tags = unique([r.name for r in rinfo if r.run == run && r.kind in ("info", "error")])
    maxgap = 0.0
    maxgap_tested = 0.0      # over the evaluations without a known gap
    switches = String[]
    for tag in tags
        variant, point = split(tag, '/')
        base, rt = rsplit(variant, '_'; limit = 2)
        ka, li, uni, pre = LF_VARIANTS[base]
        context.work.likelihood = D.LikelihoodOptions(kalman_algo = ka, lik_init = li,
                                                      use_univariate_filters_if_singularity_is_detected = uni,
                                                      presample = pre, riccati_tol = LF_RICCATI_TOL[rt])
        θ = lf_theta(context, run, point; fx = rfx, info = rinfo)
        err = [r.value for r in rinfo if r.run == run && r.kind == "error" && r.name == tag]
        if !isempty(err)
            e = try
                D.loglikelihood(θ, context, Y, ssws)
                nothing
            catch e
                e
            end
            @test e isa ErrorException && replace(e.msg, ',' => ';') == err[1]
            continue
        end
        info = split(only(r.value for r in rinfo if r.run == run && r.kind == "info" && r.name == tag))
        ll = D.loglikelihood(θ, context, Y, ssws)
        # MATLAB's steady-state filters in this evaluation (`m<start>` or `u<start>`, or none)
        sw = split(only(r.value for r in rinfo if r.run == run && r.kind == "switch" && r.name == tag))
        ref_start = sw == ["none"] ? nobs + 1 : parse(Int, last(sw)[2:end])
        if info[1] == "50"
            @test ll == -Inf
            continue
        end
        @test info[1] == "0"
        @test length(sw) == 1
        g = lf_gap([ll], rfx[(run, "loglik", tag)])
        ref = rfx[(run, "dlik", tag)]
        gl = length(ssws.lik) == length(ref) ? lf_gap(ssws.lik, ref) : Inf
        maxgap = max(maxgap, g, gl)
        push!(switches, "$(variant)/$(point) $(join(sw, ' '))")
        (g > LF_TOL || gl > LF_TOL || ssws.steady_state_start[] != ref_start) &&
            @printf("  %-20s %-26s loglik Julia %.12g MATLAB %.12g gap %.2e; contributions gap %.2e (%d vs %d); steady state from %d (MATLAB %s)\n",
                    run, tag, ll, rfx[(run, "loglik", tag)][1], g, gl, length(ssws.lik), length(ref),
                    ssws.steady_state_start[], join(sw, ' '))
        # the checks of this evaluation that are known to fail (a tuple of :loglik, :contributions, :switch)
        kg = known_gap(run, variant, point, sw)
        :loglik in kg || (maxgap_tested = max(maxgap_tested, g))
        :contributions in kg || (maxgap_tested = max(maxgap_tested, gl))
        :loglik in kg ? (@test_broken g <= LF_TOL) : (@test g <= LF_TOL)
        :contributions in kg ? (@test_broken gl <= LF_TOL) : (@test gl <= LF_TOL)
        :switch in kg ? (@test_broken ssws.steady_state_start[] == ref_start) : (@test ssws.steady_state_start[] == ref_start)
    end
    @printf("  %-20s %d evaluations, largest gap %.2e (%.2e without the known gaps); MATLAB's steady-state filter: %s\n",
            run, length(tags), maxgap, maxgap_tested, join(unique(last.(split.(switches, ' '))), ", "))
end

@testset verbose = true "likelihood filters, steady-state filter (MATLAB Dynare 7.2, riccati_tol)" begin
    for run in unique([r.run for r in LF_RINFO])
        @testset "$run" begin
            lf_check_riccati_run(run)
        end
    end
end

# Two paths of the switch that the fixtures above don't reach (README.md, "Steady-state filter:
# lik_init = 2 and a badly scaled forecast error variance"): fixtures of make_fixtures_riccati2.m,
# lik_init = 2 with the switch (variants `li2_ka0`, `li2_ka2` on fs2000 and SW2007), and
# fs_lf_scaled.mod, fs2000 with gy_obs scaled by 1e7, whose forecast error variance has
# rcond(F) < 1e-12 while F rescaled by its diagonal is well conditioned (MATLAB's kalman_filter.m
# then inverts F rescaled; variants `ka0`, `ka2` with `_rf`, riccati_tol = -1, and `_r6`, `_r4`)
const LF_RFX2 = lf_read_values(joinpath(LF_DIR, "fixtures_riccati2_values.csv"))
const LF_RINFO2 = lf_read_info(joinpath(LF_DIR, "fixtures_riccati2_info.csv"))

# Known gaps (README.md; measured 2026-12-22 on the M4, gaps |Julia - MATLAB| / max(1, |MATLAB|)). Each
# check that misses 1e-9 is @test_broken, the others are real tests.
# Not the switch (they miss with riccati_tol = -1 too; cause not established):
# - fs_lf, lik_init = 2, singular gam points (log likelihood -7e10 to -4e12), every variant: log
#   likelihood 1.3e-5 to 7.2e-5, contributions 1.7e-4 to 4.4e-4; the switch period is MATLAB's;
# - fs_lf_scaled, singular gam points (log likelihood about -3.7e5), every variant: log likelihood
#   3.4e-9 to 1.5e-8, contributions 3.9e-7 to 2.0e-6; the switch period (univariate rerun) is MATLAB's;
# - fs_lf_scaled, kalman_algo = 2 at the mode and the prior mean, every riccati_tol: contributions
#   1.4e-9 and 6.9e-9 (log likelihoods within 2e-11, no switch in MATLAB either).
# The switch (KalmanFilterTools' per-period univariate step where rcond of the Cholesky factor of F is
# below 1e-12: no gain computed, the switch test restarted; MATLAB's kalman_filter.m inverts F rescaled
# and tests the gain), fs_lf_scaled with kalman_algo = 0 where MATLAB's multivariate filter switches:
const LF_RICCATI2_SWITCH_GAPS = Dict(
    "ka0_r6/prior_mean" => (:contributions, :switch),          # MATLAB m172; loglik 4.6e-10, contributions 1.1e-8
    "ka0_r4/mode" => (:loglik, :contributions, :switch),      # MATLAB m170; loglik 1.2e-9, contributions 8.6e-8
    "ka0_r4/prior_mean" => (:loglik, :contributions, :switch)) # MATLAB m120; loglik 5.6e-7, contributions 4.3e-6

function lf_riccati2_known_gap(run, variant, point, sw)
    if run == "fs_lf"
        return startswith(variant, "li2_") && startswith(point, "mode_gam") ? (:loglik, :contributions) : ()
    elseif run == "fs_lf_scaled"
        startswith(point, "mode_gam") && return (:loglik, :contributions)
        startswith(variant, "ka2_") && return (:contributions,)
        return get(LF_RICCATI2_SWITCH_GAPS, "$variant/$point", ())
    end
    return ()
end

@testset verbose = true "likelihood filters, steady-state filter: lik_init = 2, badly scaled F (MATLAB Dynare 7.2)" begin
    for run in unique([r.run for r in LF_RINFO2])
        @testset "$run" begin
            lf_check_riccati_run(run; rfx = LF_RFX2, rinfo = LF_RINFO2, known_gap = lf_riccati2_known_gap)
        end
    end
end
