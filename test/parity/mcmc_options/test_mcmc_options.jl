# Parity test of the MCMC options of the estimation command against MATLAB Dynare 7.2:
# mh_tune_jscale, load_mh_file, mh_recover, bayesian_irf, moments_varendo, forecast after an MCMC,
# sub_draws. Fixtures, the replay of MATLAB's random numbers and the tolerances: README.md here.
using Dynare
using LinearAlgebra
using Dynare.Printf: @sprintf, @printf
using Test

const MO_DIR = @__DIR__
const MO_TOL = 1e-9          # |Julia - MATLAB| <= MO_TOL * max(1, |MATLAB|) for deterministic objects

mo_num(s) = s == "NaN" ? NaN : s == "Inf" ? Inf : s == "-Inf" ? -Inf : parse(Float64, s)
mo_lines(file) = [l for l in eachline(joinpath(MO_DIR, file)) if !startswith(l, "#")]

# fixtures_<case>.csv: quantity,index,name,value
function mo_fixture(case)
    d = Dict{String, Vector{Tuple{Int, Float64}}}()
    for l in mo_lines("fixtures_$case.csv")[2:end]
        f = split(l, ',')
        push!(get!(d, f[1], Tuple{Int, Float64}[]), (parse(Int, f[2]), mo_num(f[4])))
    end
    return d
end
mo_values(fx, q) = [v for (_, v) in sort(fx[q])]
mo_scalar(fx, q) = only(mo_values(fx, q))
mo_matrix(fx, q, n) = permutedims(reshape(mo_values(fx, q), n, n))    # written row by row
# rows of numbers after the first column (normals, iterations, tune, subsample, ...)
mo_rows(file) = [[mo_num(x) for x in split(l, ',')[2:end]] for l in mo_lines(file)]
# chains_<case>.csv: block,iter,parameters...,logpost -> MHChains (MATLAB's order of the parameters)
function mo_chains(case, npar)
    rows = [[mo_num(x) for x in split(l, ',')] for l in mo_lines("chains_$case.csv")[2:end]]
    nblck = Int(maximum(r[1] for r in rows))
    replic = Int(maximum(r[2] for r in rows))
    draws = zeros(replic, npar, nblck)
    logpost = zeros(replic, nblck)
    for r in rows
        b, t = Int(r[1]), Int(r[2])
        draws[t, :, b] = r[3:2+npar]
        logpost[t, b] = r[3+npar]
    end
    return Dynare.MHChains(draws, logpost, zeros(nblck, npar), zeros(nblck), zeros(Int, nblck), NaN)
end
# oo_<case>.csv: path,rows,columns,values
function mo_oo(case)
    d = Dict{String, Matrix{Float64}}()
    for l in mo_lines("oo_$case.csv")
        f = split(l, ',')
        f[1] == "varlist" && continue
        r, c = parse(Int, f[2]), parse(Int, f[3])
        d[f[1]] = reshape([mo_num(x) for x in f[4:end]], r, c)
    end
    return d
end
mo_varlist(case) = String.(split(only(filter(l -> startswith(l, "varlist,"), mo_lines("oo_$case.csv"))), ',')[4:end])

mo_gap(j, m) = (isnan(j) && isnan(m)) || j == m ? 0.0 : abs(j - m) / max(1.0, abs(m))
mo_gap(j::AbstractArray, m::AbstractArray) = size(j) == size(m) ? maximum(mo_gap.(j, m); init = 0.0) : Inf
relerr(a, b) = maximum(abs.(a .- b)) / max(maximum(abs.(b)), floatmin())
# relative to the largest MATLAB value, NaN where MATLAB has NaN (too few draws for an HPD interval)
function relerr_nan(a, b)
    size(a) == size(b) || return Inf
    all(isnan.(a) .== isnan.(b)) || return Inf
    k = .!isnan.(b)
    any(k) || return 0.0
    return maximum(abs.(a[k] .- b[k])) / max(maximum(abs.(b[k])), floatmin())
end

function mo_options(fx)
    return Dynare.MHOptions(replic = Int(mo_scalar(fx, "replic")), nblck = Int(mo_scalar(fx, "nblck")),
                            jscale = mo_scalar(fx, "mh_jscale"), init_scale_factor = mo_scalar(fx, "mh_init_scale_factor"),
                            drop = mo_scalar(fx, "mh_drop"), conf_sig = mo_scalar(fx, "mh_conf_sig"),
                            max_number_of_bytes = mo_scalar(fx, "MaxNumberOfBytes"),
                            harmonic_mean_tolerance = mo_scalar(fx, "harmonic_mean_tolerance"))
end

# the posterior statistics of the draws `chains` against MATLAB's (fixtures_<case>.csv)
function mo_check_statistics(fx, chains, options; label = "")
    stats = Dynare.mh_posterior_statistics(chains, options)
    gaps = [relerr_nan(stats.mean, mo_values(fx, "posterior_mean")), relerr_nan(stats.median, mo_values(fx, "posterior_median")),
            relerr_nan(stats.var, mo_values(fx, "posterior_variance")), relerr_nan(stats.hpd_lb, mo_values(fx, "posterior_hpdinf")),
            relerr_nan(stats.hpd_ub, mo_values(fx, "posterior_hpdsup")),
            relerr_nan(stats.deciles, reduce(hcat, [mo_values(fx, "posterior_decile_$d") for d in 1:9]))]
    @test all(gaps .<= 1e-10)
    m = mo_scalar(fx, "log_marginal_density_mhm")
    @test isfinite(m) ? abs(stats.log_marginal_density_mhm - m) <= 1e-8 : isequal(stats.log_marginal_density_mhm, m)
    @printf("  %-12s posterior statistics: largest relative gap %.1e; log marginal density %.6f (MATLAB %.6f)\n",
            label, maximum(gaps), stats.log_marginal_density_mhm, m)
    return stats
end

# MATLAB's `options_.riccati_tol = -1;` (the full Kalman filter in every period) before the estimation
# command: make_fixtures.m runs every case so (run_case's verbatim block), and the log likelihoods of
# ../likelihood_filters used below were made so too
mo_full_filter(text) = (count("estimation(", text) == 1 || error("one estimation command expected");
                        replace(text, "estimation(" => "options_.riccati_tol = -1;\nestimation("))

# the setting of every case: fs2000_rho005 at the mode of ../mode_file (no MCMC: mh_replic = 0)
function mo_setup(tmp)
    for (dir, file) in (("forecast", "fs2000_common.inc"), ("fs2000_likelihood", "fs2000_data.csv"),
                        ("mode_file", "fs2000_rho005_mode.mat"))
        cp(joinpath(MO_DIR, "..", dir, file), joinpath(tmp, file); force = true)
    end
    for f in readdir(MO_DIR)
        endswith(f, ".mod") && write(joinpath(tmp, f), mo_full_filter(read(joinpath(MO_DIR, f), String)))
    end
    write(joinpath(tmp, "mo_base.mod"), mo_full_filter("""
          @#include "fs2000_common.inc"
          estimation(datafile='fs2000_data.csv', nobs=192, plot_priors=0, nograph, nodiagnostic, mode_compute=0, mode_file=fs2000_rho005_mode, mh_replic=0);
          """))
    context = cd(() -> dynare(joinpath(tmp, "mo_base.mod"), "stoponerror"), tmp)
    varobs = context.work.observed_variables
    observations = Dynare.get_transposed_data!(context, joinpath(tmp, "fs2000_data.csv"), Dynare.EstimationOptions().data,
                                               varobs, Dynare.Undated(typemin(Int)), Dynare.Undated(typemin(Int)), 192)
    return context, varobs, observations
end

@testset "MCMC options (MATLAB Dynare 7.2)" begin
D = Dynare
tmp = mktempdir()
context, varobs, observations = mo_setup(tmp)
ep = context.work.estimated_parameters
npar = length(ep)
s = D.mh_setup(context, observations, varobs)
perm, iperm = s.perm, s.iperm
logpost = s.logpost
println("MCMC options: parity with MATLAB Dynare 7.2 (tolerance $MO_TOL; draws 1e-10 relative)")

@testset "mh_tune_jscale: replay of MATLAB's random numbers" begin
    for case in ("mo_tune_a", "mo_tune_b", "mo_tune_c")
        fx = mo_fixture(case)
        options = mo_options(fx)
        @test mo_values(fx, "lb") == s.lb && mo_values(fx, "ub") == s.ub
        tune = D.MHTuneOptions(target = mo_scalar(fx, "tune_target"), guess = mo_scalar(fx, "tune_guess"),
                               maxiter = Int(mo_scalar(fx, "tune_maxiter")), rho = mo_scalar(fx, "tune_rho"),
                               stepsize = Int(mo_scalar(fx, "tune_stepsize")), c1 = mo_scalar(fx, "tune_c1"),
                               c2 = mo_scalar(fx, "tune_c2"), c3 = Int(mo_scalar(fx, "tune_c3")))
        normals = reduce(hcat, mo_rows("normals_$case.csv"))
        tune_rows = mo_rows("tune_$case.csv")
        iter_rows = mo_rows("iterations_$case.csv")
        uniforms = filter(!isnan, vcat([r[2] for r in tune_rows], [r[2] for r in iter_rows]))
        rng = D.MHReplayRandom(normals, uniforms)
        start = mo_values(fx, "start")
        invhess = mo_matrix(fx, "invhess", npar)
        trace = Tuple{Float64, Float64}[]
        steps = NTuple{5, Float64}[]
        scale = D.calibrate_mh_scale_parameter(logpost, invhess, start, s.lb, s.ub, tune, rng; trace = trace, steps = steps)
        m = mo_scalar(fx, "mh_jscale")
        @test mo_gap(scale, m) <= 1e-12
        @test length(trace) == length(tune_rows)
        lp_m = [r[1] for r in tune_rows]
        lp_j = first.(trace)
        @test isinf.(lp_j) == isinf.(lp_m)
        fin = isfinite.(lp_m)
        lp_gap = maximum(abs.(lp_j[fin] .- lp_m[fin]); init = 0.0)
        @test lp_gap <= 1e-6
        step_m = hcat(mo_values(fx, "tune_step_iteration"), mo_values(fx, "tune_step_scale"), mo_values(fx, "tune_step_correction"),
                      mo_values(fx, "tune_step_r1"), mo_values(fx, "tune_step_r2"))
        step_j = reduce(vcat, [collect(x)' for x in steps])
        @test size(step_j) == size(step_m)
        @test mo_gap(step_j, step_m) <= 1e-12
        # the sampler after the tuning, with the tuned scale (the rest of MATLAB's random numbers)
        o2 = D.MHOptions(replic = options.replic, nblck = options.nblck, jscale = scale, init_scale_factor = options.init_scale_factor,
                         drop = options.drop, conf_sig = options.conf_sig)
        chains = D.rwmh_sampler(logpost, start, invhess, s.lb, s.ub; proposal_bounds = s.proposal_bounds, options = o2, rng = rng)
        @test rng.inormal == size(normals, 2) && rng.iuniform == length(uniforms)
        mchains = mo_chains(case, npar)
        draw_gap = relerr(chains.draws, mchains.draws)
        @test draw_gap <= 1e-10
        @test chains.accepted ./ options.replic == mo_values(fx, "acceptance_ratio")
        @printf("  %-12s %d tuning draws, %d updates, scale %.6g (MATLAB %.6g); log posterior gap %.1e; chains: relative gap %.1e\n",
                case, length(trace), length(steps), scale, m, lp_gap, draw_gap)
        mo_check_statistics(fx, mchains, options; label = case)
    end
end

@testset "load_mh_file: MATLAB's files continued with MATLAB's random numbers" begin
    mdir = joinpath(tmp, "mo_load", "metropolis")
    mkpath(mdir)
    for f in readdir(joinpath(MO_DIR, "metropolis_mo_load"))
        cp(joinpath(MO_DIR, "metropolis_mo_load", f), joinpath(mdir, f); force = true)
    end
    storage = D.MHStorage(mdir, "mo_load")
    fx1 = mo_fixture("mo_load")
    fx2 = mo_fixture("mo_load_2")
    # mh_replic = 0: the draws of session 1 and their statistics
    state0 = D.mh_load_state(storage, npar, 0, 2; display = false)
    chains0 = D.mh_run_chains(state0, fill(logpost, 2), fill(nothing, 2), s.proposal_bounds...)
    m1 = mo_chains("mo_load", npar)
    @test chains0.draws == m1.draws && chains0.logpost == m1.logpost
    @test chains0.accepted ./ chains0.session_replic ≈ mo_values(fx1, "acceptance_ratio") rtol = 1e-15
    mo_check_statistics(fx1, chains0, mo_options(fx1); label = "mo_load")
    # session 2: 200 more draws per chain
    state = D.mh_load_state(storage, npar, 200, 2; display = false)
    @test state.record.sessions == [300, 200] && state.remaining == [200, 200]
    @test relerr(state.record.proposal_chol, mo_matrix(fx2, "proposal_chol", npar)) <= 1e-12
    @test state.record.jscale == mo_scalar(fx2, "mh_jscale")
    normals = reduce(hcat, mo_rows("normals_mo_load_2.csv"))
    iter_rows = mo_rows("iterations_mo_load_2.csv")
    uniforms = filter(!isnan, [r[2] for r in iter_rows])
    rng = D.MHReplayRandom(normals, uniforms)
    trace = Tuple{Float64, Float64}[]
    chains = D.mh_run_chains(state, fill(logpost, 2), fill(rng, 2), s.proposal_bounds...; trace = trace)
    @test rng.inormal == size(normals, 2) && rng.iuniform == length(uniforms)
    m2 = mo_chains("mo_load_2", npar)
    draw_gap = relerr(chains.draws, m2.draws)
    @test size(chains.draws) == (500, npar, 2) && draw_gap <= 1e-10
    @test chains.draws[1:300, :, :] == m1.draws
    lp_m = [r[1] for r in iter_rows]
    fin = isfinite.(lp_m)
    @test isinf.(first.(trace)) == isinf.(lp_m)
    @test maximum(abs.(first.(trace)[fin] .- lp_m[fin])) <= 1e-6
    @test chains.accepted ./ chains.session_replic == mo_values(fx2, "acceptance_ratio")
    @printf("  mo_load_2    continued 2 x 200 draws: relative gap %.1e; acceptance %s\n", draw_gap,
            join(string.(chains.accepted ./ 200), ", "))
    mo_check_statistics(fx2, m2, mo_options(fx2); label = "mo_load_2")
    @test relerr(D.mh_posterior_statistics(chains, mo_options(fx2)).mean, mo_values(fx2, "posterior_mean")) <= 1e-10
end

# the posterior analyses: MATLAB's chains, MATLAB's choice of draws (replayed from its uniforms)
function mo_uniforms(case, call)
    u = Float64[]
    for r in mo_rows("subsample_$case.csv")
        Int(r[1]) == call && append!(u, r[3:4])
    end
    k = Ref(0)
    return (() -> (k[] += 1; u[k[]])), length(u) ÷ 2, k
end
mo_subdraws(case, call) = reduce(vcat, [transpose(r[3:end]) for r in mo_rows("subdraws_$case.csv") if Int(r[1]) == call])

@testset "bayesian_irf, moments_varendo, forecast: replay of MATLAB's draws" begin
    for (case, opt) in (("mo_post", (irf = 8, irf_shocks = String[], relative_irf = false, ar = 2, steps = [1, 4],
                                     ccorr = true, horizon = 5, moments = true, smoother = true)),
                        ("mo_post1", (irf = 6, irf_shocks = ["e_m"], relative_irf = true, ar = 5, steps = Int[],
                                      ccorr = false, horizon = 3, moments = false, smoother = false)))
        # the options of mo_post.mod and mo_post1.mod
        fx = mo_fixture(case)
        oo = mo_oo(case)
        options = mo_options(fx)
        mchains = mo_chains(case, npar)
        chains = D.MHChains(mchains.draws[:, iperm, :], mchains.logpost, zeros(size(mchains.draws, 3), npar),
                            zeros(size(mchains.draws, 3)), zeros(Int, size(mchains.draws, 3)), NaN)
        replic, _, nblck = size(chains.draws)
        sub = mo_scalar(fx, "sub_draws")
        B, flag, per_chain = D.posterior_number_of_subdraws(replic, nblck, options.drop, isnan(sub) ? -1 : Int(sub), 1200)
        @test !flag
        variables = mo_varlist(case)
        endo = String.(D.get_endogenous(context.symboltable))
        exo = String.(D.get_exogenous(context.symboltable))
        max_nruns = D.mh_max_nruns(npar, options)
        gaps = Dict{String, Float64}()
        gap!(k, j, m) = (gaps[k] = max(get(gaps, k, 0.0), mo_gap(j, m)))
        call = 0
        # bayesian_irf (always a random subsample)
        call += 1
        uniform, nu, used = mo_uniforms(case, call)
        @test nu == B
        draws, = D.posterior_subsample(chains, options.drop, B; uniform = uniform, max_nruns = max_nruns)
        @test used[] == 2B
        @test draws == mo_subdraws(case, call)[:, iperm]
        irf = D.posterior_irf(context, draws, observations, varobs; variables = variables, irf = opt.irf,
                              irf_shocks = opt.irf_shocks, relative_irf = opt.relative_irf, conf_sig = options.conf_sig,
                              display = false)
        @test irf.shocks == (isempty(opt.irf_shocks) ? exo : opt.irf_shocks)
        for (k, sh) in enumerate(irf.shocks), (j, v) in enumerate(variables)
            name = "$(v)_$(sh)"
            for (f, a) in (("Mean", irf.irf.mean), ("Median", irf.irf.median), ("Var", irf.irf.var),
                           ("HPDinf", irf.irf.hpd_inf), ("HPDsup", irf.irf.hpd_sup))
                gap!("PosteriorIRF.$f", a[:, j, k], vec(oo["PosteriorIRF.dsge.$f.$name"]))
            end
            gap!("PosteriorIRF.deciles", transpose(irf.irf.deciles[:, :, j, k]), oo["PosteriorIRF.dsge.deciles.$name"])
        end
        # moments_varendo (another random subsample)
        if opt.moments
            call += 1
            uniform, nu, used = mo_uniforms(case, call)
            draws, = D.posterior_subsample(chains, options.drop, B; uniform = uniform, max_nruns = max_nruns)
            @test draws == mo_subdraws(case, call)[:, iperm]
            mom = D.posterior_theoretical_moments(context, draws, observations, varobs; variables = variables, ar = opt.ar,
                                                  conditional_variance_decomposition = opt.steps,
                                                  contemporaneous_correlation = opt.ccorr, conf_sig = options.conf_sig,
                                                  display = false)
            P = "PosteriorTheoreticalMoments.dsge"
            fields(pm) = (("Mean", pm.mean), ("Median", pm.median), ("Variance", pm.var), ("HPDinf", pm.hpd_inf),
                          ("HPDsup", pm.hpd_sup))
            nv = length(variables)
            for i in 1:nv, j in i:nv
                key = "$(variables[i]).$(variables[j])"
                for (f, a) in fields(mom.covariance)
                    gap!("covariance.$f", a[i, j], only(oo["$P.covariance.$f.$key"]))
                end
                gap!("covariance.deciles", mom.covariance.deciles[:, i, j], vec(oo["$P.covariance.deciles.$key"]))
                for (f, a) in fields(mom.contemporaneous_correlation)
                    gap!("contemporaneous_correlation.$f", a[i, j], only(oo["$P.contemporeaneous_correlation.$f.$key"]))
                end
                gap!("contemporaneous_correlation.deciles", mom.contemporaneous_correlation.deciles[:, i, j],
                     vec(oo["$P.contemporeaneous_correlation.deciles.$key"]))
            end
            for i in 1:nv, j in 1:nv
                key = "$(variables[i]).$(variables[j])"
                for (f, a) in fields(mom.correlation)
                    gap!("correlation.$f", a[i, j, :], vec(oo["$P.correlation.$f.$key"]))
                end
                for k in 1:opt.ar
                    gap!("correlation.deciles", mom.correlation.deciles[:, i, j, k], vec(oo["$P.correlation.deciles.$key{$k}"]))
                end
            end
            for (i, v) in enumerate(variables), (k, sh) in enumerate(exo)
                key = "$v.$sh"
                for (f, a) in fields(mom.variance_decomposition)
                    gap!("VarianceDecomposition.$f", a[i, k], only(oo["$P.VarianceDecomposition.$f.$key"]))
                end
                gap!("VarianceDecomposition.deciles", mom.variance_decomposition.deciles[:, i, k],
                     vec(oo["$P.VarianceDecomposition.deciles.$key"]))
                for (f, a) in fields(mom.conditional_variance_decomposition)
                    gap!("ConditionalVarianceDecomposition.$f", a[i, :, k], vec(oo["$P.ConditionalVarianceDecomposition.$f.$key"]))
                end
                gap!("ConditionalVarianceDecomposition.deciles", mom.conditional_variance_decomposition.deciles[:, i, :, k],
                     oo["$P.ConditionalVarianceDecomposition.deciles.$key"])
            end
            @test vec(oo["$P.ConditionalVarianceDecomposition.Steps"]) == opt.steps
        end
        # the smoother and the forecasts at the draws of prior_posterior_statistics
        if B == per_chain
            draws = D.posterior_statistics_draws(chains, options.drop, B; max_nruns = max_nruns)
        else
            call += 1
            uniform, nu, used = mo_uniforms(case, call)
            draws = D.posterior_statistics_draws(chains, options.drop, B; uniform = uniform, max_nruns = max_nruns)
        end
        ppsdraws = reduce(vcat, [transpose(r) for r in mo_rows("ppsdraws_$case.csv")])[:, iperm]
        @test draws == ppsdraws
        fcn = mo_rows("fcnormals_$case.csv")
        nxs = length(fcn[1]) ÷ opt.horizon
        ps = D.posterior_smoother(context, draws, observations, varobs; conf_sig = options.conf_sig, display = false,
                                  forecast = opt.horizon, forecast_draws = [reshape(r, nxs, opt.horizon) for r in fcn])
        for (pmname, pm) in (("MeanForecast", ps.mean_forecast), ("PointForecast", ps.point_forecast))
            for v in variables
                j = findfirst(==(v), endo)
                for (f, a) in (("Mean", pm.mean), ("Median", pm.median), ("Var", pm.var), ("HPDinf", pm.hpd_inf),
                               ("HPDsup", pm.hpd_sup))
                    gap!("$pmname.$f", a[:, j], vec(oo["$pmname.$f.$v"]))
                end
                gap!("$pmname.deciles", pm.deciles[:, :, j], oo["$pmname.deciles.$v"])
            end
        end
        if opt.smoother   # MATLAB stores the smoothed variables with the smoother option only
            for v in variables
                j = findfirst(==(v), endo)
                gap!("SmoothedVariables.Mean", ps.smoothed_variables.mean[:, j], vec(oo["SmoothedVariables.Mean.$v"]))
            end
        end
        println("  $case: $B parameter draws (", B == per_chain ? "the first B kept draws" : "a random subsample", ")")
        for (k, g) in sort(collect(gaps))
            @test g <= MO_TOL
            @printf("    %-46s gap %.1e\n", k, g)
        end
    end
end

@testset "load_mh_file and mh_recover: Dynare.jl's own files" begin
    # not parity checks with MATLAB: a run continued with load_mh_file draws what one longer run
    # draws; a run interrupted and completed with mh_recover draws what an uninterrupted run draws
    results = context.results.model_results[1].estimation
    mode, invhess = results.posterior_mode, results.posterior_mode_covariance
    st = D.MHStorage(joinpath(tmp, "recover", "metropolis"), "recover")
    sample(o; kw...) = (D.Random.seed!(20261221);
                     D.posterior_sampler!(context, observations, varobs, mode, invhess; options = o, threaded = false,
                                          storage = st, display = false, kw...);
                     copy(results.mh_chains.draws))
    o(replic) = D.MHOptions(replic = replic, nblck = 2)
    full = sample(o(1500))
    @test isfile(D.mh_history_file(st)) && isfile(D.mh_chain_file(st, 2))
    # interrupted in chain 2 after draw 1200 (its file was saved after draw 1000), then recovered
    @test_throws ErrorException sample(o(1500); interrupt = (b, i) -> b == 2 && i == 1200)
    rec = D.deserialize(D.mh_history_file(st))
    @test !rec.completed
    @test size(D.deserialize(D.mh_chain_file(st, 2)).draws, 1) == 1000
    @test sample(o(1500); recover = true) == full
    @test D.deserialize(D.mh_history_file(st)).completed
    @test_throws ErrorException sample(o(1500); recover = true)       # MATLAB: "mh_recover option not required!"
    # interrupted in chain 1 before its first save: chain 1 restarts, chain 2 runs
    @test_throws ErrorException sample(o(1500); interrupt = (b, i) -> b == 1 && i == 700)
    @test !isfile(D.mh_chain_file(st, 1))
    @test sample(o(1500); recover = true) == full
    # 900 draws, then 600 more with load_mh_file: the 1500 draws of one run
    sample(o(900))
    @test sample(o(600); load = true) == full
    @test D.deserialize(D.mh_history_file(st)).sessions == [900, 600]
    # mh_replic = 0 with load_mh_file: the draws as they are
    @test sample(o(0); load = true) == full
    # The two cases of the local patch of posterior_sampler_core.m in the Dynare 7.2 install
    # (PORTING_STATUS.md, "Local patches in the Dynare 7.2 installs"; ../local_fixes/README.md).
    # (i) the interrupted run was itself a load_mh_file continuation: 300 draws, then 1200 more,
    # interrupted in chain 2 after draw 1100 of the continuation (its file saved after draw 1000)
    sample(o(300))
    @test_throws ErrorException sample(o(1200); load = true, interrupt = (b, i) -> b == 2 && i == 1100)
    @test !D.deserialize(D.mh_history_file(st)).completed
    @test size(D.deserialize(D.mh_chain_file(st, 2)).draws, 1) == 1300
    @test sample(o(1200); recover = true) == full
    @test D.deserialize(D.mh_history_file(st)).sessions == [300, 1200]
    # ... and interrupted in chain 2 before the continuation saved it (the chain restarts from the
    # end of the first session)
    sample(o(900))
    @test_throws ErrorException sample(o(600); load = true, interrupt = (b, i) -> b == 2 && i == 300)
    @test size(D.deserialize(D.mh_chain_file(st, 2)).draws, 1) == 900
    @test sample(o(600); recover = true) == full
    # (ii) chains that completed the interrupted run after the first incomplete chain (as on a
    # parallel run): 3 chains, the crash state built from a complete run, with the history file as
    # it was at the start of the run and the file of chain `b` as it was after draw `i` (none: no
    # save yet), the other chains complete
    o3(replic) = D.MHOptions(replic = replic, nblck = 3)
    full3 = sample(o3(1500))
    for (b, i) in ((2, 1100), (1, 700), (1, 1100))
        saved = Dict{Symbol, Any}()
        keep = (c, j) -> begin
            c == 1 && j == 1 && (saved[:history] = read(D.mh_history_file(st)))
            c == b && j == i && isfile(D.mh_chain_file(st, b)) && (saved[:chain] = read(D.mh_chain_file(st, b)))
            false
        end
        @test sample(o3(1500); interrupt = keep) == full3
        write(D.mh_history_file(st), saved[:history])
        if haskey(saved, :chain)
            write(D.mh_chain_file(st, b), saved[:chain])
        else
            rm(D.mh_chain_file(st, b))
        end
        @test !D.deserialize(D.mh_history_file(st)).completed
        @test count(c -> isfile(D.mh_chain_file(st, c)) && size(D.deserialize(D.mh_chain_file(st, c)).draws, 1) == 1500, 1:3) == 2
        @test sample(o3(1500); recover = true) == full3
        @test D.deserialize(D.mh_history_file(st)).completed
    end
end

@testset "Kalman filter options through the estimation command" begin
    # kalman_algo = 2, and kalman_algo = 1 without the univariate fallback, at the mode of the mode
    # file (mode_compute = 0, no MCMC): the log likelihood of ../likelihood_filters (MATLAB's
    # dsge_likelihood with these options; for kalman_algo = 1 its fixture `ka1` has the default
    # fallback, which doesn't act at this point: no singularity, as `ka0` equals `ka0_nouni` there)
    lf = Dict{String, Vector{Float64}}()
    for l in eachline(joinpath(MO_DIR, "..", "likelihood_filters", "fixtures_values.csv"))
        startswith(l, "fs_lf,") || continue
        f = split(l, ',')
        lf[f[2] * "|" * f[3]] = [mo_num(x) for x in f[4:end]]
    end
    θ = lf["point|mode"][iperm]
    for (opts, key, algo, uni, li) in (("kalman_algo=2", "ka2/mode", 2, true, 1),
                                       ("kalman_algo=1, use_univariate_filters_if_singularity_is_detected=0", "ka1/mode", 1, false, 1),
                                       ("diffuse_filter", "li3_ka0/mode", 0, true, 3))
        write(joinpath(tmp, "mo_kalman.mod"), mo_full_filter("""
              @#include "fs2000_common.inc"
              estimation(datafile='fs2000_data.csv', nobs=192, plot_priors=0, nograph, nodiagnostic, mode_compute=0, mode_file=fs2000_rho005_mode, mh_replic=0, $opts);
              """))
        ctx = cd(() -> dynare(joinpath(tmp, "mo_kalman.mod"), "stoponerror"), tmp)
        lo = ctx.work.likelihood
        @test (lo.kalman_algo, lo.use_univariate_filters_if_singularity_is_detected, lo.lik_init) == (algo, uni, li)
        cobs = D.get_transposed_data!(ctx, joinpath(tmp, "fs2000_data.csv"), D.EstimationOptions().data, varobs,
                                      D.Undated(typemin(Int)), D.Undated(typemin(Int)), 192)
        ll = D.DSGELogPosteriorDensity(ctx, cobs, varobs)(θ) - D.logpriordensity(θ, ctx.work.estimated_parameters)
        m = only(lf["loglik|$key"])
        @test mo_gap(ll, m) <= MO_TOL
        @printf("  %-70s log likelihood %.10f (MATLAB %.10f), gap %.1e\n", opts, ll, m, mo_gap(ll, m))
    end
    # the diffuse filter with an MCMC (no smoother option: as MATLAB's dynare_estimation_1.m, the
    # classical smoother, here the diffuse one, runs at the posterior mean after the MCMC); not a
    # parity check
    write(joinpath(tmp, "mo_kalman.mod"), """
          @#include "fs2000_common.inc"
          estimation(datafile='fs2000_data.csv', nobs=192, plot_priors=0, nograph, nodiagnostic, mode_compute=0, mode_file=fs2000_rho005_mode, mh_replic=100, mh_nblocks=1, diffuse_filter, bayesian_irf, irf=4, sub_draws=20);
          """)
    D.Random.seed!(3)
    ctx = cd(() -> dynare(joinpath(tmp, "mo_kalman.mod"), "stoponerror"), tmp)
    est = ctx.results.model_results[1].estimation
    @test ctx.work.likelihood.lik_init == 3
    @test size(est.mh_chains.draws) == (100, npar, 1) && all(isfinite, est.mh_chains.logpost)
    @test est.smoother !== nothing && est.smoother_info.kalman_algo == 3 &&
          all(isfinite, ctx.work.estimated_parameters.posterior_mean)
    @test size(D.posterior_irf_results(ctx).irf.mean) == (4, ctx.models[1].original_endogenous_nbr, 2)
    # the smoother with the diffuse filter runs since 2026-12-21 (parity: ../estimation_options3)
    write(joinpath(tmp, "mo_kalman.mod"), """
          @#include "fs2000_common.inc"
          estimation(datafile='fs2000_data.csv', nobs=192, plot_priors=0, nograph, nodiagnostic, mode_compute=0, mode_file=fs2000_rho005_mode, mh_replic=0, diffuse_filter, smoother);
          """)
    ctx = cd(() -> dynare(joinpath(tmp, "mo_kalman.mod"), "stoponerror"), tmp)
    @test ctx.results.model_results[1].estimation.smoother_info.kalman_algo == 3
    # after an MCMC it still raises an error, before the mode search
    write(joinpath(tmp, "mo_kalman.mod"), """
          @#include "fs2000_common.inc"
          estimation(datafile='fs2000_data.csv', nobs=192, plot_priors=0, nograph, nodiagnostic, mode_compute=0, mode_file=fs2000_rho005_mode, mh_replic=10, diffuse_filter, smoother);
          """)
    err = try
        cd(() -> dynare(joinpath(tmp, "mo_kalman.mod"), "stoponerror"), tmp)
        nothing
    catch e
        sprint(showerror, e)
    end
    @test err !== nothing && occursin("the smoother after an MCMC", err) && occursin("with the diffuse filter", err)
end

@testset "the estimation command: options of the .mod files" begin
    # mh_tune_jscale with Dynare.jl's random numbers (MATLAB's default maxiter = 200000 and
    # stepsize = 1000, which the .mod file can't set, make the .mod files of the replay slow)
    results = context.results.model_results[1].estimation
    jscale = D.tune_mh_jscale(context, observations, varobs, results.posterior_mode, results.posterior_mode_covariance;
                              options = D.MHTuneOptions(stepsize = 100, maxiter = 600), rng = D.MHDefaultRandom(D.Xoshiro(1)),
                              display = false)
    @test 0 < jscale < 2 && jscale != 2.38 / sqrt(npar)
    # and through the estimation command (mo_tune_b.mod, MATLAB's defaults: about 6 s): the sampler
    # uses the tuned scale
    D.Random.seed!(1)
    ctx = cd(() -> dynare(joinpath(tmp, "mo_tune_b.mod"), "stoponerror"), tmp)
    est = ctx.results.model_results[1].estimation
    @test size(est.mh_chains.draws) == (20, npar, 1)
    @test 0 < est.mh_chains.jscale < 2 && est.mh_chains.jscale != 2.38 / sqrt(npar)
    # load_mh_file from MATLAB's files: 200 draws continue MATLAB's 300 (new random streams)
    mdir = joinpath(tmp, "mo_load", "metropolis")
    rm(mdir; recursive = true, force = true)
    mkpath(mdir)
    for f in readdir(joinpath(MO_DIR, "metropolis_mo_load"))
        cp(joinpath(MO_DIR, "metropolis_mo_load", f), joinpath(mdir, f); force = true)
    end
    text = read(joinpath(tmp, "mo_load.mod"), String)
    write(joinpath(tmp, "mo_load.mod"), replace(text, "mh_replic=300, mh_nblocks=2)" => "mh_replic=0, mh_nblocks=2, load_mh_file)"))
    ctx = cd(() -> dynare(joinpath(tmp, "mo_load.mod"), "stoponerror"), tmp)
    est = ctx.results.model_results[1].estimation
    m1 = mo_chains("mo_load", npar)
    @test est.mh_chains.draws == m1.draws[:, iperm, :]
    fx1 = mo_fixture("mo_load")
    @test relerr(ctx.work.estimated_parameters.posterior_mean, mo_values(fx1, "posterior_mean")[iperm]) <= 1e-10
    write(joinpath(tmp, "mo_load.mod"), replace(text, "mh_replic=300, mh_nblocks=2)" => "mh_replic=200, mh_nblocks=2, load_mh_file)"))
    ctx = cd(() -> dynare(joinpath(tmp, "mo_load.mod"), "stoponerror"), tmp)
    est = ctx.results.model_results[1].estimation
    @test size(est.mh_chains.draws) == (500, npar, 2) && est.mh_chains.draws[1:300, :, :] == m1.draws[:, iperm, :]
    @test isfile(joinpath(mdir, "mo_load_mh_history.jls"))
    # the posterior analyses through the .mod files (Dynare.jl's draws)
    for (case, nvar, irf, nshock, horizon) in (("mo_post", 5, 8, 2, 5), ("mo_post1", 14, 6, 1, 3))
        ctx = cd(() -> dynare(joinpath(tmp, "$case.mod"), "stoponerror"), tmp)
        pirf = D.posterior_irf_results(ctx)
        @test pirf isa D.PosteriorIRFResults && size(pirf.irf.mean) == (irf, nvar, nshock)
        @test pirf.variables == mo_varlist(case)
        ps = ctx.results.model_results[1].estimation.posterior_smoother
        @test ps.mean_forecast isa D.PosteriorMoments && size(ps.mean_forecast.mean, 1) == horizon
        @test size(ps.point_forecast.deciles) == (9, horizon, ctx.models[1].endogenous_nbr)
        case == "mo_post" && @test D.posterior_moments_results(ctx) isa D.PosteriorTheoreticalMomentsResults
    end
end

@testset "every run starts from seed 0: two identical runs give identical MCMC results" begin
    # Not a parity check: MATLAB's draws can't be reproduced (other generators). As MATLAB's
    # global_initialization.m, each run seeds the default generator with 0 before the statements
    # of the .mod file, so two runs of the same file give the same chains and the same posterior
    # analyses after them (random subsample of the parameter draws for bayesian_irf, shocks of the
    # point forecasts), whatever was drawn before the run. With several Julia threads the chains of
    # a run go in parallel; the serial and parallel samplers on the default generator are compared
    # below. Compared run to run only: Julia's generators differ across Julia versions.
    for (nblck, extra) in ((1, ""), (2, ", bayesian_irf, irf=4, smoother, forecast=3, sub_draws=15"))
        write(joinpath(tmp, "mo_rerun.mod"), """
              @#include "fs2000_common.inc"
              estimation(datafile='fs2000_data.csv', nobs=192, plot_priors=0, nograph, nodiagnostic, mode_compute=0, mode_file=fs2000_rho005_mode, mh_replic=40, mh_nblocks=$nblck, mh_drop=0.25$extra) gy_obs gp_obs;
              """)
        runs = map(1:2) do k
            D.Random.seed!(100 + k); randn(10)     # another state before each run
            ctx = cd(() -> dynare(joinpath(tmp, "mo_rerun.mod"), "stoponerror"), tmp)
            est = ctx.results.model_results[1].estimation
            (draws = copy(est.mh_chains.draws), logpost = copy(est.mh_chains.logpost),
             mean = copy(ctx.work.estimated_parameters.posterior_mean),
             irf = nblck > 1 ? D.posterior_irf_results(ctx).irf.mean : nothing,
             fpoint = nblck > 1 ? est.posterior_smoother.point_forecast.mean : nothing,
             streams = ctx.workspaces[:dynare_random_streams])
        end
        @test size(runs[1].draws) == (40, npar, nblck)
        @test runs[1].streams == D.DynareRandomStreams("mt19937ar", 0)
        @test runs[1].draws == runs[2].draws
        @test runs[1].logpost == runs[2].logpost
        @test runs[1].mean == runs[2].mean
        @test runs[1].irf == runs[2].irf
        @test runs[1].fpoint == runs[2].fpoint
        println("  $nblck chain(s), Julia threads $(Threads.nthreads()): two runs, identical draws and results: ",
                runs[1].draws == runs[2].draws && runs[1].irf == runs[2].irf && runs[1].fpoint == runs[2].fpoint)
    end
    # the sampler on the default generator (as in a run) gives the same draws serially and in
    # parallel, from the state set at the start of a run
    results = context.results.model_results[1].estimation
    mode, invhess = results.posterior_mode, results.posterior_mode_covariance
    sample(threaded) = (D.set_dynare_seed_args!(context, "default");
                        D.posterior_sampler!(context, observations, varobs, mode, invhess;
                                             options = D.MHOptions(replic = 30, nblck = 2), threaded = threaded, display = false);
                        copy(results.mh_chains.draws))
    serial = sample(false)
    @test sample(false) == serial
    Threads.nthreads() > 1 && @test sample(true) == serial
end
end
