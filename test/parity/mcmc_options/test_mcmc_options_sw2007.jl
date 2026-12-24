# Parity test of the MCMC options of the estimation command against MATLAB Dynare 7.2 on Smets and
# Wouters (2007): mh_tune_jscale, load_mh_file, mh_recover, bayesian_irf, moments_varendo, forecast
# after an MCMC, sub_draws. The cases of test_mcmc_options.jl (fs2000) on the 36 parameters of SW2007,
# with short chains. Fixtures (sw_*), the replay of MATLAB's random numbers and the tolerances (those
# of the fs2000 cases): README.md here, section "Smets and Wouters (2007)".
using Dynare
using LinearAlgebra
using Dynare.Printf: @sprintf, @printf
using Test

const MOSW_DIR = @__DIR__
const MOSW_TOL = 1e-9        # |Julia - MATLAB| <= MOSW_TOL * max(1, |MATLAB|) for deterministic objects

mosw_num(s) = s == "NaN" ? NaN : s == "Inf" ? Inf : s == "-Inf" ? -Inf : parse(Float64, s)

# <case>.csv (rows 'quantity,values...'; 'names', 'varlist': strings; 'array,<name>,<offset>,<rows>,<cols>':
# an array of <case>.f64, float64 little endian, column-major)
function mosw_fixture(case)
    raw = read(joinpath(MOSW_DIR, "$case.f64"))
    v = ltoh.(collect(reinterpret(Float64, raw)))
    scalars = Dict{String, Vector{Float64}}()
    text = Dict{String, Vector{String}}()
    arrays = Dict{String, Matrix{Float64}}()
    for l in eachline(joinpath(MOSW_DIR, "$case.csv"))
        startswith(l, "#") && continue
        f = split(l, ',')
        if f[1] == "array"
            off, r, c = parse.(Int, f[end-2:end])
            name = join(f[2:end-3], ',')
            arrays[name] = reshape(v[off+1:off+r*c], r, c)
        elseif f[1] in ("names", "varlist")
            text[f[1]] = String.(f[2:end])
        else
            scalars[f[1]] = mosw_num.(f[2:end])
        end
    end
    return (scalars = scalars, text = text, arrays = arrays)
end
mosw_scalar(fx, q) = only(fx.scalars[q])
mosw_vector(fx, q) = vec(fx.arrays[q])
# the draws MATLAB stored (chain_<b>: x2 and logpo2 from row chain_first_row on; the earlier rows,
# of earlier sessions, from the chains `previous`) -> MHChains (MATLAB's order of the parameters)
function mosw_chains(fx, npar; previous = nothing)
    nblck = Int(mosw_scalar(fx, "nblck"))
    replic = Int(mosw_scalar(fx, "replic"))
    first_row = Int(mosw_scalar(fx, "chain_first_row"))
    draws = zeros(replic, npar, nblck)
    logpost = zeros(replic, nblck)
    if first_row > 1
        draws[1:first_row-1, :, :] = previous.draws
        logpost[1:first_row-1, :] = previous.logpost
    end
    for b in 1:nblck
        c = fx.arrays["chain_$b"]
        size(c, 1) == replic - first_row + 1 || error("chain_$b: unexpected size")
        draws[first_row:end, :, b] = c[:, 1:npar]
        logpost[first_row:end, b] = c[:, npar+1]
    end
    return Dynare.MHChains(draws, logpost, zeros(nblck, npar), zeros(nblck), zeros(Int, nblck), NaN)
end
# the posterior objects of oo_ ('oo:<path>' arrays)
mosw_oo(fx) = Dict(k[4:end] => a for (k, a) in fx.arrays if startswith(k, "oo:"))

mosw_gap(j, m) = (isnan(j) && isnan(m)) || j == m ? 0.0 : abs(j - m) / max(1.0, abs(m))
mosw_gap(j::AbstractArray, m::AbstractArray) = size(j) == size(m) ? maximum(mosw_gap.(j, m); init = 0.0) : Inf
mosw_relerr(a, b) = maximum(abs.(a .- b)) / max(maximum(abs.(b)), floatmin())
# relative to the largest MATLAB value, NaN where MATLAB has NaN (too few draws for an HPD interval)
function mosw_relerr_nan(a, b)
    size(a) == size(b) || return Inf
    all(isnan.(a) .== isnan.(b)) || return Inf
    k = .!isnan.(b)
    any(k) || return 0.0
    return maximum(abs.(a[k] .- b[k])) / max(maximum(abs.(b[k])), floatmin())
end

function mosw_options(fx)
    return Dynare.MHOptions(replic = Int(mosw_scalar(fx, "replic")), nblck = Int(mosw_scalar(fx, "nblck")),
                            jscale = mosw_scalar(fx, "mh_jscale"), init_scale_factor = mosw_scalar(fx, "mh_init_scale_factor"),
                            drop = mosw_scalar(fx, "mh_drop"), conf_sig = mosw_scalar(fx, "mh_conf_sig"),
                            max_number_of_bytes = mosw_scalar(fx, "MaxNumberOfBytes"),
                            harmonic_mean_tolerance = mosw_scalar(fx, "harmonic_mean_tolerance"))
end

# the posterior statistics of the draws `chains` against MATLAB's (posterior_statistics: mean, median,
# variance, HPD bounds, deciles; log marginal density)
function mosw_check_statistics(fx, chains, options; label = "")
    stats = Dynare.mh_posterior_statistics(chains, options)
    S = fx.arrays["posterior_statistics"]
    gaps = [mosw_relerr_nan(stats.mean, S[:, 1]), mosw_relerr_nan(stats.median, S[:, 2]),
            mosw_relerr_nan(stats.var, S[:, 3]), mosw_relerr_nan(stats.hpd_lb, S[:, 4]),
            mosw_relerr_nan(stats.hpd_ub, S[:, 5]), mosw_relerr_nan(stats.deciles, S[:, 6:14])]
    @test all(gaps .<= 1e-10)
    m = mosw_scalar(fx, "log_marginal_density_mhm")
    @test isfinite(m) ? abs(stats.log_marginal_density_mhm - m) <= 1e-8 : isequal(stats.log_marginal_density_mhm, m)
    @printf("  %-12s posterior statistics: largest relative gap %.1e; log marginal density %.6f (MATLAB %.6f)\n",
            label, maximum(gaps), stats.log_marginal_density_mhm, m)
    return stats
end

# context.work.likelihood with another riccati_tol (LikelihoodOptions is immutable)
function mosw_set_riccati_tol!(context, tol)
    lo = context.work.likelihood
    context.work.likelihood = Dynare.LikelihoodOptions(; (f => getfield(lo, f) for f in fieldnames(typeof(lo)))..., riccati_tol = tol)
    return context
end

# the setting of every case: SW2007 (default set-up) at the mode of ../mode_file/sw_newrat_mode.mat
# (no MCMC: mh_replic = 0)
function mosw_setup(tmp)
    for (dir, file) in (("sw2007", "sw2007_common.inc"), ("sw2007", "usmodel_data.csv"), ("mode_file", "sw_newrat_mode.mat"))
        cp(joinpath(MOSW_DIR, "..", dir, file), joinpath(tmp, file); force = true)
    end
    for f in readdir(MOSW_DIR)
        startswith(f, "sw_") && endswith(f, ".mod") && cp(joinpath(MOSW_DIR, f), joinpath(tmp, f); force = true)
    end
    write(joinpath(tmp, "sw_base.mod"), """
          @#include "sw2007_common.inc"
          estimation(datafile='usmodel_data.csv', first_obs=1, plot_priors=0, nograph, nodiagnostic, mode_compute=0, mode_file=sw_newrat_mode, mh_replic=0);
          """)
    context = cd(() -> dynare(joinpath(tmp, "sw_base.mod"), "stoponerror"), tmp)
    # MATLAB's runs use its default riccati_tol = 1e-6 (the steady-state Kalman filter once the
    # gain has converged); set here explicitly, so that the replays hold whatever Dynare.jl's
    # default is. Every log posterior below is built from this context after this line.
    mosw_set_riccati_tol!(context, 1e-6)
    varobs = context.work.observed_variables
    observations = Dynare.get_transposed_data!(context, joinpath(tmp, "usmodel_data.csv"), Dynare.EstimationOptions().data,
                                               varobs, Dynare.Undated(typemin(Int)), Dynare.Undated(typemin(Int)), 230)
    return context, varobs, observations
end

@testset "MCMC options, Smets and Wouters (2007) (MATLAB Dynare 7.2)" begin
D = Dynare
tmp = mktempdir()
context, varobs, observations = mosw_setup(tmp)
ep = context.work.estimated_parameters
npar = length(ep)
@test npar == 36
s = D.mh_setup(context, observations, varobs)
perm, iperm = s.perm, s.iperm
logpost = s.logpost
println("MCMC options, Smets and Wouters (2007): parity with MATLAB Dynare 7.2 (tolerance $MOSW_TOL; draws 1e-10 relative)")

@testset "mh_tune_jscale: replay of MATLAB's random numbers" begin
    for case in ("sw_tune_a", "sw_tune_b")
        fx = mosw_fixture(case)
        options = mosw_options(fx)
        @test fx.text["names"] == D.matlab_parameter_name.(D.get_parameter_names(ep))[perm]
        @test mosw_vector(fx, "lb") == s.lb && mosw_vector(fx, "ub") == s.ub
        @test mosw_scalar(fx, "riccati_tol") == context.work.likelihood.riccati_tol
        tune = D.MHTuneOptions(target = mosw_scalar(fx, "tune_target"), guess = mosw_scalar(fx, "tune_guess"),
                               maxiter = Int(mosw_scalar(fx, "tune_maxiter")), rho = mosw_scalar(fx, "tune_rho"),
                               stepsize = Int(mosw_scalar(fx, "tune_stepsize")), c1 = mosw_scalar(fx, "tune_c1"),
                               c2 = mosw_scalar(fx, "tune_c2"), c3 = Int(mosw_scalar(fx, "tune_c3")))
        normals = permutedims(fx.arrays["normals"])
        tune_rows = fx.arrays["tune"]
        iter_rows = fx.arrays["iterations"]
        uniforms = filter(!isnan, vcat(tune_rows[:, 2], iter_rows[:, 2]))
        rng = D.MHReplayRandom(normals, uniforms)
        start = mosw_vector(fx, "start")
        invhess = fx.arrays["invhess"]
        trace = Tuple{Float64, Float64}[]
        steps = NTuple{5, Float64}[]
        scale = D.calibrate_mh_scale_parameter(logpost, invhess, start, s.lb, s.ub, tune, rng; trace = trace, steps = steps)
        m = mosw_scalar(fx, "mh_jscale")
        @test mosw_gap(scale, m) <= 1e-12
        @test length(trace) == size(tune_rows, 1)
        lp_m = tune_rows[:, 1]
        lp_j = first.(trace)
        @test isinf.(lp_j) == isinf.(lp_m)
        fin = isfinite.(lp_m)
        lp_gap = maximum(abs.(lp_j[fin] .- lp_m[fin]); init = 0.0)
        @test lp_gap <= 1e-6
        step_m = fx.arrays["tune_steps"]
        step_j = reduce(vcat, [collect(x)' for x in steps])
        @test size(step_j) == size(step_m)
        @test mosw_gap(step_j, step_m) <= 1e-12
        # the sampler after the tuning, with the tuned scale (the rest of MATLAB's random numbers)
        o2 = D.MHOptions(replic = options.replic, nblck = options.nblck, jscale = scale, init_scale_factor = options.init_scale_factor,
                         drop = options.drop, conf_sig = options.conf_sig)
        chains = D.rwmh_sampler(logpost, start, invhess, s.lb, s.ub; proposal_bounds = s.proposal_bounds, options = o2, rng = rng)
        @test rng.inormal == size(normals, 2) && rng.iuniform == length(uniforms)
        mchains = mosw_chains(fx, npar)
        draw_gap = mosw_relerr(chains.draws, mchains.draws)
        @test draw_gap <= 1e-10
        @test chains.accepted ./ options.replic == fx.scalars["acceptance_ratio"]
        @printf("  %-12s %d tuning draws, %d updates, scale %.6g (MATLAB %.6g); log posterior gap %.1e; chains: relative gap %.1e\n",
                case, length(trace), length(steps), scale, m, lp_gap, draw_gap)
        mosw_check_statistics(fx, mchains, options; label = case)
    end
end

@testset "load_mh_file: MATLAB's files continued with MATLAB's random numbers" begin
    mdir = joinpath(tmp, "sw_load", "metropolis")
    mkpath(mdir)
    for f in readdir(joinpath(MOSW_DIR, "metropolis_sw_load"))
        cp(joinpath(MOSW_DIR, "metropolis_sw_load", f), joinpath(mdir, f); force = true)
    end
    storage = D.MHStorage(mdir, "sw_load")
    fx1 = mosw_fixture("sw_load")
    fx2 = mosw_fixture("sw_load_2")
    # mh_replic = 0: the draws of session 1 (read from MATLAB's .mat files; the fixture's copy of
    # them was written by the MATLAB script) and their statistics
    state0 = D.mh_load_state(storage, npar, 0, 2; display = false)
    chains0 = D.mh_run_chains(state0, fill(logpost, 2), fill(nothing, 2), s.proposal_bounds...)
    m1 = mosw_chains(fx1, npar)
    @test chains0.draws == m1.draws && chains0.logpost == m1.logpost
    @test chains0.accepted ./ chains0.session_replic ≈ fx1.scalars["acceptance_ratio"] rtol = 1e-15
    mosw_check_statistics(fx1, chains0, mosw_options(fx1); label = "sw_load")
    # session 2: 40 more draws per chain
    state = D.mh_load_state(storage, npar, 40, 2; display = false)
    @test state.record.sessions == [60, 40] && state.remaining == [40, 40]
    # MATLAB's proposal: chol of the inverse Hessian of the mode file (posterior_sampler_initialization.m)
    @test mosw_relerr(state.record.proposal_chol, Matrix(cholesky(Symmetric(fx1.arrays["invhess"], :U)).U)) <= 1e-12
    # and as MATLAB's history file has it (record.ProposalCovariance, read by the MATLAB script)
    @test mosw_relerr(state.record.proposal_chol, fx2.arrays["proposal_chol"]) <= 1e-12
    @test state.record.jscale == mosw_scalar(fx2, "mh_jscale")
    normals = permutedims(fx2.arrays["normals"])
    iter_rows = fx2.arrays["iterations"]
    uniforms = filter(!isnan, iter_rows[:, 2])
    rng = D.MHReplayRandom(normals, uniforms)
    trace = Tuple{Float64, Float64}[]
    chains = D.mh_run_chains(state, fill(logpost, 2), fill(rng, 2), s.proposal_bounds...; trace = trace)
    @test rng.inormal == size(normals, 2) && rng.iuniform == length(uniforms)
    m2 = mosw_chains(fx2, npar; previous = m1)
    draw_gap = mosw_relerr(chains.draws, m2.draws)
    @test size(chains.draws) == (100, npar, 2) && draw_gap <= 1e-10
    @test chains.draws[1:60, :, :] == m1.draws
    lp_m = iter_rows[:, 1]
    fin = isfinite.(lp_m)
    @test isinf.(first.(trace)) == isinf.(lp_m)
    lp_gap = maximum(abs.(first.(trace)[fin] .- lp_m[fin]); init = 0.0)
    @test lp_gap <= 1e-6
    @test chains.accepted ./ chains.session_replic == fx2.scalars["acceptance_ratio"]
    @printf("  sw_load_2    continued 2 x 40 draws: relative gap %.1e, log posterior gap %.1e; acceptance %s\n", draw_gap,
            lp_gap, join(string.(chains.accepted ./ 40), ", "))
    mosw_check_statistics(fx2, m2, mosw_options(fx2); label = "sw_load_2")
    @test mosw_relerr(D.mh_posterior_statistics(chains, mosw_options(fx2)).mean, fx2.arrays["posterior_statistics"][:, 1]) <= 1e-10
end

# the posterior analyses: MATLAB's chains, MATLAB's choice of draws (replayed from its uniforms)
function mosw_uniforms(fx, call)
    S = fx.arrays["subsample"]
    u = Float64[]
    for r in eachrow(S)
        Int(r[1]) == call && append!(u, r[3:4])
    end
    k = Ref(0)
    return (() -> (k[] += 1; u[k[]])), length(u) ÷ 2, k
end
function mosw_subdraws(fx, call)
    S = fx.arrays["subdraws"]
    return S[Int.(S[:, 1]) .== call, 2:end]
end

@testset "bayesian_irf, moments_varendo, forecast: replay of MATLAB's draws" begin
    for (case, opt) in (("sw_post", (irf = 5, irf_shocks = String[], relative_irf = false, ar = 2, steps = [1, 4],
                                     ccorr = true, horizon = 4, moments = true, smoother = true)),
                        ("sw_post1", (irf = 5, irf_shocks = ["em"], relative_irf = true, ar = 5, steps = Int[],
                                      ccorr = false, horizon = 3, moments = false, smoother = false)))
        # the options of sw_post.mod and sw_post1.mod
        fx = mosw_fixture(case)
        oo = mosw_oo(fx)
        options = mosw_options(fx)
        mchains = mosw_chains(fx, npar)
        chains = D.MHChains(mchains.draws[:, iperm, :], mchains.logpost, zeros(size(mchains.draws, 3), npar),
                            zeros(size(mchains.draws, 3)), zeros(Int, size(mchains.draws, 3)), NaN)
        replic, _, nblck = size(chains.draws)
        sub = mosw_scalar(fx, "sub_draws")
        B, flag, per_chain = D.posterior_number_of_subdraws(replic, nblck, options.drop, isnan(sub) ? -1 : Int(sub),
                                                            Int(mosw_scalar(fx, "posterior_max_subsample_draws")))
        @test !flag
        variables = fx.text["varlist"]
        endo = String.(D.get_endogenous(context.symboltable))
        exo = String.(D.get_exogenous(context.symboltable))
        max_nruns = D.mh_max_nruns(npar, options)
        gaps = Dict{String, Float64}()
        gap!(k, j, m) = (gaps[k] = max(get(gaps, k, 0.0), mosw_gap(j, m)))
        call = 0
        # bayesian_irf (always a random subsample)
        call += 1
        uniform, nu, used = mosw_uniforms(fx, call)
        @test nu == B
        draws, = D.posterior_subsample(chains, options.drop, B; uniform = uniform, max_nruns = max_nruns)
        @test used[] == 2B
        @test draws == mosw_subdraws(fx, call)[:, iperm]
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
            uniform, nu, used = mosw_uniforms(fx, call)
            draws, = D.posterior_subsample(chains, options.drop, B; uniform = uniform, max_nruns = max_nruns)
            @test draws == mosw_subdraws(fx, call)[:, iperm]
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
            uniform, nu, used = mosw_uniforms(fx, call)
            draws = D.posterior_statistics_draws(chains, options.drop, B; uniform = uniform, max_nruns = max_nruns)
        end
        @test draws == fx.arrays["ppsdraws"][:, iperm]
        fcn = fx.arrays["fcnormals"]
        nxs = size(fcn, 2) ÷ opt.horizon
        ps = D.posterior_smoother(context, draws, observations, varobs; conf_sig = options.conf_sig, display = false,
                                  forecast = opt.horizon, forecast_draws = [reshape(r, nxs, opt.horizon) for r in eachrow(fcn)])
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
            @test g <= MOSW_TOL
            @printf("    %-46s gap %.1e\n", k, g)
        end
    end
end

@testset "load_mh_file and mh_recover: Dynare.jl's own files" begin
    # not parity checks with MATLAB: a run continued with load_mh_file draws what one longer run
    # draws; a run interrupted and completed with mh_recover draws what an uninterrupted run draws.
    # Short chains (the files are saved every D.MH_CHECKPOINT = 1000 draws and at the end of each
    # chain): the case of a chain interrupted after a save, with one chain of just over 1000 draws.
    results = context.results.model_results[1].estimation
    mode, invhess = results.posterior_mode, results.posterior_mode_covariance
    st = D.MHStorage(joinpath(tmp, "recover", "metropolis"), "recover")
    sample(o; kw...) = (D.Random.seed!(20261222);
                        D.posterior_sampler!(context, observations, varobs, mode, invhess; options = o, threaded = false,
                                             storage = st, display = false, kw...);
                        copy(results.mh_chains.draws))
    o(replic) = D.MHOptions(replic = replic, nblck = 2, jscale = 0.3)
    full = sample(o(60))
    @test isfile(D.mh_history_file(st)) && isfile(D.mh_chain_file(st, 2))
    # interrupted in chain 2 (chain 1 complete and saved, chain 2 not saved yet), then recovered
    @test_throws ErrorException sample(o(60); interrupt = (b, i) -> b == 2 && i == 30)
    @test !D.deserialize(D.mh_history_file(st)).completed
    @test sample(o(60); recover = true) == full
    @test D.deserialize(D.mh_history_file(st)).completed
    @test_throws ErrorException sample(o(60); recover = true)       # MATLAB: "mh_recover option not required!"
    # 35 draws, then 25 more with load_mh_file: the 60 draws of one run
    sample(o(35))
    @test sample(o(25); load = true) == full
    @test D.deserialize(D.mh_history_file(st)).sessions == [35, 25]
    # mh_replic = 0 with load_mh_file: the draws as they are
    @test sample(o(0); load = true) == full
    # one chain interrupted after its file was saved (draw 1000), then recovered
    o1 = D.MHOptions(replic = D.MH_CHECKPOINT + 3, nblck = 1, jscale = 0.3)
    full1 = sample(o1)
    @test_throws ErrorException sample(o1; interrupt = (b, i) -> i == D.MH_CHECKPOINT + 2)
    @test size(D.deserialize(D.mh_chain_file(st, 1)).draws, 1) == D.MH_CHECKPOINT
    @test sample(o1; recover = true) == full1
end

@testset "the estimation command: options of the .mod files" begin
    # not parity checks: Dynare.jl's own random numbers, through the .mod files (whose estimation
    # command sets context.work.likelihood itself: Dynare.jl's default riccati_tol there)
    results = context.results.model_results[1].estimation
    jscale = D.tune_mh_jscale(context, observations, varobs, results.posterior_mode, results.posterior_mode_covariance;
                              options = D.MHTuneOptions(stepsize = 50, maxiter = 100), rng = D.MHDefaultRandom(D.Xoshiro(1)),
                              display = false)
    @test 0 < jscale < 2 && jscale != 2.38 / sqrt(npar)
    # load_mh_file from MATLAB's files: 20 draws continue MATLAB's 60 (new random streams)
    mdir = joinpath(tmp, "sw_load", "metropolis")
    rm(mdir; recursive = true, force = true)
    mkpath(mdir)
    for f in readdir(joinpath(MOSW_DIR, "metropolis_sw_load"))
        cp(joinpath(MOSW_DIR, "metropolis_sw_load", f), joinpath(mdir, f); force = true)
    end
    text = read(joinpath(tmp, "sw_load.mod"), String)
    m1 = mosw_chains(mosw_fixture("sw_load"), npar)
    write(joinpath(tmp, "sw_load.mod"), replace(text, "mh_replic=60, mh_nblocks=2," => "mh_replic=0, mh_nblocks=2, load_mh_file,"))
    ctx = cd(() -> dynare(joinpath(tmp, "sw_load.mod"), "stoponerror"), tmp)
    est = ctx.results.model_results[1].estimation
    @test est.mh_chains.draws == m1.draws[:, iperm, :]
    @test mosw_relerr(ctx.work.estimated_parameters.posterior_mean,
                      mosw_fixture("sw_load").arrays["posterior_statistics"][iperm, 1]) <= 1e-10
    write(joinpath(tmp, "sw_load.mod"), replace(text, "mh_replic=60, mh_nblocks=2," => "mh_replic=20, mh_nblocks=2, load_mh_file,"))
    ctx = cd(() -> dynare(joinpath(tmp, "sw_load.mod"), "stoponerror"), tmp)
    est = ctx.results.model_results[1].estimation
    @test size(est.mh_chains.draws) == (80, npar, 2) && est.mh_chains.draws[1:60, :, :] == m1.draws[:, iperm, :]
    @test isfile(joinpath(mdir, "sw_load_mh_history.jls"))
    # the posterior analyses through the .mod files (Dynare.jl's draws)
    for (case, nvar, irf, nshock, horizon) in (("sw_post", 3, 5, 7, 4), ("sw_post1", 3, 5, 1, 3))
        ctx = cd(() -> dynare(joinpath(tmp, "$case.mod"), "stoponerror"), tmp)
        pirf = D.posterior_irf_results(ctx)
        @test pirf isa D.PosteriorIRFResults && size(pirf.irf.mean) == (irf, nvar, nshock)
        @test pirf.variables == mosw_fixture(case).text["varlist"]
        ps = ctx.results.model_results[1].estimation.posterior_smoother
        @test ps.mean_forecast isa D.PosteriorMoments && size(ps.mean_forecast.mean, 1) == horizon
        @test size(ps.point_forecast.deciles) == (9, horizon, ctx.models[1].endogenous_nbr)
        case == "sw_post" && @test D.posterior_moments_results(ctx) isa D.PosteriorTheoreticalMomentsResults
    end
end
end
