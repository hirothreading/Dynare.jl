# Parity test: the MCMC of the estimation command (random-walk Metropolis-Hastings) and the
# posterior statistics against MATLAB Dynare 7.2. Fixtures, tolerances and how to regenerate them:
# README.md here.
using Dynare
using CSV
using LinearAlgebra
using Dynare.Printf: @sprintf, @printf   # Printf is not a test dependency
using Test

const MCMC_DIR = @__DIR__

mcmc_fixture(case) = CSV.File(joinpath(MCMC_DIR, "fixtures_$case.csv"); comment = "#", stringtype = String,
                              types = Dict(:value => Float64, :name => String))
fx_values(fx, q) = [r.value for r in sort([r for r in fx if r.quantity == q], by = r -> r.index)]
fx_scalar(fx, q) = only(fx_values(fx, q))
fx_matrix(fx, q, n) = permutedims(reshape(fx_values(fx, q), n, n))   # written row by row
has_quantity(fx, q) = any(r.quantity == q for r in fx)

function mcmc_options(fx)
    jscale = fx_values(fx, "jscale")
    @assert all(jscale .== jscale[1])
    return Dynare.MHOptions(replic = Int(fx_scalar(fx, "replic")), nblck = Int(fx_scalar(fx, "nblck")),
                            jscale = jscale[1], init_scale_factor = fx_scalar(fx, "mh_init_scale_factor"),
                            drop = fx_scalar(fx, "mh_drop"), conf_sig = fx_scalar(fx, "mh_conf_sig"),
                            max_number_of_bytes = fx_scalar(fx, "MaxNumberOfBytes"),
                            harmonic_mean_tolerance = fx_scalar(fx, "harmonic_mean_tolerance"))
end

# MATLAB's draws as an MHChains
function matlab_chains(case, npar, nblck, replic)
    tab = CSV.File(joinpath(MCMC_DIR, "chains_$case.csv"); comment = "#")
    cols = propertynames(tab)
    draws = Array{Float64}(undef, replic, npar, nblck)
    logpost = Matrix{Float64}(undef, replic, nblck)
    for r in tab
        b, t = r.block, r.iter
        for k in 1:npar
            draws[t, k, b] = getproperty(r, cols[2+k])
        end
        logpost[t, b] = r.logpost
    end
    return Dynare.MHChains(draws, logpost, zeros(nblck, npar), zeros(nblck), zeros(Int, nblck), NaN), String.(cols[3:2+npar])
end

relerr(a, b) = maximum(abs.(a .- b)) / max(maximum(abs.(b)), floatmin())

# The posterior statistics computed by Dynare.jl from MATLAB's draws, against MATLAB's
function check_statistics(fx, chains, options)
    stats = Dynare.mh_posterior_statistics(chains, options)
    @test relerr(stats.mean, fx_values(fx, "posterior_mean")) <= 1e-10
    @test relerr(stats.median, fx_values(fx, "posterior_median")) <= 1e-10
    @test relerr(stats.var, fx_values(fx, "posterior_variance")) <= 1e-10
    @test relerr(stats.hpd_lb, fx_values(fx, "posterior_hpdinf")) <= 1e-10
    @test relerr(stats.hpd_ub, fx_values(fx, "posterior_hpdsup")) <= 1e-10
    deciles = reduce(hcat, [fx_values(fx, "posterior_decile_$d") for d in 1:9])
    @test relerr(stats.deciles, deciles) <= 1e-10
    @test abs(stats.log_marginal_density_mhm - fx_scalar(fx, "log_marginal_density_mhm")) <= 1e-8
    return stats
end

# Replay: Julia's sampler with MATLAB's random numbers, start and proposal covariance, and
# Julia's own posterior (in MATLAB's parameter order)
function check_replay(case, logpost, perm, ep)
    D = Dynare
    fx = mcmc_fixture(case)
    npar = Int(fx_scalar(fx, "npar"))
    nblck = Int(fx_scalar(fx, "nblck"))
    replic = Int(fx_scalar(fx, "replic"))
    options = mcmc_options(fx)
    lb, ub = fx_values(fx, "lb"), fx_values(fx, "ub")
    @test ep.prior_lower_bound[perm] == lb
    @test ep.prior_upper_bound[perm] == ub
    start = fx_values(fx, "start")
    invhess = fx_matrix(fx, "invhess", npar)
    normals = Matrix(transpose(reduce(hcat, [collect(Float64, r) for r in CSV.File(joinpath(MCMC_DIR, "normals_$case.csv"); comment = "#")])))
    iterations = CSV.File(joinpath(MCMC_DIR, "iterations_$case.csv"); comment = "#")
    lp_matlab = [Float64(r.logpost) for r in iterations]
    u_matlab = [Float64(r.u) for r in iterations]
    uniforms = filter(!isnan, u_matlab)
    rng = D.MHReplayRandom(Matrix(transpose(normals)), uniforms)

    # Cholesky factors: MATLAB records the initial-point factor (several chains), then the
    # proposal factor
    d = Matrix(cholesky(Symmetric(invhess, :U)).U)
    sigmas = [fx_matrix(fx, "sigma_upper_chol_$k", npar) for k in 1:2 if has_quantity(fx, "sigma_upper_chol_$k")]
    expected = nblck > 1 ? [d * options.init_scale_factor * options.jscale, d * options.jscale] : [d * options.jscale]
    @test length(sigmas) == length(expected)
    for (s, e) in zip(sigmas, expected)
        @test relerr(e, s) <= 1e-12
    end

    trace = Tuple{Float64,Float64}[]
    chains = D.rwmh_sampler(logpost, start, invhess, lb, ub; options = options, rng = rng, trace = trace)
    @test rng.inormal == size(normals, 1)
    @test rng.iuniform == length(uniforms)
    lp_julia = first.(trace)
    @test length(lp_julia) == length(lp_matlab)
    n = min(length(lp_julia), length(lp_matlab))
    @test isinf.(lp_julia[1:n]) == isinf.(lp_matlab[1:n])
    finite = isfinite.(lp_matlab[1:n]) .& isfinite.(lp_julia[1:n])
    lp_gap, k_gap = findmax(abs.(lp_julia[1:n][finite] .- lp_matlab[1:n][finite]))
    k_gap = findall(finite)[k_gap]
    @test lp_gap <= 1e-6

    mchains, names = matlab_chains(case, npar, nblck, replic)
    draw_gap = relerr(chains.draws, mchains.draws)
    @test draw_gap <= 1e-10
    @test maximum(abs.(chains.logpost .- mchains.logpost)) <= 1e-6
    @test chains.accepted ./ replic == fx_values(fx, "acceptance_ratio")
    @info @sprintf("MCMC replay %s: %d proposals, %d rejected outside the bounds or at -Inf; largest log posterior gap %.3e (proposal %d, log posterior %.6f); draws relative gap %.2e; acceptance %s",
                   case, n, count(isinf, lp_matlab), lp_gap, k_gap, lp_matlab[k_gap], draw_gap,
                   join(string.(chains.accepted ./ replic), ", "))

    check_statistics(fx, mchains, options)
    return names
end

@testset "MCMC parity (MATLAB Dynare 7.2)" begin
    D = Dynare
    dir = joinpath(MCMC_DIR, "..", "fs2000_likelihood")
    # the estimation command runs newrat from the prior mean (no MCMC: mh_replic = 0)
    context = cd(() -> dynare(joinpath(dir, "fs2000_rho005.mod"), "stoponerror"), dir)
    ep = context.work.estimated_parameters
    varobs = context.work.observed_variables
    observations = D.get_transposed_data!(context, joinpath(dir, "fs2000_data.csv"), D.EstimationOptions().data,
                                          varobs, D.Undated(typemin(Int)), D.Undated(typemin(Int)), 192)
    problem = D.DSGELogPosteriorDensity(context, observations, varobs)
    perm = D.matlab_parameter_order(ep)
    iperm = invperm(perm)

    @testset "fs2000_rho005: replay" begin
        # make_fixtures.m runs both replay cases with options_.riccati_tol = -1 (the full Kalman
        # filter in every period): the same here; the default (MATLAB's 1e-6) is restored after
        default_options = context.work.likelihood
        D.set_riccati_tol!(context, -1)
        names = check_replay("fs2000_replay", x -> problem(x[iperm]), perm, ep)
        @test names == [startswith(n, "Std(") ? "stderr " * n[5:end-1] : n for n in D.get_parameter_names(ep)[perm]]
        # one chain (mh_nblocks = 1): it starts at the mode, without an initial draw
        check_replay("fs2000_one_chain", x -> problem(x[iperm]), perm, ep)
        context.work.likelihood = default_options
    end

    @testset "fs2000_rho005: statistical, MATLAB's defaults" begin
        # MATLAB's defaults, riccati_tol = 1e-6 included (make_fixtures.m sets nothing for this case)
        @test context.work.likelihood.riccati_tol == 1e-6
        fx = mcmc_fixture("fs2000_default")
        results = context.results.model_results[1].estimation
        options = D.MHOptions(replic = Int(fx_scalar(fx, "replic")))   # otherwise Dynare.jl's defaults
        expected = mcmc_options(fx)
        @test D.MHOptions(replic = options.replic, jscale = expected.jscale) == expected
        @test D.mh_jscale(options, length(ep)) ≈ expected.jscale rtol = 1e-15
        D.posterior_sampler!(context, observations, varobs, results.posterior_mode, results.posterior_mode_covariance;
                             options = options, rng = D.MHDefaultRandom(D.Xoshiro(20261220)))
        chains = results.mh_chains
        replic, npar, nblck = size(chains.draws)
        first = D.mh_first_draw(replic, options.drop)
        se2 = zeros(npar)
        for b in 1:nblck
            x = chains.draws[first:end, :, b]
            nb = div(size(x, 1), 50)
            bm = reduce(vcat, [sum(x[(k-1)*nb+1:k*nb, :], dims = 1) ./ nb for k in 1:50])
            bm .-= sum(bm, dims = 1) ./ 50
            se2 .+= vec(sum(bm .^ 2, dims = 1) ./ 49) ./ 50
        end
        se_julia = sqrt.(se2) ./ nblck
        se_matlab = fx_values(fx, "posterior_mean_se")[iperm]
        mean_matlab = fx_values(fx, "posterior_mean")[iperm]
        z = (ep.posterior_mean .- mean_matlab) ./ sqrt.(se_matlab .^ 2 .+ se_julia .^ 2)
        @info @sprintf("MCMC fs2000_rho005, 2×%d draws: posterior means differ by %s combined standard errors; acceptance %s (MATLAB %s); log marginal density %.3f (MATLAB %.3f)",
                       replic, join([@sprintf("%.2f", v) for v in z], ", "),
                       join([@sprintf("%.3f", a) for a in results.mh_statistics.acceptance_ratio], ", "),
                       join([@sprintf("%.3f", a) for a in fx_values(fx, "acceptance_ratio")], ", "),
                       results.mh_statistics.log_marginal_density_mhm, fx_scalar(fx, "log_marginal_density_mhm"))
        @test all(abs.(z) .<= 4)
        # the chains on parallel tasks, each on its own copy of the context: the same draws
        draws_serial = copy(chains.draws)
        D.posterior_sampler!(context, observations, varobs, results.posterior_mode, results.posterior_mode_covariance;
                             options = D.MHOptions(replic = 2000), rng = D.MHDefaultRandom(D.Xoshiro(20261220)), threaded = false)
        serial = copy(results.mh_chains.draws)
        D.posterior_sampler!(context, observations, varobs, results.posterior_mode, results.posterior_mode_covariance;
                             options = D.MHOptions(replic = 2000), rng = D.MHDefaultRandom(D.Xoshiro(20261220)), threaded = true)
        @test results.mh_chains.draws == serial
        @test draws_serial[1:2000, :, :] == serial
    end

    @testset "marginal density with every proposal rejected" begin
        # constant draws: a singular covariance; as MATLAB (inv gives Inf), no error and an
        # infinite estimate (seen on the Mac Pro with 50 draws and a tiny proposal)
        draws = repeat(reshape([0.3, 0.9], 1, 2, 1), 20, 1, 1)
        chains = D.MHChains(draws, fill(-1.0, 20, 1), reshape([0.3, 0.9], 1, 2), [-1.0], [0], 0.5)
        @test isinf(D.mh_marginal_density(chains, D.MHOptions(replic = 20)))
    end

    @testset "the estimation command with mh_replic, and rwmh_compute!" begin
        # not a parity check: the options reach the sampler, results are stored, and the older
        # rwmh_compute! (transformed parameters, AdvancedMH) runs (it failed with a FieldError on
        # TransformVariables 0.8)
        mktempdir() do tmp
            for file in ("fs2000_rho005.mod", "fs2000_data.csv")
                cp(joinpath(dir, file), joinpath(tmp, file))
            end
            modfile = joinpath(tmp, "fs2000_rho005.mod")
            text = read(modfile, String)
            write(modfile, replace(text, "mh_replic=0," => "mh_replic=200, mh_drop=0.25, mh_conf_sig=0.8, mh_jscale=0.5,"))
            ctx = cd(() -> dynare(modfile, "stoponerror"), tmp)
            ep2 = ctx.work.estimated_parameters
            est = ctx.results.model_results[1].estimation
            @test size(est.mh_chains.draws) == (200, length(ep2), 2)
            @test est.mh_chains.jscale == 0.5
            @test length(ep2.posterior_mean) == length(ep2)
            @test all(ep2.posterior_hpdi_lb .<= ep2.posterior_mean .<= ep2.posterior_hpdi_ub)
            @test isfinite(est.marginal_density["ModifiedHarmonicMean"])
            x, _ = D.mh_kept_draws(est.mh_chains, D.MHOptions(replic = 200, drop = 0.25))
            @test size(x, 1) == 2 * 150
            @test ep2.posterior_mean ≈ vec(sum(x, dims = 1)) ./ size(x, 1)
            # mcmc_jumping_covariance: fs2000 has inverse gamma priors with infinite variance, for
            # which MATLAB refuses prior_variance
            @test_throws ErrorException D.mcmc_jumping_covariance(nothing, ep2, "prior_variance")
            @test D.mcmc_jumping_covariance(nothing, ep2, "identity_matrix") == Matrix(1.0I, length(ep2), length(ep2))
            @test_throws ErrorException D.mcmc_jumping_covariance(nothing, ep2, "my_covariance_file")
            # as MATLAB: no MCMC with mode_compute = 0 and no mode_file
            write(modfile, replace(text, "mh_replic=0," => "mh_replic=50, mode_compute=0,"))
            ctx0 = cd(() -> dynare(modfile, "stoponerror"), tmp)
            @test ctx0.results.model_results[1].estimation.mh_chains === nothing
            chain = rwmh_compute!(context = ctx, datafile = joinpath(tmp, "fs2000_data.csv"), nobs = 192,
                                  initial_values = est.posterior_mode, covariance = est.posterior_mode_covariance,
                                  mcmc_replic = 100, mcmc_jscale = 0.1, display = false, plot_chain = false)
            @test size(chain.value.data, 1) == 100
            @test all(isfinite, chain.value.data)
        end
    end

    @testset "NKM with the OccBin PKF: replay" begin
        src = joinpath(MCMC_DIR, "..", "occbin_nkm")
        mktempdir() do tmp
            for file in ("NKM_common.inc", "nkm_data.csv", "nkm_pkf.mod")
                cp(joinpath(src, file), joinpath(tmp, file))
            end
            nkm = cd(() -> dynare(joinpath(tmp, "nkm_pkf.mod"), "stoponerror"), tmp)   # mode_compute = 0, mh_replic = 0
            nkm_ep = nkm.work.estimated_parameters
            nkm_varobs = nkm.work.observed_variables
            nkm_obs = D.get_transposed_data!(nkm, joinpath(tmp, "nkm_data.csv"), D.EstimationOptions().data,
                                             nkm_varobs, D.Undated(typemin(Int)), D.Undated(typemin(Int)), 120)
            nkm_problem = D.DSGELogPosteriorDensity(nkm, nkm_obs, nkm_varobs)
            nkm_perm = D.matlab_parameter_order(nkm_ep)
            nkm_iperm = invperm(nkm_perm)
            names = check_replay("nkm_replay", x -> nkm_problem(x[nkm_iperm]), nkm_perm, nkm_ep)
            @test names == D.get_parameter_names(nkm_ep)[nkm_perm]
            # the proposal covariance of this case: MATLAB's mcmc_jumping_covariance = prior_variance
            fx = mcmc_fixture("nkm_replay")
            prior_variance = D.mcmc_jumping_covariance(nothing, nkm_ep, "prior_variance")[nkm_perm, nkm_perm]
            @test relerr(prior_variance, fx_matrix(fx, "invhess", length(nkm_ep))) <= 1e-10
        end
    end

    @testset "the posterior density at a draw doesn't depend on the draws before (numerical steady state)" begin
        # fs2000_rho005 without its steady_state_model block: the steady state is solved
        # numerically, from initval values a little off the solution. The sampler's density
        # (mh_log_posterior) starts every steady-state computation from the steady state at the
        # start of the sampler, as MATLAB does (posterior_sampler.m passes oo_.steady_state to every
        # evaluation): a draw gets the same value whatever was evaluated before it, on any copy of
        # the context. Evaluated as it is, the density starts from the previous draw's steady
        # state, and values change in their last bits (the count is printed).
        D = Dynare
        src = joinpath(MCMC_DIR, "..", "fs2000_likelihood")
        mktempdir() do tmp
            cp(joinpath(src, "fs2000_data.csv"), joinpath(tmp, "fs2000_data.csv"))
            mod = replace(read(joinpath(src, "fs2000_rho005.mod"), String), r"estimation\([^;]*\);" => "")
            write(joinpath(tmp, "fs2000_ssm.mod"), mod)
            c0 = cd(() -> dynare(joinpath(tmp, "fs2000_ssm.mod"), "stoponerror"), tmp)
            n0 = c0.models[1].original_endogenous_nbr
            names = D.get_endogenous(c0.symboltable)[1:n0]
            ys = c0.results.model_results[1].trends.endogenous_steady_state[1:n0]
            initval = "initval;\n" * join(["$(names[i]) = $(@sprintf("%.4g", ys[i]));" for i in 1:n0], "\n") * "\nend;\n"
            numerical = replace(mod, r"steady_state_model;.*?\nend;"s => initval)
            @test !occursin("steady_state_model", numerical)
            write(joinpath(tmp, "fs2000_numss.mod"), numerical)
            context = cd(() -> dynare(joinpath(tmp, "fs2000_numss.mod"), "stoponerror"), tmp)
            @test !context.modfileinfo.has_steadystate_file
            # the numerical steady state is the block's, within the solver's tolerance (measured 4.5e-6)
            @test maximum(abs.(context.results.model_results[1].trends.endogenous_steady_state[1:n0] .- ys)) <= 1e-4
            varobs = context.work.observed_variables
            observations = D.get_transposed_data!(context, joinpath(tmp, "fs2000_data.csv"), D.EstimationOptions().data,
                                                  varobs, D.Undated(typemin(Int)), D.Undated(typemin(Int)), 192)
            ep = context.work.estimated_parameters
            perm = D.matlab_parameter_order(ep)
            iperm = invperm(perm)
            x0 = D.mean.(ep.prior)[perm]
            draws = [x0 .* (1 .+ 1e-3 .* sin.(k .* (1:length(x0)))) for k in 1:20]
            other = deepcopy(context)
            raw_other = deepcopy(context)
            start = D.mode_search_steady_state_start(context)
            logpost = D.mh_log_posterior(D.DSGELogPosteriorDensity(context, observations, varobs), context, start, iperm)
            forward = [logpost(x) for x in draws]
            @test all(isfinite, forward)
            logpost_other = D.mh_log_posterior(D.DSGELogPosteriorDensity(other, observations, varobs), other, start, iperm)
            backward = reverse([logpost_other(x) for x in reverse(draws)])
            @test isequal(backward, forward)
            # each draw on its own fresh copy
            @test all(isequal(D.mh_log_posterior(D.DSGELogPosteriorDensity(c, observations, varobs), c, start, iperm)(x), v)
                      for (x, v) in zip(draws, forward) for c in (deepcopy(raw_other),))
            # the density as it is (no reset), for the record
            raw = D.DSGELogPosteriorDensity(raw_other, observations, varobs)
            raw_values = reverse([raw(x[iperm]) for x in reverse(draws)])
            ndiff = count(k -> !isequal(raw_values[k], forward[k]), eachindex(forward))
            @info "posterior density with a numerical steady state: without the fixed start, $ndiff of $(length(draws)) draws evaluated in reverse order on another copy differ from the sampler's values; with it, none"
        end
    end
end
