# The options of the estimation command: supported ones reach EstimationOptions, any other raises
# an error naming the option as the manual does (none is silently ignored). The JSON names are
# those the preprocessor writes (checked on a .mod file using each option, 2026-12-20).
using Dynare
using Test

@testset "estimation options" begin
    D = Dynare
    tr(d) = D.EstimationOptions(; (Symbol(k) => v for (k, v) in D.translate_estimation_options(d))...)
    o = tr(Dict{String, Any}("datafile" => "data.csv", "nobs" => [192], "first_obs" => [3], "plot_priors" => 0,
                             "nograph" => true, "nodiagnostic" => true, "order" => 1, "mode_compute" => 0,
                             "mode_file" => "m", "mh_replic" => 10, "mh_nblck" => 3, "mh_jscale" => 0.3,
                             "mh_drop" => 0.4, "mh_conf_sig" => 0.8, "mh_init_scale_factor" => 1.5,
                             "MCMC_jumping_covariance" => "prior_variance"))
    @test (o.datafile, o.nobs, o.first_obs, o.plot_priors, o.nograph) == ("data.csv", 192, 3, false, true)
    @test (o.mode_compute, o.mode_file, o.mcmc_replic, o.mcmc_chains) == (0, "m", 10, 3)
    @test (o.mcmc_jscale, o.mcmc_drop, o.mcmc_conf_sig, o.mcmc_init_scale) == (0.3, 0.4, 0.8, 1.5)
    @test o.mcmc_jumping_covariance == "prior_variance"
    o = tr(Dict{String, Any}("smoother" => true, "filter_step_ahead" => [1, 2, 3], "smoothed_state_uncertainty" => true,
                             "endo_vars_for_moment_computations_in_estimation" => "all_endogenous_variables"))
    @test (o.smoother, o.filter_step_ahead, o.smoothed_state_uncertainty) == (true, [1, 2, 3], true)
    # presample, lik_init (1, 2), prefilter (0), optim (the preprocessor's string), nodisplay
    o = tr(Dict{String, Any}("presample" => 4, "lik_init" => 2, "prefilter" => 0, "nodisplay" => true,
                             "optim_opt" => "''MaxIter'',200,''TolFun'',1e-5"))
    @test (o.presample, o.lik_init, o.prefilter, o.nodisplay) == (4, 2, 0, true)
    @test tr(Dict{String, Any}("smoother_redux" => true)).smoother_redux
    @test o.optim == "''MaxIter'',200,''TolFun'',1e-5"
    @test D.read_key_value_string(o.optim) == ["MaxIter" => 200.0, "TolFun" => 1e-5]
    # ported 2026-12-21 (test/parity/estimation_options2): prefilter = 1, loglinear, logdata,
    # filtered_vars, filter_covariance, filter_decomposition, mode_check and its options
    o = tr(Dict{String, Any}("prefilter" => 1, "loglinear" => true, "logdata" => true, "filtered_vars" => true,
                             "filter_covariance" => true, "filter_decomposition" => true, "mode_check.status" => true,
                             "mode_check.neighbourhood_size" => 0.2, "mode_check.symmetric_plots" => 0,
                             "mode_check.number_of_points" => 15))
    @test (o.prefilter, o.loglinear, o.logdata, o.filtered_vars, o.filter_covariance, o.filter_decomposition) ==
          (1, true, true, true, true, true)
    @test (o.mode_check, o.mode_check_neighbourhood_size, o.mode_check_symmetric_plots, o.mode_check_number_of_points) ==
          (true, 0.2, false, 15)
    o = tr(Dict{String, Any}())
    @test (o.prefilter, o.loglinear, o.mode_check, o.mode_check_neighbourhood_size, o.mode_check_symmetric_plots,
           o.mode_check_number_of_points) == (0, false, false, 0.5, true, 20)
    # (lik_init = 3 raised this error until the diffuse filter was ported, 2026-12-21)
    # (lik_init = 4 and 5 raised it until 2026-12-24: test/parity/lik_init45)
    @test tr(Dict{String, Any}("lik_init" => 4)).lik_init == 4 && tr(Dict{String, Any}("lik_init" => 5)).lik_init == 5
    for (json, v, msg) in (("lik_init", 6, "lik_init = 6: unknown initialization of the Kalman filter (1 to 5)"),
                           ("prefilter", 2, "prefilter must be 0 or 1"),
                           ("mode_check.number_of_points", 0, "mode_check_number_of_points must be a positive integer"),
                           ("mode_check.neighbourhood_size", -1, "mode_check_neighbourhood_size must be positive"),
                           ("presample", -1, "presample must be a nonnegative integer"))
        err = try
            D.translate_estimation_options(Dict{String, Any}(json => v))
            nothing
        catch e
            e
        end
        @test err isa ErrorException && occursin(msg, err.msg)
    end
    err = try
        D.translate_estimation_options(Dict{String, Any}("endo_vars_for_moment_computations_in_estimation" => "only_observed_variables"))
        nothing
    catch e
        e
    end
    @test err isa ErrorException && err.msg == "estimation: option consider_only_observed is not supported yet"
    # MCMC convergence diagnostics (2026-12-22, test/parity/mcmc_diagnostics): nodiagnostic,
    # taper_steps, geweke_interval, raftery_lewis_diagnostics, raftery_lewis_qrs,
    # brooks_gelman_plotrows, graph_format (the JSON names of the pinned preprocessor)
    o = tr(Dict{String, Any}("nodiagnostic" => true, "convergence.geweke.taper_steps" => Any[5, 10],
                             "convergence.geweke.geweke_interval" => Any[0.1, 0.6],
                             "convergence.rafterylewis.indicator" => true,
                             "convergence.rafterylewis.qrs" => Any[0.05, 0.01, 0.9],
                             "convergence.brooksgelman.plotrows" => 4,
                             "graph_format" => Dict{String, Any}("symbol_list" => Any["pdf", "eps"])))
    @test (o.nodiagnostic, o.taper_steps, o.geweke_interval, o.raftery_lewis_diagnostics, o.raftery_lewis_qrs) ==
          (true, [5, 10], [0.1, 0.6], true, [0.05, 0.01, 0.9])
    @test (o.brooks_gelman_plotrows, o.graph_format) == (4, ["pdf", "eps"])
    @test tr(Dict{String, Any}("convergence.geweke.taper_steps" => 4)).taper_steps == [4]
    o = tr(Dict{String, Any}())
    @test (o.nodiagnostic, o.taper_steps, o.geweke_interval, o.raftery_lewis_diagnostics, o.raftery_lewis_qrs,
           o.brooks_gelman_plotrows, o.graph_format) == (false, [4, 8, 15], [0.2, 0.5], false, [0.025, 0.005, 0.95], 3, ["eps"])
    @test_throws ErrorException D.translate_estimation_options(Dict{String, Any}("convergence.geweke.taper_steps" => Any[4, 101]))
    @test_throws ErrorException D.translate_estimation_options(Dict{String, Any}("graph_format" => Dict{String, Any}("symbol_list" => Any["png"])))
    # defaults: MATLAB's
    o = tr(Dict{String, Any}())
    @test (o.mcmc_replic, o.mcmc_chains, o.mode_compute, o.plot_priors, o.nograph) == (20000, 2, 5, true, false)
    # unsupported options, with the manual's names in the message
    # (presample, optim, smoother_redux and conf_sig were in this list until they were ported,
    # 2026-12-20 and 21; mode_check and filter_decomposition until 2026-12-21)
    # (mh_recover was in this list until it was ported, 2026-12-21: test/parity/mcmc_options;
    # diffuse_filter and kalman_algo until the Kalman filter options were ported, 2026-12-21;
    # graph_format until the MCMC convergence diagnostics were ported, 2026-12-22)
    for (json, name) in (("fast_kalman_filter", "fast_kalman_filter"),
                         ("lyapunov_db", "lyapunov = doubling"),
                         ("TeX", "tex"),
                         ("load_results_after_load_mh", "load_results_after_load_mh"),
                         ("mh_posterior_mode_estimation", "mh_posterior_mode_estimation"))
        err = try
            D.translate_estimation_options(Dict{String, Any}(json => true))
            nothing
        catch e
            e
        end
        @test err isa ErrorException && err.msg == "estimation: option $name is not supported yet"
    end
    # the graph options (2026-12-22, test/parity/posterior_graphs; posterior_nograph and graph_format
    # were in the list above until then)
    o = tr(Dict{String, Any}("no_graph.posterior" => true, "graph_format" => Dict{String, Any}("symbol_list" => Any["eps", "pdf"]),
                             "estimation.moments_posterior_density.indicator" => false))
    @test (o.posterior_nograph, o.graph_format, o.posterior_kernel_density) == (true, ["eps", "pdf"], false)
    o = tr(Dict{String, Any}())
    @test (o.posterior_nograph, o.graph_format, o.posterior_kernel_density) == (false, ["eps"], true)
    err = try
        D.translate_estimation_options(Dict{String, Any}("graph_format" => Dict{String, Any}("symbol_list" => Any["png"])))
        nothing
    catch e
        e
    end
    @test err isa ErrorException && occursin("graph_format = png", err.msg)
    # ported 2026-12-21 (test/parity/mcmc_options): mh_tune_jscale, mh_tune_guess, load_mh_file,
    # mh_recover, sub_draws, posterior_max_subsample_draws, bayesian_irf, irf, relative_irf,
    # irf_shocks, irf_plot_threshold, moments_varendo, ar, conditional_variance_decomposition,
    # contemporaneous_correlation, nodecomposition (the JSON names of the pinned preprocessor)
    o = tr(Dict{String, Any}("mh_tune_jscale.status" => true, "mh_tune_jscale.target" => 0.3, "mh_tune_jscale.guess" => 0.5,
                             "load_mh_file" => true, "mh_recover" => true, "sub_draws" => 50,
                             "posterior_max_subsample_draws" => 500, "bayesian_irf" => true, "irf" => 20,
                             "relative_irf" => true, "irf_shocks" => Dict{String, Any}("symbol_list" => Any["e_a"]),
                             "impulse_responses.plot_threshold" => 1e-8, "moments_varendo" => true, "ar" => 3,
                             "conditional_variance_decomposition" => Any[1, 4], "contemporaneous_correlation" => true,
                             "nodecomposition" => true))
    @test (o.mh_tune_jscale, o.mh_tune_target, o.mh_tune_guess, o.load_mh_file, o.mh_recover) == (true, 0.3, 0.5, true, true)
    @test (o.sub_draws, o.posterior_max_subsample_draws, o.bayesian_irf, o.irf, o.relative_irf, o.irf_shocks) ==
          (50, 500, true, 20, true, ["e_a"])
    @test (o.irf_plot_threshold, o.moments_varendo, o.ar, o.conditional_variance_decomposition) == (1e-8, true, 3, [1, 4])
    @test (o.contemporaneous_correlation, o.nodecomposition) == (true, true)
    o = tr(Dict{String, Any}("mh_tune_jscale.status" => true, "conditional_variance_decomposition" => Any[1]))
    @test (o.mh_tune_jscale, o.mh_tune_target, isnan(o.mh_tune_guess), o.conditional_variance_decomposition) == (true, 0.33, true, [1])
    o = tr(Dict{String, Any}())
    @test (o.mh_tune_jscale, o.load_mh_file, o.mh_recover, o.sub_draws, o.posterior_max_subsample_draws, o.bayesian_irf,
           o.irf, o.moments_varendo, o.ar) == (false, false, false, -1, 1200, false, 40, false, 5)
    for (json, v, msg) in (("mh_tune_jscale.target", 1.5, "mh_tune_jscale must be in (0, 1)"),
                           ("mh_tune_jscale.guess", 0, "mh_tune_guess must be positive"),
                           ("sub_draws", -2, "sub_draws must be a nonnegative integer"),
                           ("posterior_max_subsample_draws", 0, "posterior_max_subsample_draws must be a positive integer"))
        err = try
            D.translate_estimation_options(Dict{String, Any}(json => v))
            nothing
        catch e
            e
        end
        @test err isa ErrorException && occursin(msg, err.msg)
    end
    # Kalman filter options (2026-12-21): lik_init = 3, kalman_algo 0-4, diffuse_filter,
    # use_univariate_filters_if_singularity_is_detected, kalman_tol, diffuse_kalman_tol
    o = tr(Dict{String, Any}("lik_init" => 3, "kalman_algo" => 4, "diffuse_filter" => true,
                             "use_univariate_filters_if_singularity_is_detected" => 0, "kalman_tol" => 1e-12,
                             "diffuse_kalman_tol" => 1e-8))
    @test (o.lik_init, o.kalman_algo, o.diffuse_filter, o.use_univariate_filters_if_singularity_is_detected,
           o.kalman_tol, o.diffuse_kalman_tol) == (3, 4, true, false, 1e-12, 1e-8)
    o = tr(Dict{String, Any}())
    @test (o.kalman_algo, o.diffuse_filter, o.use_univariate_filters_if_singularity_is_detected, o.kalman_tol,
           o.diffuse_kalman_tol) == (0, false, true, 1e-10, 1e-6)
    err = try
        D.translate_estimation_options(Dict{String, Any}("kalman_algo" => 5))
        nothing
    catch e
        e
    end
    @test err isa ErrorException && occursin("kalman_algo = 5 is not supported yet", err.msg)
    @test_throws ErrorException D.translate_estimation_options(Dict{String, Any}("order" => 2))
    @test_throws ErrorException D.translate_estimation_options(Dict{String, Any}("nobs" => [100, 192]))
    @test_throws ErrorException D.translate_estimation_options(Dict{String, Any}("mode_compute" => "my_optimizer"))
    @test_throws ErrorException D.translate_estimation_options(Dict{String, Any}("mh_init_scale" => 0.5))

    # through a .mod file
    mktempdir() do tmp
        src = joinpath(@__DIR__, "parity", "fs2000_likelihood")
        cp(joinpath(src, "fs2000_data.csv"), joinpath(tmp, "fs2000_data.csv"))
        text = read(joinpath(src, "fs2000_rho005.mod"), String)
        write(joinpath(tmp, "fs2000_opt.mod"),
              replace(text, "mh_replic=0," => "mh_replic=0, mode_compute=0, fast_kalman_filter,"))
        err = try
            cd(() -> dynare(joinpath(tmp, "fs2000_opt.mod"), "stoponerror"), tmp)
            nothing
        catch e
            e
        end
        @test err isa ErrorException && occursin("estimation: option fast_kalman_filter is not supported yet", err.msg)
    end
end
