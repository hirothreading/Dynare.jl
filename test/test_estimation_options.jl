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
    err = try
        D.translate_estimation_options(Dict{String, Any}("endo_vars_for_moment_computations_in_estimation" => "only_observed_variables"))
        nothing
    catch e
        e
    end
    @test err isa ErrorException && err.msg == "estimation: option consider_only_observed is not supported yet"
    # defaults: MATLAB's
    o = tr(Dict{String, Any}())
    @test (o.mcmc_replic, o.mcmc_chains, o.mode_compute, o.plot_priors, o.nograph) == (20000, 2, 5, true, false)
    # unsupported options, with the manual's names in the message
    for (json, name) in (("fast_kalman_filter", "fast_kalman_filter"), ("diffuse_filter", "diffuse_filter"),
                         ("presample", "presample"), ("mode_check.status", "mode_check"),
                         ("forecasts.conf_sig", "conf_sig"), ("no_graph.posterior", "posterior_nograph"),
                         ("optim_opt", "optim"), ("TeX", "tex"), ("smoother_redux", "smoother_redux"),
                         ("mh_recover", "mh_recover"), ("kalman_algo", "kalman_algo"))
        err = try
            D.translate_estimation_options(Dict{String, Any}(json => true))
            nothing
        catch e
            e
        end
        @test err isa ErrorException && err.msg == "estimation: option $name is not supported yet"
    end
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
