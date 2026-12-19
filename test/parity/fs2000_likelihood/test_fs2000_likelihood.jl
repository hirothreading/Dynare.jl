# Parity tests against MATLAB Dynare 7.2 for fs2000 (see README.md here for fixtures,
# tolerances and how to regenerate them):
# - fs2000.mod: log likelihood, log prior and steady state at fixed parameter vectors.
# - fs2000_rho005.mod (rho ~ beta(0.129, 0.05), which has a posterior mode): the same checks,
#   plus the posterior mode.
using Dynare
using CSV
using Test

const FS2000_PARITY_DIR = @__DIR__

function fs2000_parity_setup(model, fixturefile)
    D = Dynare
    # Dynare.jl resolves datafile= against the current directory, not the .mod file's folder,
    # so run the model from its own folder (as MATLAB does).
    context = cd(() -> dynare(joinpath(FS2000_PARITY_DIR, model * ".mod"), "stoponerror"),
                 FS2000_PARITY_DIR)
    fx = CSV.File(joinpath(FS2000_PARITY_DIR, fixturefile); comment = "#", stringtype = String)
    fixture(point, quantity, name = "") =
        only(r.value for r in fx
             if coalesce(r.point, "") == point && r.quantity == quantity && coalesce(r.name, "") == name)
    ep = context.work.estimated_parameters
    # MATLAB names shock standard deviations "stderr e_a"; Dynare.jl calls them "Std(e_a)"
    names = [startswith(n, "Std(") ? "stderr " * n[5:end-1] : n for n in D.get_parameter_names(ep)]
    varobs = context.work.observed_variables
    observations = D.get_transposed_data!(context, joinpath(FS2000_PARITY_DIR, "fs2000_data.csv"),
                                          D.EstimationOptions().data, varobs,
                                          D.Undated(typemin(Int)), D.Undated(typemin(Int)), 192)
    return (; context, fx, fixture, ep, names, varobs, observations)
end

function fs2000_fixed_point_tests(s, points)
    D = Dynare
    (; context, fx, fixture, ep, names, varobs, observations) = s
    @test sort(names) == sort([r.name for r in fx if r.quantity == "prior_mean"])
    @test size(observations) == (2, 192)
    ssws = D.SSWs(context, observations, varobs)
    endogenous = D.get_endogenous(context.symboltable)
    @testset "prior means" begin
        for (k, n) in enumerate(names)
            @test D.mean(ep.prior[k]) ≈ fixture("", "prior_mean", n) atol = 1e-12
        end
    end
    for point in points
        @testset "$point" begin
            θ = [fixture(point, "param", n) for n in names]
            for (k, n) in enumerate(names)
                @test D.logpdf(ep.prior[k], θ[k]) ≈ fixture(point, "logprior", n) atol = 1e-10
            end
            @test D.logpriordensity(θ, ep) ≈ fixture(point, "logprior_total") atol = 1e-10
            # MATLAB run with riccati_tol = -1: full Kalman filter in every period, as in Dynare.jl
            @test D.loglikelihood(θ, context, observations, ssws) ≈ fixture(point, "loglik_full") atol = 1e-6
            # loglikelihood sets the parameters and computes the steady state
            steady_state = context.results.model_results[1].trends.endogenous_steady_state
            for r in fx
                (coalesce(r.point, "") == point && r.quantity == "steady_state") || continue
                @test steady_state[findfirst(==(r.name), endogenous)] ≈ r.value rtol = 1e-10
            end
        end
    end
end

@testset "fs2000 parity (MATLAB Dynare 7.2)" begin
    # prior_mean: where both optimizers start; calibration: the values in the .mod file;
    # newrat_end: where MATLAB's mode search stopped (rho ≈ 4e-48: no mode, see README.md)
    @testset "fs2000: fixed parameters" begin
        s = fs2000_parity_setup("fs2000", "fixtures.csv")
        fs2000_fixed_point_tests(s, ("prior_mean", "calibration", "newrat_end"))
    end

    @testset "fs2000_rho005" begin
        D = Dynare
        s = fs2000_parity_setup("fs2000_rho005", "fixtures_fs2000_rho005.csv")
        (; context, fixture, ep, names, varobs, observations) = s
        @testset "fixed parameters" begin
            fs2000_fixed_point_tests(s, ("prior_mean", "calibration", "mode"))
        end
        mode_matlab = [fixture("mode", "param", n) for n in names]
        sd_matlab = [fixture("mode", "mode_std", n) for n in names]
        log_posterior_matlab = fixture("mode", "log_posterior_kernel")
        # The estimation command in the .mod file ran posterior_mode! with its default,
        # transformed_parameters = true
        mode_transformed = copy(context.results.model_results[1].estimation.posterior_mode)

        @testset "posterior mode, original parameters" begin
            # transformed_parameters = false maximizes the posterior kernel itself, as MATLAB's
            # mode_compute does; started from the prior mean, as MATLAB is for this model
            _, mode_julia, _, _ = D.posterior_mode!(context, D.get_initial_value_or_mean(context = context),
                                                    observations, varobs; transformed_parameters = false)
            for k in eachindex(names)
                @test abs(mode_julia[k] - mode_matlab[k]) <= 0.01 * sd_matlab[k]
            end
            log_posterior = D.DSGELogPosteriorDensity(context, observations, varobs)
            @test log_posterior(mode_julia) ≈ log_posterior_matlab atol = 1e-3
        end

        @testset "posterior mode, default (transformed parameters)" begin
            # Broken by design for now: with transformed_parameters = true, posterior_mode!
            # maximizes TransformedLogDensity, which adds the log-Jacobian of the transformation,
            # so it finds the mode of a different function than MATLAB (largest gap 0.65 posterior
            # sd, for del). See PORTING_STATUS.md, Known discrepancies.
            @test_broken all(abs.(mode_transformed .- mode_matlab) .<= 0.01 .* sd_matlab)
        end
    end
end
