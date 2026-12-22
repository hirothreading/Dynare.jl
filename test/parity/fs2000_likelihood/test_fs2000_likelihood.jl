# Parity tests against MATLAB Dynare 7.2 for fs2000 (see README.md here for fixtures,
# tolerances and how to regenerate them):
# - fs2000.mod: log likelihood, log prior and steady state at fixed parameter vectors (run
#   without its estimation command: its posterior has no mode).
# - fs2000_rho005.mod (rho ~ beta(0.129, 0.05), which has a posterior mode): the same checks,
#   plus the posterior mode.
using Dynare
using CSV
using Dynare.Printf: @printf   # Printf is not a test dependency
using Test

const FS2000_PARITY_DIR = @__DIR__

function fs2000_parity_setup(model, fixturefile; estimate = true)
    D = Dynare
    context = if estimate
        # Dynare.jl resolves datafile= against the current directory, not the .mod file's folder,
        # so run the model from its own folder (as MATLAB does).
        cd(() -> dynare(joinpath(FS2000_PARITY_DIR, model * ".mod"), "stoponerror"), FS2000_PARITY_DIR)
    else
        # the same file without its estimation command (run from a temporary folder): the model,
        # the priors and varobs are all the fixed-point checks need
        mktempdir() do tmp
            mod = read(joinpath(FS2000_PARITY_DIR, model * ".mod"), String)
            stripped = replace(mod, r"estimation\([^;]*\);" => "")
            @assert stripped != mod
            write(joinpath(tmp, model * ".mod"), stripped)
            cd(() -> dynare(joinpath(tmp, model * ".mod"), "stoponerror"), tmp)
        end
    end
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
            # loglik_default: MATLAB's default riccati_tol = 1e-6 (make_fixtures.m: evaluate_likelihood
            # with options_), Dynare.jl's default, with which both filters switch to the steady-state
            # filter (at the prior mean)
            @test context.work.likelihood.riccati_tol == 1e-6
            ll_default = D.loglikelihood(θ, context, observations, ssws)
            @test ll_default ≈ fixture(point, "loglik_default") atol = 1e-6
            # loglik_full: MATLAB run with riccati_tol = -1 (make_fixtures.m: options_full.riccati_tol =
            # -1), the full Kalman filter in every period; set the same way here
            default_options = context.work.likelihood
            D.set_riccati_tol!(context, -1)
            ll_full = D.loglikelihood(θ, context, observations, ssws)
            context.work.likelihood = default_options
            @test ll_full ≈ fixture(point, "loglik_full") atol = 1e-6
            # the change the switch makes (1.0e-6 at the prior mean), which the tolerance above can't
            # resolve: Julia's against MATLAB's
            shift_matlab = fixture(point, "loglik_default") - fixture(point, "loglik_full")
            @printf("  %-12s loglik gaps: default %.1e, full %.1e; switch shift Julia %.3e, MATLAB %.3e\n", point,
                    abs(ll_default - fixture(point, "loglik_default")), abs(ll_full - fixture(point, "loglik_full")),
                    ll_default - ll_full, shift_matlab)
            @test abs((ll_default - ll_full) - shift_matlab) <= 1e-9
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
        # without the estimation command: this posterior has no mode (rho runs to 0, where its
        # prior density is unbounded), so a mode search on it ends at an arbitrary point that
        # nothing can be compared with (MATLAB's own search stops at rho ≈ 4e-48, newrat_end).
        # Agreed with the user on 2026-12-21; the mode is tested on fs2000_rho005 below
        s = fs2000_parity_setup("fs2000", "fixtures.csv"; estimate = false)
        fs2000_fixed_point_tests(s, ("prior_mean", "calibration", "newrat_end"))
    end

    @testset "fs2000_rho005" begin
        D = Dynare
        s = fs2000_parity_setup("fs2000_rho005", "fixtures_fs2000_rho005.csv")
        (; context, fixture, names, varobs, observations) = s
        @testset "fixed parameters" begin
            fs2000_fixed_point_tests(s, ("prior_mean", "calibration", "mode"))
        end
        mode_matlab = [fixture("mode", "param", n) for n in names]
        sd_matlab = [fixture("mode", "mode_std", n) for n in names]
        log_posterior_matlab = fixture("mode", "log_posterior_kernel")

        @testset "posterior mode from the estimation command" begin
            # The estimation command in the .mod file ran posterior_mode! with its default,
            # which maximizes the posterior kernel in the original parameters, as MATLAB's
            # mode_compute does. Both start from the prior mean for this model.
            mode_julia = copy(context.results.model_results[1].estimation.posterior_mode)
            @test length(mode_julia) == length(names)
            for k in eachindex(names)
                @test abs(mode_julia[k] - mode_matlab[k]) <= 0.01 * sd_matlab[k]
            end
            log_posterior = D.DSGELogPosteriorDensity(context, observations, varobs)
            @test log_posterior(mode_julia) ≈ log_posterior_matlab atol = 1e-3
        end
    end
end
