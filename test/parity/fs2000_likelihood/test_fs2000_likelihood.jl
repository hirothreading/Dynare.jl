# Parity test: fs2000 log likelihood, log prior and steady state at fixed parameter vectors,
# against MATLAB Dynare 7.2. Fixtures, tolerances and how to regenerate them: README.md here.
using Dynare
using CSV
using Test

const FS2000_PARITY_DIR = @__DIR__

@testset "fs2000 likelihood parity (MATLAB Dynare 7.2)" begin
    D = Dynare
    # Dynare.jl resolves datafile= against the current directory, not the .mod file's folder,
    # so run the model from its own folder (as MATLAB does).
    context = cd(() -> dynare(joinpath(FS2000_PARITY_DIR, "fs2000.mod"), "stoponerror"), FS2000_PARITY_DIR)
    fx = CSV.File(joinpath(FS2000_PARITY_DIR, "fixtures.csv"); comment = "#", stringtype = String)
    fixture(point, quantity, name = "") =
        only(r.value for r in fx
             if coalesce(r.point, "") == point && r.quantity == quantity && coalesce(r.name, "") == name)

    ep = context.work.estimated_parameters
    # MATLAB names shock standard deviations "stderr e_a"; Dynare.jl calls them "Std(e_a)"
    names = [startswith(n, "Std(") ? "stderr " * n[5:end-1] : n for n in D.get_parameter_names(ep)]
    @test sort(names) == sort([r.name for r in fx if r.quantity == "prior_mean"])

    varobs = context.work.observed_variables
    observations = D.get_transposed_data!(context, joinpath(FS2000_PARITY_DIR, "fs2000_data.csv"),
                                          D.EstimationOptions().data, varobs,
                                          D.Undated(typemin(Int)), D.Undated(typemin(Int)), 192)
    @test size(observations) == (2, 192)
    ssws = D.SSWs(context, observations, varobs)
    endogenous = D.get_endogenous(context.symboltable)

    @testset "prior means" begin
        for (k, n) in enumerate(names)
            @test D.mean(ep.prior[k]) ≈ fixture("", "prior_mean", n) atol = 1e-12
        end
    end

    # prior_mean: where both optimizers start; calibration: the values in the .mod file;
    # newrat_end: where MATLAB's mode search stopped (rho ≈ 4e-48; see README.md)
    for point in ("prior_mean", "calibration", "newrat_end")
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
