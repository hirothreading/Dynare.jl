# Parity test: estimation of the NKM model with the OccBin piecewise Kalman filter against MATLAB
# Dynare 7.2 (criteria and fixtures: README.md here, "Estimation with the PKF").
using Dynare
using CSV
using Dynare.Printf: @sprintf, @printf   # Printf is not a test dependency
using Test

const OCCBIN_NKM_EST_DIR = @__DIR__

@testset "OccBin estimation parity (MATLAB Dynare 7.2)" begin
    D = Dynare
    read_fixture(file) = CSV.File(joinpath(OCCBIN_NKM_EST_DIR, file); comment = "#", stringtype = String,
                                  types = Dict(:value => Float64))
    value(fx, point, quantity, name = "") =
        only(r.value for r in fx
             if coalesce(r.point, "") == point && r.quantity == quantity && coalesce(r.name, "") == name)
    trace = read_fixture("pkf_trace.csv")
    fx_mode = read_fixture("fixtures_mode.csv")
    fx_points = read_fixture("fixtures_points.csv")
    matlab_end = only(unique(r.point for r in fx_mode if r.point != "start"))   # "mode" or "newrat_end"
    mktempdir() do dir
        for file in ("NKM_common.inc", "nkm_data.csv", "nkm_pkf_mode.mod")
            cp(joinpath(OCCBIN_NKM_EST_DIR, file), joinpath(dir, file))
        end
        # the estimation command of nkm_pkf_mode.mod runs the posterior mode search (criterion 4)
        context = cd(() -> dynare(joinpath(dir, "nkm_pkf_mode.mod"), "stoponerror"), dir)
        ep = context.work.estimated_parameters
        names = D.get_parameter_names(ep)
        varobs = context.work.observed_variables
        observations = D.get_transposed_data!(context, joinpath(dir, "nkm_data.csv"), D.EstimationOptions().data,
                                              varobs, D.Undated(typemin(Int)), D.Undated(typemin(Int)), 120)
        log_posterior = D.DSGELogPosteriorDensity(context, observations, varobs)
        parameters(fx, point) = [value(fx, point, "param", n) for n in names]
        sensitivity(fx, point) = max(abs(value(fx, point, "sensitivity_doubling")),
                                     abs(value(fx, point, "sensitivity_parameter")))

        @testset "1: the estimation posterior uses the PKF" begin
            θ = parameters(fx_mode, "start")
            matlab = -only(r.value for r in trace if coalesce(r.point, "") == "prior_mean" && r.quantity == "objective")
            @test log_posterior(θ) ≈ matlab atol = 1e-6
        end

        # criteria 2 and 3: the objective at MATLAB's and at Dynare.jl's end points
        for (fx, point) in ((fx_mode, matlab_end), (fx_points, "julia_bfgs_end"), (fx_points, "julia_newrat_end"))
            @testset "objective at $point" begin
                θ = parameters(fx, point)
                differences = (abs(log_posterior(θ) + value(fx, point, "objective")),
                               abs(D.occbin_pkf_loglikelihood(θ, context, observations) - value(fx, point, "loglik")))
                if sensitivity(fx, point) > 1e-6
                    # MATLAB's own objective is not determined to 1e-6 there (see README.md)
                    @test_broken all(differences .<= 1e-6)
                else
                    @test all(differences .<= 1e-6)
                end
            end
        end

        @testset "4: the mode search" begin
            mode_julia = context.results.model_results[1].estimation.posterior_mode
            reached = log_posterior(mode_julia)
            # The estimation command runs newrat (mode_compute = 5, MATLAB's default) since branch
            # estimation/newrat; it ends above MATLAB's newrat end point, 1693.546513 (with BFGS this was
            # @test_broken). Same algorithm, different end point: see ../newrat/README.md. The PKF
            # objective has jumps and newrat's path changes with the last bits of its values (MATLAB's
            # own runs from perturbed starts end in different places too), so the end point depends on
            # the machine and the Julia version. Since 2026-12-24 (inverse gamma hyperparameters solved
            # as MATLAB does: the start and the log prior moved in their last digits): 1695.948571 on
            # the M4 (Julia 1.12), 1696.003547 and 1695.977289 on the 2013 Mac Pro (Julia 1.13, 1.10).
            # Before: 1696.158423 on the M4, and under Julia 1.10 on the Mac Pro 1692.767581, 0.78
            # below MATLAB's end point (a @test_broken then). Later the same day the start became the declared
            # prior mean, bit for bit MATLAB's: 1695.486638 on the M4, the end point of ../newrat on NKM;
            # 1696.223537 and 1696.052176 on the Mac Pro (Julia 1.13, 1.10).
            @test reached >= value(fx_mode, matlab_end, "log_posterior") - 1e-3
            # reported, not tested: the distance between the end points, in prior standard deviations
            mode_matlab = parameters(fx_mode, matlab_end)
            distance = (mode_julia .- mode_matlab) ./ D.std.(ep.prior)
            @info @sprintf("OccBin estimation: log posterior reached %.6f (MATLAB %.6f); end points differ by %s prior sd",
                           reached, value(fx_mode, matlab_end, "log_posterior"),
                           join([@sprintf("%s %.2f", n, d) for (n, d) in zip(names, distance)], ", "))
        end
    end
end
