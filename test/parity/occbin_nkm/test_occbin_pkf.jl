# Parity test: the OccBin piecewise Kalman filter (PKF) likelihood of the NKM model against
# MATLAB Dynare 7.2, in total (fixtures.csv) and period by period (pkf_trace.csv). Fixtures,
# tolerances and how to regenerate them: README.md here.
using Dynare
using CSV
using Test

const OCCBIN_NKM_DIR = @__DIR__
include(joinpath(OCCBIN_NKM_DIR, "..", "measured_noise.jl"))

# Prior draws of pkf_branch_scan.csv listed as ill conditioned (the measured-noise criterion,
# ../measured_noise.jl): MATLAB's own objective moves there by more than the plain tolerance allows
# when the parameters are nudged by 1e-13 relative (move measured by make_pkf_noise.m,
# pkf_branch_scan_noise.csv). The forecast-error variances are ill conditioned at these draws and
# the binding regime amplifies rounding (README.md). Measured moves (M4, MATLAB R2026a, 2026-12-22):
# draw 7 1.0e-4 (objective -805.6), draw 37 2.1e-5 (-1274.1), draw 47 2.1e-6 (-1135.6); bounds
# 10 move + 1e-9 max(1, |MATLAB|): 1.0e-3, 2.1e-4, 2.2e-5. (At 21 other finite draws 10 move also
# exceeds 1e-6, the scan's plain tolerance; they agree within it and are not listed.)
const PKF_ILL_CONDITIONED_DRAWS = [7, 37, 47]

@testset "OccBin PKF likelihood parity (MATLAB Dynare 7.2)" begin
    D = Dynare
    fx = CSV.File(joinpath(OCCBIN_NKM_DIR, "fixtures.csv"); comment = "#", stringtype = String)
    tr = CSV.File(joinpath(OCCBIN_NKM_DIR, "pkf_trace.csv"); comment = "#", stringtype = String,
                  types = Dict(:value => Float64))
    fixture(point, quantity, name = "") =
        only(r.value for r in fx
             if coalesce(r.point, "") == point && r.quantity == quantity && coalesce(r.name, "") == name)
    mktempdir() do dir
        for file in ("NKM_common.inc", "nkm_data.csv", "nkm_pkf.mod")
            cp(joinpath(OCCBIN_NKM_DIR, file), joinpath(dir, file))
        end
        # the likelihood is evaluated directly below: run the model without its estimation command
        modfile = joinpath(dir, "nkm_pkf.mod")
        write(modfile, replace(read(modfile, String), r"estimation\([^;]*\);" => ""))
        context = cd(() -> dynare(modfile, "stoponerror"), dir)
        ep = context.work.estimated_parameters
        names = D.get_parameter_names(ep)
        @test sort(names) == sort([r.name for r in fx if r.quantity == "prior_mean"])
        varobs = context.work.observed_variables
        observations = D.get_transposed_data!(context, joinpath(dir, "nkm_data.csv"), D.EstimationOptions().data,
                                              varobs, D.Undated(typemin(Int)), D.Undated(typemin(Int)), 120)
        @test size(observations) == (3, 120)
        endogenous = [first(p) for p in sort([p for p in context.symboltable if last(p).symboltype == D.Endogenous],
                                             by = p -> last(p).orderintype)]

        for point in ("prior_mean", "mode_file_point")
            @testset "$point" begin
                θ = [fixture(point, "param", n) for n in names]
                rows = [r for r in tr if coalesce(r.point, "") == point]
                @testset "log prior" begin
                    for (k, n) in enumerate(names)
                        @test D.logpdf(ep.prior[k], θ[k]) ≈ fixture(point, "logprior", n) atol = 1e-10
                    end
                    @test D.logpriordensity(θ, ep) ≈ fixture(point, "logprior_total") atol = 1e-10
                end
                loglik, trace = D.occbin_pkf_loglikelihood(θ, context, observations; trace = true)
                @testset "restricted state vector" begin
                    state = sort([r for r in tr if r.quantity == "state"], by = r -> r.row)
                    @test endogenous[trace.rv] == [r.name for r in state]
                end
                @testset "per period" begin
                    @test length(trace.lik) == maximum(coalesce(r.period, 0) for r in rows if r.quantity == "lik")
                    worst = Dict("lik" => 0.0, "a0" => 0.0, "a1" => 0.0, "P1" => 0.0)
                    regimes_ok = true
                    for t in eachindex(trace.lik)
                        at_t = [r for r in rows if coalesce(r.period, 0) == t]
                        regime = sort([r for r in at_t if r.quantity == "regime_1"], by = r -> r.col)
                        start = sort([r for r in at_t if r.quantity == "regimestart_1"], by = r -> r.col)
                        regimes_ok &= trace.regimes[t].regime[1] == [r.value == 1 for r in regime] &&
                                      trace.regimes[t].regimestart[1] == [Int(r.value) for r in start]
                        for r in at_t
                            q = r.quantity
                            d = q == "lik" ? abs(trace.lik[t] - r.value) :
                                q == "a0" ? abs(trace.a0[r.row, t] - r.value) :
                                q == "a1" ? abs(trace.a1[r.row, t] - r.value) :
                                q == "P1" ? abs(trace.P1[r.row, r.col, t] - r.value) : 0.0
                            haskey(worst, q) && (worst[q] = max(worst[q], d))
                        end
                    end
                    @test regimes_ok
                    @test worst["lik"] <= 1e-8
                    @test worst["a0"] <= 1e-8
                    @test worst["a1"] <= 1e-8
                    @test worst["P1"] <= 1e-10
                end
                @testset "total" begin
                    @test loglik ≈ fixture(point, "loglik_pkf") atol = 1e-6
                    objective = only(r.value for r in rows if r.quantity == "objective")
                    @test -(loglik + D.logpriordensity(θ, ep)) ≈ objective atol = 1e-6
                end
            end
        end

        # 200 prior draws evaluated by MATLAB (scan_pkf_branches.m), 44 of which need the
        # brute-force regime guesses and 14 of which end with an infinite objective. The objectives
        # must agree within abs 1e-6 (the tolerance of the totals), and be infinite on both sides
        # together. The draws of PKF_ILL_CONDITIONED_DRAWS are checked one by one with the
        # measured-noise criterion instead (|Julia - MATLAB| <= 10 move + 1e-9 max(1, |MATLAB|),
        # ../measured_noise.jl); each line printed for them is the audit trail.
        @testset "prior draws (pkf_branch_scan.csv)" begin
            scan = CSV.File(joinpath(OCCBIN_NKM_DIR, "pkf_branch_scan.csv"); comment = "#")
            noise = Dict(r.draw => r for r in CSV.File(joinpath(OCCBIN_NKM_DIR, "pkf_branch_scan_noise.csv"); comment = "#",
                                                         stringtype = String))
            # the noise must come from the machine of the scan (MATLAB differs in the last bits between platforms)
            @test measured_noise_machine(joinpath(OCCBIN_NKM_DIR, "pkf_branch_scan_noise.csv")) ==
                  measured_noise_machine(joinpath(OCCBIN_NKM_DIR, "pkf_branch_scan.csv")) !== nothing
            worst = 0.0
            infinite_together = true
            for r in scan
                θ = [Float64(getproperty(r, Symbol(n))) for n in names]
                objective = -(D.occbin_pkf_loglikelihood(θ, context, observations) + D.logpriordensity(θ, ep))
                if isinf(r.objective) || isinf(objective)
                    infinite_together &= isinf(r.objective) && isinf(objective)
                    continue
                end
                if r.draw in PKF_ILL_CONDITIONED_DRAWS
                    n = noise[r.draw]
                    @test n.objective == r.objective    # the noise was measured at this draw's objective
                    c = measured_noise_check("draw $(r.draw): objective", objective, r.objective, n.move)
                    @test c.listable
                    @test c.ok
                else
                    worst = max(worst, abs(objective - r.objective))
                end
            end
            @test infinite_together
            @test worst <= 1e-6
        end

        @testset "linear likelihood (OccBin off) at the same points" begin
            # make_pkf_trace.m: OccBin off and opt_lin.riccati_tol = -1 (the full Kalman filter in
            # every period); the same here, for this check only
            default_options = context.work.likelihood
            D.set_riccati_tol!(context, -1)
            ssws = D.SSWs(context, observations, varobs)
            for point in ("prior_mean", "mode_file_point")
                θ = [fixture(point, "param", n) for n in names]
                objective = only(r.value for r in tr if coalesce(r.point, "") == point && r.quantity == "objective_linear")
                @test -(D.loglikelihood(θ, context, observations, ssws) + D.logpriordensity(θ, ep)) ≈ objective atol = 1e-6
            end
            context.work.likelihood = default_options
        end
    end
end
