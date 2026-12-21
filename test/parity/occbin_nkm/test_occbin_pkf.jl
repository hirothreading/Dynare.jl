# Parity test: the OccBin piecewise Kalman filter (PKF) likelihood of the NKM model against
# MATLAB Dynare 7.2, in total (fixtures.csv) and period by period (pkf_trace.csv). Fixtures,
# tolerances and how to regenerate them: README.md here.
using Dynare
using CSV
using Test

const OCCBIN_NKM_DIR = @__DIR__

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
        # together. At the draws where MATLAB's own objective is not determined to 1e-6 (it moves by
        # more when solving the initial Lyapunov equation by doubling, or when the first parameter
        # changes by 1e-12 relative: MATLAB's sensitivity, recorded in the scan; draws 7, 37 and 47)
        # the forecast-error variances are ill-conditioned and the binding regime amplifies
        # rounding (see README.md): whether Dynare.jl lands within 1e-6 there depends on rounding
        # (with the temporary terms of the generated functions, the default, all three do; without
        # them, draws 7 and 37 don't). There the difference is compared with MATLAB's own
        # sensitivity instead: at most 4 times it, the smallest round bound above the 3.3 times
        # that README.md records as the largest ratio over the scan (measured without temporary
        # terms, before this check was written).
        @testset "prior draws (pkf_branch_scan.csv)" begin
            scan = CSV.File(joinpath(OCCBIN_NKM_DIR, "pkf_branch_scan.csv"); comment = "#")
            sensitivity(r) = max(abs(r.sensitivity_doubling), abs(r.sensitivity_parameter))
            worst = 0.0
            # difference / MATLAB's sensitivity at the draws where the sensitivity exceeds 1e-6
            ill_conditioned = Float64[]
            infinite_together = true
            for r in scan
                θ = [Float64(getproperty(r, Symbol(n))) for n in names]
                objective = -(D.occbin_pkf_loglikelihood(θ, context, observations) + D.logpriordensity(θ, ep))
                if isinf(r.objective) || isinf(objective)
                    infinite_together &= isinf(r.objective) && isinf(objective)
                    continue
                end
                difference = abs(objective - r.objective)
                if sensitivity(r) > 1e-6
                    push!(ill_conditioned, difference / sensitivity(r))
                else
                    worst = max(worst, difference)
                end
            end
            @test infinite_together
            @test worst <= 1e-6
            @test length(ill_conditioned) == 3
            @test all(ill_conditioned .<= 4)
        end

        @testset "linear likelihood (OccBin off) at the same points" begin
            ssws = D.SSWs(context, observations, varobs)
            for point in ("prior_mean", "mode_file_point")
                θ = [fixture(point, "param", n) for n in names]
                objective = only(r.value for r in tr if coalesce(r.point, "") == point && r.quantity == "objective_linear")
                @test -(D.loglikelihood(θ, context, observations, ssws) + D.logpriordensity(θ, ep)) ≈ objective atol = 1e-6
            end
        end
    end
end
