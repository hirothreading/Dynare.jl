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
        # estimation with OccBin is not ported yet: run the model without its estimation command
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

        # 200 prior draws evaluated by MATLAB (scan_pkf_branches.m). Where MATLAB needs brute-force
        # regime guesses, Dynare.jl must stop with an error (that branch is not ported) rather than
        # return a different value. Elsewhere the objectives must agree within abs 1e-6 (the
        # tolerance of the totals). At draws where MATLAB's own objective is not determined to 1e-6
        # (it moves by more when solving the initial Lyapunov equation by doubling, or when the first
        # parameter changes by 1e-12 relative; recorded in the scan), the comparison is
        # @test_broken: the filter's forecast-error variances are ill-conditioned there (condition
        # number about 4e5) and the binding regime amplifies rounding; see README.md.
        @testset "prior draws (pkf_branch_scan.csv)" begin
            scan = CSV.File(joinpath(OCCBIN_NKM_DIR, "pkf_branch_scan.csv"); comment = "#")
            sensitivity(r) = max(abs(r.sensitivity_doubling), abs(r.sensitivity_parameter))
            unsupported_ok = true
            worst = 0.0
            ill_conditioned = Tuple{Int, Float64}[]
            for r in scan
                θ = [Float64(getproperty(r, Symbol(n))) for n in names]
                if r.brute_force_guess == 1
                    message = try
                        D.occbin_pkf_loglikelihood(θ, context, observations); ""
                    catch e
                        sprint(showerror, e)
                    end
                    unsupported_ok &= occursin("brute-force regime guesses", message)
                    continue
                end
                difference = abs(-(D.occbin_pkf_loglikelihood(θ, context, observations) +
                                   D.logpriordensity(θ, ep)) - r.objective)
                if sensitivity(r) > 1e-6
                    push!(ill_conditioned, (r.draw, difference))
                else
                    worst = max(worst, difference)
                end
            end
            @test unsupported_ok
            @test worst <= 1e-6
            for (draw, difference) in ill_conditioned
                @test_broken difference <= 1e-6
            end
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
