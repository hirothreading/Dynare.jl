# Parity test: the OccBin inversion filter likelihood against MATLAB Dynare 7.2. Fixtures,
# tolerances and how to regenerate them: README.md here.
using Dynare
using CSV
using Dynare.Printf: @sprintf, @printf   # Printf is not a test dependency
using Test

const OCCBIN_IVF_DIR = @__DIR__

@testset "OccBin IVF parity (MATLAB Dynare 7.2)" begin
    D = Dynare
    fx = CSV.File(joinpath(OCCBIN_IVF_DIR, "fixtures.csv"); comment = "#", stringtype = String,
                  types = Dict(:value => Float64))
    value(point, quantity, name = "") =
        only(r.value for r in fx if r.point == point && r.quantity == quantity && coalesce(r.name, "") == name)
    tr = CSV.File(joinpath(OCCBIN_IVF_DIR, "trace.csv"); comment = "#", stringtype = String)
    src = joinpath(OCCBIN_IVF_DIR, "..", "occbin_nkm")
    mktempdir() do dir
        for file in ("NKM_common.inc", "nkm_data.csv", "nkm_ivf.mod")
            cp(joinpath(src, file), joinpath(dir, file))
        end
        context = cd(() -> dynare(joinpath(dir, "nkm_ivf.mod"), "stoponerror"), dir)   # mode_compute = 0
        @test context.work.occbin.inversion_filter
        ep = context.work.estimated_parameters
        names = D.get_parameter_names(ep)
        varobs = context.work.observed_variables
        observations = D.get_transposed_data!(context, joinpath(dir, "nkm_data.csv"), D.EstimationOptions().data,
                                              varobs, D.Undated(typemin(Int)), D.Undated(typemin(Int)), 120)
        exo_names = String.(propertynames(tr)[3:end-3])
        exo_ids = [context.symboltable[n].orderintype for n in exo_names]
        θ(point) = [value(point, "param", n) for n in names]

        @testset "named points" begin
            for point in ("prior_mean", "mode_file_point", "matlab_newrat_end", "julia_newrat_end")
                loglik, t = D.occbin_ivf_loglikelihood(θ(point), context, observations; trace = true)
                @test t.error_code == 0
                @test abs(loglik - value(point, "loglik")) <= 1e-6
                rows = sort([r for r in tr if r.point == point], by = r -> r.period)
                shocks_m = reduce(hcat, [[Float64(getproperty(r, Symbol(n))) for n in exo_names] for r in rows])
                # Julia's shocks are those with a nonzero variance, in declaration order (here all)
                err_index = findall(!iszero, D.diag(context.models[1].Sigma_e))
                @test err_index == sort(exo_ids)
                shocks_j = t.shocks[[findfirst(==(id), err_index) for id in exo_ids], :]
                shock_gap = maximum(abs.(shocks_j .- shocks_m))
                @test shock_gap <= 1e-6
                regimes_j = [(Int(r.regime[1][1]), length(r.regime[1]), r.regimestart[1][end]) for r in t.regimes]
                regimes_m = [(r.binding, r.n_segments, r.last_start) for r in rows]
                @test regimes_j == regimes_m
                @info @sprintf("IVF %s: log likelihood %.10f (MATLAB %.10f); shocks gap %.2e; binding in %d periods",
                               point, loglik, value(point, "loglik"), shock_gap, count(r -> r[1] == 1, regimes_j))
            end
        end

        @testset "prior draws" begin
            draws = sort(unique(r.point for r in fx if startswith(r.point, "draw_")), by = p -> parse(Int, p[6:end]))
            codes_j = Int[]
            codes_m = Int[]
            gaps = Float64[]
            for point in draws
                loglik, t = D.occbin_ivf_loglikelihood(θ(point), context, observations; trace = true)
                push!(codes_j, t.error_code)
                push!(codes_m, Int(value(point, "info")))
                if t.error_code == 0 && codes_m[end] == 0
                    push!(gaps, abs(loglik - value(point, "loglik")))
                end
            end
            mismatch = findall(codes_j .!= codes_m)
            @info @sprintf("IVF at %d prior draws: MATLAB fails at %d (codes %s), Dynare.jl at %d; codes differ at %d draws (%s); largest log likelihood gap %.2e over %d draws",
                           length(draws), count(!=(0), codes_m), join(unique(filter(!=(0), codes_m)), ", "),
                           count(!=(0), codes_j), length(mismatch),
                           join(["$(draws[k]): $(codes_j[k]) vs $(codes_m[k])" for k in mismatch], "; "),
                           maximum(gaps), length(gaps))
            @test isempty(mismatch)
            @test maximum(gaps) <= 1e-6
        end

        @testset "missing observations" begin
            fm = CSV.File(joinpath(OCCBIN_IVF_DIR, "fixtures_missing.csv"); comment = "#", stringtype = String,
                          types = Dict(:value => Float64))
            vm(point, quantity, name = "") =
                only(r.value for r in fm if r.point == point && r.quantity == quantity && coalesce(r.name, "") == name)
            cp(joinpath(OCCBIN_IVF_DIR, "nkm_data_missing_ivf.csv"), joinpath(dir, "nkm_data_missing_ivf.csv"))
            obs_m = D.get_transposed_data!(context, joinpath(dir, "nkm_data_missing_ivf.csv"), D.EstimationOptions().data,
                                           varobs, D.Undated(typemin(Int)), D.Undated(typemin(Int)), 120)
            @test count(ismissing, obs_m) == 7
            for point in ("prior_mean", "mode_file_point")
                loglik = D.occbin_ivf_loglikelihood([vm(point, "param", n) for n in names], context, obs_m)
                @test abs(loglik - vm(point, "loglik")) <= 1e-6
            end
            draws = sort(unique(r.point for r in fm if startswith(r.point, "draw_")), by = p -> parse(Int, p[6:end]))
            codes_j = Int[]
            codes_m = Int[]
            gaps = Float64[]
            for point in draws
                loglik, t = D.occbin_ivf_loglikelihood([vm(point, "param", n) for n in names], context, obs_m; trace = true)
                push!(codes_j, t.error_code)
                push!(codes_m, Int(vm(point, "info")))
                t.error_code == 0 && codes_m[end] == 0 && push!(gaps, abs(loglik - vm(point, "loglik")))
            end
            @test codes_j == codes_m
            @test maximum(gaps) <= 1e-6
            @info @sprintf("IVF with missing observations at %d prior draws: MATLAB fails at %d, Dynare.jl at %d, codes differ at %d; largest log likelihood gap %.2e over %d draws",
                           length(draws), count(!=(0), codes_m), count(!=(0), codes_j), count(codes_j .!= codes_m),
                           maximum(gaps), length(gaps))
            # a period without any observation: an error, as in MATLAB
            cp(joinpath(OCCBIN_IVF_DIR, "..", "occbin_pkf_missing", "nkm_data_missing.csv"), joinpath(dir, "nkm_data_missing.csv"))
            obs_80 = D.get_transposed_data!(context, joinpath(dir, "nkm_data_missing.csv"), D.EstimationOptions().data,
                                            varobs, D.Undated(typemin(Int)), D.Undated(typemin(Int)), 120)
            @test_throws D.OccbinUnsupportedError D.occbin_ivf_loglikelihood(θ("prior_mean"), context, obs_80)
            # back to the complete data for the next testset
            D.get_transposed_data!(context, joinpath(dir, "nkm_data.csv"), D.EstimationOptions().data,
                                   varobs, D.Undated(typemin(Int)), D.Undated(typemin(Int)), 120)
        end

        @testset "the estimation posterior uses the IVF" begin
            problem = D.DSGELogPosteriorDensity(context, observations, varobs)
            point = "mode_file_point"
            @test problem(θ(point)) ≈ -value(point, "objective") atol = 1e-6
            # newrat's objective: MATLAB's IVF_posterior returns no per-period contributions, and
            # 304 with the penalty info(4) = 1000 where the shocks aren't found
            f = D.newrat_objective(context, observations, varobs)
            fval, info1, info4, dlik = f(θ(point))
            @test fval ≈ value(point, "objective") atol = 1e-6
            @test info1 == 0 && isempty(dlik)
            failing = first(sort([r.point for r in fx if startswith(r.point, "draw_") && r.quantity == "info" && r.value == 304],
                                 by = p -> parse(Int, p[6:end])))
            fval, info1, info4, dlik = f(θ(failing))
            @test (fval, info1, info4) == (Inf, 304, 1000.0)
        end
    end
end
