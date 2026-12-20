# Parity test: the OccBin PKF with measurement errors against MATLAB Dynare 7.2. Fixtures,
# tolerances and how to regenerate them: README.md here.
using Dynare
using CSV
using Dynare.Printf: @sprintf, @printf   # Printf is not a test dependency
using Test

const OCCBIN_PKF_ME_DIR = @__DIR__

@testset "OccBin PKF with measurement errors, parity (MATLAB Dynare 7.2)" begin
    D = Dynare
    fx = CSV.File(joinpath(OCCBIN_PKF_ME_DIR, "fixtures.csv"); comment = "#", stringtype = String,
                  types = Dict(:value => Float64))
    value(point, quantity, name = "") =
        only(r.value for r in fx if r.point == point && r.quantity == quantity && coalesce(r.name, "") == name)
    src = joinpath(OCCBIN_PKF_ME_DIR, "..", "occbin_nkm")
    mktempdir() do dir
        for file in ("NKM_common.inc", "nkm_data.csv")
            cp(joinpath(src, file), joinpath(dir, file))
        end
        cp(joinpath(OCCBIN_PKF_ME_DIR, "nkm_pkf_me.mod"), joinpath(dir, "nkm_pkf_me.mod"))
        context = cd(() -> dynare(joinpath(dir, "nkm_pkf_me.mod"), "stoponerror"), dir)   # mode_compute = 0
        @test any(!iszero, context.work.Sigma_m)
        ep = context.work.estimated_parameters
        names = D.get_parameter_names(ep)
        varobs = context.work.observed_variables
        observations = D.get_transposed_data!(context, joinpath(dir, "nkm_data.csv"), D.EstimationOptions().data,
                                              varobs, D.Undated(typemin(Int)), D.Undated(typemin(Int)), 120)
        θ(point) = [value(point, "param", n) for n in names]
        for point in ("prior_mean", "mode_file_point")
            loglik = D.occbin_pkf_loglikelihood(θ(point), context, observations)
            @test abs(loglik - value(point, "loglik")) <= 1e-6
            @info @sprintf("PKF with measurement errors at %s: %.10f (MATLAB %.10f)", point, loglik, value(point, "loglik"))
        end
        draws = sort(unique(r.point for r in fx if startswith(r.point, "draw_")), by = p -> parse(Int, p[6:end]))
        ill_conditioned = ("draw_7", "draw_37", "draw_47")   # see ../occbin_nkm/README.md
        failed_j = String[]
        failed_m = String[]
        gaps = Pair{String,Float64}[]
        for point in draws
            loglik = D.occbin_pkf_loglikelihood(θ(point), context, observations)
            isfinite(loglik) || push!(failed_j, point)
            value(point, "info") == 0 || push!(failed_m, point)
            if isfinite(loglik) && value(point, "info") == 0
                push!(gaps, point => abs(loglik - value(point, "loglik")))
            end
        end
        @test failed_j == failed_m
        regular = [g for (p, g) in gaps if !(p in ill_conditioned)]
        @test maximum(regular) <= 1e-6
        # the ill-conditioned draws pass the same tolerance here (stricter than the criterion)
        @test all(g <= 1e-6 for (p, g) in gaps if p in ill_conditioned)
        @info @sprintf("PKF with measurement errors at %d prior draws: both fail at %d (%s); largest gap %.2e over %d regular draws; at the ill-conditioned draws %s",
                       length(draws), length(failed_m), join(failed_m, ", "), maximum(regular), length(regular),
                       join(["$p: $(@sprintf("%.1e", g))" for (p, g) in gaps if p in ill_conditioned], ", "))
    end

    @testset "estimated measurement error" begin
        fe = CSV.File(joinpath(OCCBIN_PKF_ME_DIR, "fixtures_estimated.csv"); comment = "#", stringtype = String,
                      types = Dict(:value => Float64))
        ve(point, quantity) = only(r.value for r in fe if r.point == point && r.quantity == quantity)
        xm(point) = [r.value for r in sort([r for r in fe if r.point == point && r.quantity == "param"], by = r -> r.index)]
        mktempdir() do dir
            cp(joinpath(src, "nkm_data.csv"), joinpath(dir, "nkm_data.csv"))
            for file in ("NKM_common_me_est.inc", "nkm_pkf_me_est.mod")
                cp(joinpath(OCCBIN_PKF_ME_DIR, file), joinpath(dir, file))
            end
            context = cd(() -> dynare(joinpath(dir, "nkm_pkf_me_est.mod"), "stoponerror"), dir)   # mode_compute = 0
            ep = context.work.estimated_parameters
            varobs = context.work.observed_variables
            observations = D.get_transposed_data!(context, joinpath(dir, "nkm_data.csv"), D.EstimationOptions().data,
                                                  varobs, D.Undated(typemin(Int)), D.Undated(typemin(Int)), 120)
            perm = D.matlab_parameter_order(ep)
            iperm = invperm(perm)
            @test D.get_parameter_names(ep)[perm[1]] == "Std(yg)"
            named = ["prior_mean"; ["mode_file_point_se_$se" for se in ("0.0005", "0.002", "0.004")]]
            for point in named
                θ = xm(point)[iperm]
                @test abs(D.logpriordensity(θ, ep) - ve(point, "logprior")) <= 1e-10
                loglik = D.occbin_pkf_loglikelihood(θ, context, observations)
                @test abs(loglik - ve(point, "loglik")) <= 1e-6
            end
            draws = sort(unique(r.point for r in fe if startswith(r.point, "draw_")), by = p -> parse(Int, p[6:end]))
            ill_conditioned = ("draw_7", "draw_37", "draw_47")
            failed_j = String[]
            failed_m = String[]
            gaps = Pair{String,Float64}[]
            for point in draws
                loglik = D.occbin_pkf_loglikelihood(xm(point)[iperm], context, observations)
                isfinite(loglik) || push!(failed_j, point)
                ve(point, "info") == 0 || push!(failed_m, point)
                isfinite(loglik) && ve(point, "info") == 0 && push!(gaps, point => abs(loglik - ve(point, "loglik")))
            end
            @test failed_j == failed_m
            regular = [g for (p, g) in gaps if !(p in ill_conditioned)]
            @test maximum(regular) <= 1e-6
            @test all(g <= 1e-6 for (p, g) in gaps if p in ill_conditioned)
            @info @sprintf("PKF with an estimated measurement error at %d prior draws: both fail at %d; largest gap %.2e over %d regular draws; at the ill-conditioned draws %s",
                           length(draws), length(failed_m), maximum(regular), length(regular),
                           join(["$p: $(@sprintf("%.1e", g))" for (p, g) in gaps if p in ill_conditioned], ", "))
        end
    end
end
