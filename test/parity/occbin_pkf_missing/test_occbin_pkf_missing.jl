# Parity test: the OccBin PKF with missing observations against MATLAB Dynare 7.2. Fixtures,
# tolerances and how to regenerate them: README.md here.
using Dynare
using CSV
using Dynare.Printf: @sprintf, @printf   # Printf is not a test dependency
using Test

const OCCBIN_PKF_MISSING_DIR = @__DIR__

@testset "OccBin PKF with missing observations, parity (MATLAB Dynare 7.2)" begin
    D = Dynare
    fx = CSV.File(joinpath(OCCBIN_PKF_MISSING_DIR, "fixtures.csv"); comment = "#", stringtype = String,
                  types = Dict(:value => Float64))
    value(point, quantity, name = "") =
        only(r.value for r in fx if r.point == point && r.quantity == quantity && coalesce(r.name, "") == name)
    src = joinpath(OCCBIN_PKF_MISSING_DIR, "..", "occbin_nkm")
    mktempdir() do dir
        cp(joinpath(src, "NKM_common.inc"), joinpath(dir, "NKM_common.inc"))
        for file in ("nkm_pkf_missing.mod", "nkm_data_missing.csv")
            cp(joinpath(OCCBIN_PKF_MISSING_DIR, file), joinpath(dir, file))
        end
        context = cd(() -> dynare(joinpath(dir, "nkm_pkf_missing.mod"), "stoponerror"), dir)   # mode_compute = 0
        ep = context.work.estimated_parameters
        names = D.get_parameter_names(ep)
        varobs = context.work.observed_variables
        observations = D.get_transposed_data!(context, joinpath(dir, "nkm_data_missing.csv"), D.EstimationOptions().data,
                                              varobs, D.Undated(typemin(Int)), D.Undated(typemin(Int)), 120)
        @test count(ismissing, observations) == 10
        θ(point) = [value(point, "param", n) for n in names]
        for point in ("prior_mean", "mode_file_point")
            loglik = D.occbin_pkf_loglikelihood(θ(point), context, observations)
            @test abs(loglik - value(point, "loglik")) <= 1e-6
            @info @sprintf("PKF with missing observations at %s: %.10f (MATLAB %.10f)", point, loglik, value(point, "loglik"))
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
        # Broken, as measured (README.md): at draws 7 and 37, where MATLAB's own result is
        # ill-conditioned (../occbin_nkm/README.md), the gaps are 5.2e-5 and 2.0e-6
        @test_broken all(g <= 1e-6 for (p, g) in gaps if p in ill_conditioned)
        @info @sprintf("PKF with missing observations at %d prior draws: both fail at %d (%s); largest gap %.2e over %d regular draws; at the ill-conditioned draws %s",
                       length(draws), length(failed_m), join(failed_m, ", "), maximum(regular), length(regular),
                       join(["$p: $(@sprintf("%.1e", g))" for (p, g) in gaps if p in ill_conditioned], ", "))
    end
end
