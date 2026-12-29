# Parity test: the OccBin likelihoods of the NKM model (piecewise Kalman filter and inversion filter) at 100 draws from its wide
# priors, observations 36 to 51, against MATLAB Dynare 7.2. Fixtures, tolerances and the cause of the gaps: README.md here.
using Dynare
using CSV
using Test

const OCCBIN_PKF_TAILS_DIR = @__DIR__
include(joinpath(OCCBIN_PKF_TAILS_DIR, "..", "measured_noise.jl"))

@testset "OccBin likelihoods in the tails of the priors (MATLAB Dynare 7.2)" begin
    D = Dynare
    nkm = joinpath(OCCBIN_PKF_TAILS_DIR, "..", "occbin_nkm")
    fixture_rows = collect(CSV.File(joinpath(OCCBIN_PKF_TAILS_DIR, "fixtures.csv"); comment = "#", stringtype = String, types = Dict(:value => Float64)))
    values = Dict((r.filter, r.draw, r.quantity, coalesce(r.name, "")) => r.value for r in fixture_rows)
    regimes = Dict(r.draw => r for r in CSV.File(joinpath(OCCBIN_PKF_TAILS_DIR, "regimes.csv"); comment = "#", stringtype = String))
    draws = sort(unique(r.draw for r in fixture_rows))
    @test length(draws) == 100
    regime_text(r) = join(Int.(r.regime[1])) * ":" * join(r.regimestart[1], " ")

    for filter in ("pkf", "ivf")
        @testset "$filter" begin
            context, observations = mktempdir() do dir
                for file in ("NKM_common.inc", "nkm_data.csv")
                    cp(joinpath(nkm, file), joinpath(dir, file))
                end
                # the likelihood is evaluated directly below: run the model without its estimation command
                modfile = joinpath(dir, "nkm_$filter.mod")
                write(modfile, replace(read(joinpath(nkm, "nkm_$filter.mod"), String), r"estimation\([^;]*\);" => ""))
                context = cd(() -> dynare(modfile, "stoponerror"), dir)
                obs = D.get_transposed_data!(context, joinpath(dir, "nkm_data.csv"), D.EstimationOptions().data,
                                             context.work.observed_variables, D.Undated(typemin(Int)), D.Undated(typemin(Int)), 120)
                context, obs[:, 36:51]
            end
            D.set_occbin_likelihood_trap!(context, false)      # stock Dynare 7.2
            ep = context.work.estimated_parameters
            names = D.get_parameter_names(ep)
            finite, julia = Int[], Float64[]
            infinite_together = true
            regimes_ok = true
            for d in draws
                θ = [values["pkf", d, "param", n] for n in names]
                if filter == "pkf"
                    loglik, trace = D.occbin_pkf_loglikelihood(θ, context, observations; trace = true)
                    # the regimes of every period, where the filter reached the end
                    regimes_ok &= (trace === nothing) == !haskey(regimes, d) &&
                                  (trace === nothing || join(regime_text.(trace.regimes[1:16]), ";") == regimes[d].regimes)
                else
                    loglik = D.occbin_ivf_loglikelihood(θ, context, observations)
                end
                objective = -(loglik + D.logpriordensity(θ, ep))
                infinite_together &= isfinite(objective) == isfinite(values[filter, d, "objective", ""])
                isfinite(objective) && isfinite(values[filter, d, "objective", ""]) || continue
                push!(finite, d)
                push!(julia, objective)
            end
            @test infinite_together
            filter == "pkf" && @test regimes_ok
            # Every draw of this setting is listed as ill conditioned, by its cause (README.md): the measured-noise criterion. A draw
            # where 10 times MATLAB's own move is below the plain tolerance keeps the plain tolerance (measured_noise_check).
            matlab = [values[filter, d, "objective", ""] for d in finite]
            move = [values[filter, d, "move", ""] for d in finite]
            @test all(isfinite, move)
            c = measured_noise_check("$filter: objective at $(length(finite)) draws", julia, matlab, move)
            @test c.ok
            for k in eachindex(finite)
                abs(julia[k] - matlab[k]) > measured_noise_plain(matlab[k]) && measured_noise_check("$filter draw $(finite[k])", julia[k], matlab[k], move[k])
            end
            # the inversion filter has no covariance recursion: the plain tolerance is enough where the piecewise Kalman filter needs more
            if filter == "ivf"
                @test all(k -> abs(julia[k] - matlab[k]) <= measured_noise_plain(matlab[k]), [k for k in eachindex(finite) if finite[k] in (15, 56, 97, 98)])
            end
        end
    end
    # the regimes do not move with the parameters: no draw sits where rounding chooses the regimes
    @test all(r -> r.same_in_perturbed_runs == 4, Base.values(regimes))
end
