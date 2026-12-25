# Parity test: the smoother after an MCMC (estimation option smoother with mh_replic > 0) on NKM
# with OccBin, against MATLAB Dynare 7.2 (make_mcmc_fixtures.m; README.md here, "Smoother after an
# MCMC"). MATLAB's random draws can't be reproduced, so the posterior smoother is fed MATLAB's 50
# parameter draws (fixtures_smoother_mcmc_*_draws.csv):
# - PKF without smoothed_state_uncertainty (`_pkf_det`, deterministic): per-draw results of draws 1,
#   25, 50 and the posterior statistics, 1e-9 relative; regimes exactly.
# - IVF smoother (`_ivf`): the same.
# - PKF with smoothed_state_uncertainty (`_pkf`): each draw's smoother restarts from a random
#   initial state (MATLAB's quirk, mirrored with Julia's RNG): a statistical comparison, below; and since 2026-12-25 a
#   deterministic one with MATLAB's own random numbers (fixtures_smoother_mcmc_pkf_initial.csv, from
#   make_mcmc_initial_fixtures.m), 1e-9 relative.
using Dynare
using CSV
using Dynare.Distributions: mean, var   # Statistics is not a test dependency
using Dynare.Random   # as Printf: not a test dependency
using Dynare.Printf: @sprintf, @printf   # Printf is not a test dependency
using Test

const OCCBIN_MCMC_DIR = @__DIR__
include(joinpath(OCCBIN_MCMC_DIR, "..", "occbin_filter_options", "initial_state_lib.jl"))   # initial_state_z

function occbin_mcmc_draws(file, context)
    fx = CSV.File(joinpath(OCCBIN_MCMC_DIR, file); comment = "#")
    names = Dynare.matlab_parameter_name.(Dynare.get_parameter_names(context.work.estimated_parameters))
    return reduce(vcat, [[Float64(getproperty(r, Symbol(n))) for n in names]' for r in sort(collect(fx), by = r -> r.draw)])
end

relgap(j, m) = isnan(m) ? (isnan(j) ? 0.0 : Inf) : abs(j - m) / max(1.0, abs(m))

# gaps of a `_mean.csv` file against PosteriorSmootherResults
function occbin_mcmc_mean_gaps(ps, file)
    fx = CSV.File(joinpath(OCCBIN_MCMC_DIR, file); comment = "#", stringtype = String, types = Dict(:value => Float64))
    idx = Dict(n => i for (i, n) in enumerate(ps.endogenous_names))
    xidx = Dict(n => i for (i, n) in enumerate(ps.exogenous_names))
    stat(m::Dynare.PosteriorMoments, s) = s == "Mean" ? m.mean : s == "Median" ? m.median : s == "HPDinf" ? m.hpd_inf :
                                         s == "HPDsup" ? m.hpd_sup : error(s)
    gaps = Dict{String, Float64}()
    for r in fx
        f = r.field
        f == "posterior_mean_parameters" && continue      # from MATLAB's whole chain, not the smoother
        v = if f == "SmoothedVariables"
            stat(ps.smoothed_variables, r.stat)[r.period, idx[r.name]]
        elseif f == "SmoothedShocks"
            stat(ps.smoothed_shocks, r.stat)[r.period, xidx[r.name]]
        elseif f == "UpdatedVariables"
            stat(ps.updated_variables, r.stat)[r.period, idx[r.name]]
        elseif f == "FilteredVariables"
            stat(ps.filtered_variables, r.stat)[r.period, idx[r.name]]
        elseif f == "Smoother.Init_State"
            stat(ps.initial_state, r.stat)[idx[r.name]]
        elseif f == "FilteredVariablesKStepAhead"
            name, step = split(r.name, "@step")
            ps.filtered_variables_k_step_ahead[findfirst(==(parse(Int, step)), ps.filter_step_ahead), idx[name], r.period]
        elseif f == "Smoother.State_uncertainty"
            ps.state_uncertainty.mean[idx[r.name], idx[r.name], r.period]
        elseif f in ("Smoother.Occbin_Regime", "Smoother.Occbin_Realtime_Regime")
            m = f == "Smoother.Occbin_Regime" ? ps.occbin_regime : ps.occbin_realtime_regime
            stat(m, r.stat)[r.period, r.name == "duration" ? 1 : 2]
        else
            error("unexpected field $f")
        end
        key = f * " " * r.stat
        gaps[key] = max(get(gaps, key, 0.0), relgap(v, r.value))
    end
    return gaps
end

# per-draw results of draws 1, 25, 50 (`_perdraw.csv`)
function occbin_mcmc_perdraw_check(ps, file, label)
    fx = CSV.File(joinpath(OCCBIN_MCMC_DIR, file); comment = "#", stringtype = String,
                  types = Dict(:value => String, :name => String))
    idx = Dict(n => i for (i, n) in enumerate(ps.endogenous_names))
    xidx = Dict(n => i for (i, n) in enumerate(ps.exogenous_names))
    g = 0.0
    for r in fx
        r.quantity == "regime" && continue
        v = r.quantity == "smoothed" ? ps.per_draw.smoothed[r.period, idx[r.name], r.draw] :
            ps.per_draw.shocks[r.period, xidx[r.name], r.draw]
        g = max(g, relgap(v, parse(Float64, r.value)))
    end
    @test g <= 1e-9
    @printf("  %-8s per-draw smoothed variables and shocks (draws 1, 25, 50): gap %.1e\n", label, g)
    for d in (1, 25, 50)
        rows = sort([r for r in fx if r.quantity == "regime" && r.draw == d], by = r -> (r.period, r.name))
        np = maximum(r.period for r in rows)
        ints(x) = parse.(Int, split(strip(x)))
        hist = [Dynare.OccbinRegime([Bool.(ints(only(r.value for r in rows if r.period == t && r.name == "regime")))],
                                    [ints(only(r.value for r in rows if r.period == t && r.name == "regimestart"))]) for t in 1:np]
        @test ps.per_draw.regimes[d] == hist
    end
end

@testset "smoother after an MCMC, NKM with OccBin (MATLAB Dynare 7.2)" begin
    D = Dynare
    mktempdir() do dir
        for f in ("NKM_common.inc", "nkm_data.csv", "nkm_pkf_smoother.mod", "nkm_ivf_smoother.mod")
            cp(joinpath(OCCBIN_MCMC_DIR, f), joinpath(dir, f))
        end
        cp(joinpath(OCCBIN_MCMC_DIR, "full_7.2", "NKM_mh_mode_saved.mat"), joinpath(dir, "NKM_mh_mode_saved.mat"))
        context = cd(() -> dynare(joinpath(dir, "nkm_pkf_smoother.mod"), "stoponerror"), dir)
        varobs = context.work.observed_variables
        observations = D.get_transposed_data!(context, joinpath(dir, "nkm_data.csv"), D.EstimationOptions().data,
                                              varobs, D.Undated(typemin(Int)), D.Undated(typemin(Int)), 120)
        draws = occbin_mcmc_draws("fixtures_smoother_mcmc_pkf_det_draws.csv", context)
        @test size(draws) == (50, 9)

        @testset "PKF, deterministic (no smoothed_state_uncertainty)" begin
            t = @elapsed ps = D.posterior_smoother(context, draws, observations, varobs; filter_step_ahead = collect(1:8),
                                                   state_uncertainty = false)
            @test all(ps.successful)
            occbin_mcmc_perdraw_check(ps, "fixtures_smoother_mcmc_pkf_det_perdraw.csv", "pkf_det")
            gaps = occbin_mcmc_mean_gaps(ps, "fixtures_smoother_mcmc_pkf_det_mean.csv")
            for (k, g) in sort(collect(gaps))
                @test g <= 1e-9
                @printf("  pkf_det  %-38s gap %.1e\n", k, g)
            end
            @printf("  pkf_det  50 draws in %.1f s\n", t)
        end

        @testset "IVF smoother" begin
            civf = cd(() -> dynare(joinpath(dir, "nkm_ivf_smoother.mod"), "stoponerror"), dir)
            ivf_draws = occbin_mcmc_draws("fixtures_smoother_mcmc_ivf_draws.csv", civf)
            ps = D.posterior_smoother(civf, ivf_draws, observations, varobs; filter_step_ahead = collect(1:8),
                                      state_uncertainty = true)
            @test all(ps.successful)
            @test ps.filtered_variables === nothing && ps.state_uncertainty === nothing   # as MATLAB after the IVF
            occbin_mcmc_perdraw_check(ps, "fixtures_smoother_mcmc_ivf_perdraw.csv", "ivf")
            gaps = occbin_mcmc_mean_gaps(ps, "fixtures_smoother_mcmc_ivf_mean.csv")
            for (k, g) in sort(collect(gaps))
                @test g <= 1e-9
                @printf("  ivf      %-38s gap %.1e\n", k, g)
            end
        end

        @testset "the estimation command: MCMC then the posterior smoother" begin
            # nkm_pkf_smoother_mcmc_det.mod without set_dynare_seed (not supported; MATLAB's draws
            # can't be reproduced anyway), then smoother2histval, which takes the posterior mean
            text = read(joinpath(OCCBIN_MCMC_DIR, "nkm_pkf_smoother_mcmc_det.mod"), String)
            write(joinpath(dir, "nkm_mcmc_smoother.mod"),
                  replace(text, "set_dynare_seed(20261220);" => "") * "\nsmoother2histval(period=42);\n")
            cm = cd(() -> dynare(joinpath(dir, "nkm_mcmc_smoother.mod"), "stoponerror"), dir)
            est = cm.results.model_results[1].estimation
            ps = est.posterior_smoother
            @test ps isa D.PosteriorSmootherResults
            # mh_replic = 50, 2 chains, mh_drop = 0.5: 25 kept draws per chain, B = 50. MATLAB's
            # prior_posterior_statistics.m (Dynare 7.2, lines 205-213) takes the kept draws in order
            # only when B equals the kept draws of ONE chain (the third output of
            # set_number_of_subdraws.m); here 50 != 25, so it draws 50 at random with replacement
            # (get_posterior_subsample.m). Until 2026-12-21 Dynare.jl used all kept draws in order.
            x, _ = D.mh_kept_draws(est.mh_chains, D.MHOptions(replic = 50, nblck = 2, drop = 0.5))
            @test size(x, 1) == 50
            @test size(ps.draws, 1) == 50 && all(any(r == xr for xr in eachrow(x)) for r in eachrow(ps.draws))
            @test est.smoother === nothing      # no classical smoother after an MCMC with smoother
            @test ps.filter_step_ahead == collect(1:8) && ps.state_uncertainty === nothing
            endo = String.(D.get_endogenous(cm.symboltable))
            h = cm.work.histval
            @test [h[1, findfirst(==(v), endo)] for v in ps.endogenous_names] == ps.smoothed_variables.mean[42, :]
        end

        @testset "PKF with smoothed_state_uncertainty (random initial states): statistical" begin
            # MATLAB's posterior means with random initial states (_pkf) minus the deterministic ones
            # (_pkf_det), dM, against Julia's, dJ, over the same 50 draws. Test: z = (dJ - dM) /
            # sqrt(2 s^2 / 50), s^2 Julia's variance over the draws of the random part (per draw:
            # random minus deterministic smoothed value); for each variable and period of the
            # smoothed variables and shocks. Criterion (set before running): at most 2% of |z| > 3
            # (about 0.3% expected under equal distributions) and max |z| < 6.
            det = D.posterior_smoother(context, draws, observations, varobs; filter_step_ahead = collect(1:8),
                                       state_uncertainty = false, display = false)
            rnd = D.posterior_smoother(context, draws, observations, varobs; filter_step_ahead = collect(1:8),
                                       state_uncertainty = true, rng = Xoshiro(20261220), display = false)
            @test all(rnd.successful)
            fm = CSV.File(joinpath(OCCBIN_MCMC_DIR, "fixtures_smoother_mcmc_pkf_mean.csv"); comment = "#",
                          stringtype = String, types = Dict(:value => Float64))
            fd = CSV.File(joinpath(OCCBIN_MCMC_DIR, "fixtures_smoother_mcmc_pkf_det_mean.csv"); comment = "#",
                          stringtype = String, types = Dict(:value => Float64))
            dmat = Dict((r.field, r.name, r.period) => r.value for r in fd if r.stat == "Mean")
            idx = Dict(n => i for (i, n) in enumerate(rnd.endogenous_names))
            xidx = Dict(n => i for (i, n) in enumerate(rnd.exogenous_names))
            z = Float64[]
            for r in fm
                r.stat == "Mean" && r.field in ("SmoothedVariables", "SmoothedShocks") || continue
                if r.field == "SmoothedVariables"
                    d = rnd.per_draw.smoothed[r.period, idx[r.name], :] .- det.per_draw.smoothed[r.period, idx[r.name], :]
                else
                    d = rnd.per_draw.shocks[r.period, xidx[r.name], :] .- det.per_draw.shocks[r.period, xidx[r.name], :]
                end
                dM = r.value - dmat[(r.field, r.name, r.period)]
                se = sqrt(2 * var(d) / length(d))
                se > 1e-12 && push!(z, (mean(d) - dM) / se)
            end
            share = count(>(3), abs.(z)) / length(z)
            @printf("  pkf (random initial states): %d tests, share |z| > 3: %.4f, max |z| %.2f\n", length(z), share, maximum(abs.(z)))
            @test share <= 0.02
            @test maximum(abs.(z)) < 6
        end

        @testset "PKF with smoothed_state_uncertainty (random initial states): MATLAB's random numbers" begin
            # the run of fixtures_smoother_mcmc_pkf_*.csv: its parameter draws and the random numbers of its initial states
            pkf_draws = occbin_mcmc_draws("fixtures_smoother_mcmc_pkf_draws.csv", context)
            fx = isl_read(joinpath(OCCBIN_MCMC_DIR, "fixtures_smoother_mcmc_pkf_initial.csv"))
            zm, period0 = initial_state_z(context, pkf_draws, observations, varobs, fx, "stock")
            for (k, g) in sort(collect(period0))
                @test g <= 1e-9
                @printf("  pkf      period 0, %-28s gap %.1e\n", k, g)
            end
            ps = D.posterior_smoother(context, pkf_draws, observations, varobs; filter_step_ahead = collect(1:8),
                                      state_uncertainty = true, initial_state_draws = zm, display = false)
            @test all(ps.successful)
            occbin_mcmc_perdraw_check(ps, "fixtures_smoother_mcmc_pkf_perdraw.csv", "pkf")
            for (k, g) in sort(collect(occbin_mcmc_mean_gaps(ps, "fixtures_smoother_mcmc_pkf_mean.csv")))
                @test g <= 1e-9
                @printf("  pkf      %-38s gap %.1e\n", k, g)
            end
        end
    end
end
