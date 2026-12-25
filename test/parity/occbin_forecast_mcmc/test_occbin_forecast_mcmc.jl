# Parity test: the `forecast` option of `estimation` after an MCMC with OccBin constraints (the
# piecewise-linear forecasts per posterior draw, oo_.MeanForecast, oo_.PointForecast and
# oo_.PointForecastME) on NKM, against MATLAB Dynare 7.2 (make_fixtures.m, README.md). Same parameter
# draws and same shock draws on both sides, so every number is deterministic: 1e-9 relative.
# Stock 7.2 has three bugs there; the reference is Dynare 7.2 with these corrected
# (<case>.csv). What stock 7.2 gives (stock_<case>.csv) is recorded as @test_broken comparisons of its
# posterior means, or as the text of the error that stops it.
using Dynare
using CSV
using Dynare.LinearAlgebra: Diagonal, svd
using Dynare.Printf: @printf   # Printf is not a test dependency
using Test

const OFM_DIR = @__DIR__
include(joinpath(OFM_DIR, "..", "occbin_filter_options", "initial_state_lib.jl"))   # initial_state_z

ofm_read(file) = CSV.File(joinpath(OFM_DIR, file); comment = "#", types = Dict(:quantity => String, :stat => String,
                          :name => String, :period => Int, :value => Float64), strict = true)

ofm_gap(j, m) = isnan(m) ? (isnan(j) ? 0.0 : Inf) : isnan(j) ? Inf : abs(j - m) / max(1.0, abs(m))

ofm_stat(m, s, t, i) = s == "Mean" ? m.mean[t, i] : s == "Median" ? m.median[t, i] : s == "Var" ? m.var[t, i] :
                       s == "HPDinf" ? m.hpd_inf[t, i] : s == "HPDsup" ? m.hpd_sup[t, i] :
                       startswith(s, "decile") ? m.deciles[parse(Int, s[7:end]), t, i] : error(s)

function ofm_context(dir, tag; nobs, horizon, ivf, me, lik_init, replic = 0)
    mod = joinpath(dir, "ofm_$tag.mod")
    write(mod, """
        @#define NOBS = $nobs
        @#define HORIZON = $horizon
        @#define IVF = $(Int(ivf))
        @#define ME = $(Int(me))
        @#define LIKINIT = $lik_init
        @#define REPLIC = $replic
        @#define SEED = 0
        """ * read(joinpath(OFM_DIR, "nkm_forecast_mcmc.mod"), String))
    return cd(() -> dynare(mod, "stoponerror"), dir)
end

# the cases of make_fixtures_options.m (nkm_forecast_mcmc_options.mod)
function ofm_options_context(dir, tag, rw, options; replic = 0)
    mod = joinpath(dir, "ofm_$tag.mod")
    write(mod, """
        @#define RW = $(Int(rw))
        @#define DATA = "$(rw ? "occopt_rw_full.csv" : "nkm_data.csv")"
        @#define OPTIONS = "$options"
        @#define REPLIC = $replic
        @#define SEED = 0
        """ * read(joinpath(OFM_DIR, "nkm_forecast_mcmc_options.mod"), String))
    return cd(() -> dynare(mod, "stoponerror"), dir)
end

@testset "forecasts per posterior draw with OccBin (MATLAB Dynare 7.2, corrected)" begin
    D = Dynare
    #        case     nobs  horizon  IVF    ME     lik_init  binding at the end
    cases = (("p8", 120, 8, false, false, 1, false), ("b8", 60, 8, false, false, 1, true),
             ("b12", 60, 12, false, false, 1, true), ("i8", 60, 8, true, false, 1, true),
             ("i5", 60, 5, true, false, 1, true), ("m8", 60, 8, false, true, 1, true),
             ("l8", 60, 8, false, false, 2, true))
    mktempdir() do dir
        nkm = joinpath(OFM_DIR, "..", "occbin_nkm")
        for f in ("NKM_common.inc", "nkm_data.csv")
            cp(joinpath(nkm, f), joinpath(dir, f))
        end
        cp(joinpath(nkm, "full_7.2", "NKM_mh_mode_saved.mat"), joinpath(dir, "NKM_mh_mode_saved.mat"))
        for (tag, nobs, h, ivf, me, lik_init, binds) in cases
            @testset "$tag: nobs = $nobs, forecast = $h$(ivf ? ", inversion filter" : "")$(me ? ", measurement errors" : "")$(lik_init == 1 ? "" : ", lik_init = $lik_init")" begin
                context = ofm_context(dir, tag; nobs = nobs, horizon = h, ivf = ivf, me = me, lik_init = lik_init)
                varobs = context.work.observed_variables
                observations = D.get_transposed_data!(context, joinpath(dir, "nkm_data.csv"), D.EstimationOptions().data,
                                                      varobs, D.Undated(typemin(Int)), D.Undated(typemin(Int)), nobs)
                fx = collect(ofm_read("$tag.csv"))
                of(q, j) = [r for r in fx if r.quantity == q && r.stat == string(j)]
                nd = maximum(parse(Int, r.stat) for r in fx if r.quantity == "param")
                names = D.matlab_parameter_name.(D.get_parameter_names(context.work.estimated_parameters))
                draws = [only(r.value for r in of("param", j) if r.name == n) for j in 1:nd, n in names]
                z = [reshape([r.value for r in of("z", j)], :, h) for j in 1:nd]
                zme = me ? [reshape([r.value for r in of("me", j)], :, h) for j in 1:nd] : nothing
                ps = D.posterior_smoother(context, draws, observations, varobs; forecast = h, forecast_draws = z,
                                          forecast_me_draws = zme)
                @test all(ps.successful)
                endo = Dict(n => i for (i, n) in enumerate(ps.endogenous_names))
                obs = Dict(n => i for (i, n) in enumerate(ps.observed_names))
                # each draw
                for (q, X) in (("mean", ps.per_draw.mean_forecast), ("point", ps.per_draw.point_forecast))
                    rows = [r for r in fx if r.quantity == q]
                    @test length(rows) == length(X)
                    gap = maximum(ofm_gap(X[r.period, endo[r.name], parse(Int, r.stat)], r.value) for r in rows)
                    @test gap <= 1e-9
                    @printf("  %-4s %-5s per draw    gap %.1e\n", tag, q, gap)
                end
                # the regime of the last smoothed period
                last_regimes = [ps.per_draw.regimes[j][nobs] for j in 1:nd]
                @test [r.regime[1][1] for r in last_regimes] == [only(of("binding", j)).value == 1 for j in 1:nd]
                @test [r.regimestart[1][end] - 1 for r in last_regimes] == [only(of("duration", j)).value for j in 1:nd]
                @test all(r.regime[1][1] == binds for r in last_regimes)
                # statistics
                fields = (("MeanForecast", ps.mean_forecast), ("PointForecast", ps.point_forecast),
                          ("PointForecastME", ps.point_forecast_me))
                for (f, m) in fields
                    if f == "PointForecastME" && !me
                        @test m === nothing
                        continue
                    end
                    idx = f == "PointForecastME" ? obs : endo
                    rows = [r for r in fx if r.quantity == f]
                    @test length(rows) == 14 * h * length(idx)
                    gap = maximum(ofm_gap(ofm_stat(m, r.stat, r.period, idx[r.name]), r.value) for r in rows)
                    @test gap <= 1e-9
                    @printf("  %-4s %-15s gap %.1e\n", tag, f, gap)
                end
                # not the linear forecast where the constraint binds, and the linear one where it doesn't
                D.set_estimated_parameters!(context, draws[nd, :])
                s, _ = ivf ? D.occbin_ivf_smoother(draws[nd, :], context, observations, varobs) :
                             D.occbin_dsge_smoother(context, observations, varobs)
                lin = zeros(h, length(endo)); lin2 = zeros(h, length(endo))
                D.posterior_draw_forecasts!(lin, lin2, context, s, ps.endogenous_names, h, z[nd], nothing)
                difference = maximum(abs.(lin .- ps.per_draw.mean_forecast[:, :, nd]))
                @test binds ? difference > 1e-3 : difference < 1e-12
                # stock Dynare 7.2
                stock = collect(ofm_read("stock_$tag.csv"))
                if h == 8
                    for (f, m) in fields[1:2]
                        rows = [r for r in stock if r.quantity == f]
                        gap = maximum(ofm_gap(ofm_stat(m, r.stat, r.period, endo[r.name]), r.value) for r in rows)
                        # stock 7.2: the initial state less the steady state, the steady state added twice
                        @test_broken gap <= 1e-9
                        @printf("  %-4s %-15s gap %.1e with stock 7.2 (its bugs)\n", tag, f, gap)
                    end
                else
                    # stock 7.2 stops: its horizon is always 8
                    @test only(stock).quantity == "error"
                    @test occursin("Arrays have incompatible sizes", only(stock).stat)
                end
            end
        end

        @testset "a forecast simulation that fails" begin
            # Dynare.jl's choice (stock MATLAB stops with an error, checks.txt): the draw is left out of
            # the statistics of the forecasts, with a message, and kept in the smoother's
            context = ofm_context(dir, "f8"; nobs = 60, horizon = 8, ivf = false, me = false, lik_init = 1)
            varobs = context.work.observed_variables
            observations = D.get_transposed_data!(context, joinpath(dir, "nkm_data.csv"), D.EstimationOptions().data,
                                                  varobs, D.Undated(typemin(Int)), D.Undated(typemin(Int)), 60)
            fx = collect(ofm_read("b8.csv"))
            names = D.matlab_parameter_name.(D.get_parameter_names(context.work.estimated_parameters))
            draws = [only(r.value for r in fx if r.quantity == "param" && r.stat == string(j) && r.name == n) for j in 1:2, n in names]
            z = [reshape([r.value for r in fx if r.quantity == "z" && r.stat == string(j)], :, 8) for j in 1:2]
            ref = D.posterior_smoother(context, draws, observations, varobs; forecast = 8, forecast_draws = z)
            # no draw of shocks was found that makes NKM's simulation fail (2400 tried, up to 20 standard
            # deviations): one simulation, marked by a huge growth shock, gets a constraint that
            # alternates between binding and relaxed at every evaluation
            setup = context.work.occbin
            original = setup.difference
            g = findfirst(==("g"), ref.endogenous_names)
            calls = Ref(0)
            # (the compiled constraints write into the solver's work arrays; without a threshold the solver
            # simulates the whole path)
            setup.difference = D.OccbinDifference(function (binding, relax, err_b, err_r, path, params, ys)
                original.fill!(binding, relax, err_b, err_r, path, params, ys)
                path[1, g] > 1000 || return nothing
                calls[] += 1
                on = isodd(calls[])
                n = size(path, 1)
                for t in 1:n
                    binding[t, 1] = on && t <= 5
                    relax[t, 1] = !binding[t, 1]
                    err_b[t, 1] = err_r[t, 1] = 1.0
                end
                return nothing
            end, original.nc, Any[nothing for _ in 1:original.nc])
            bad = copy(z[2]); bad[findfirst(==("epsg"), ref.exogenous_names), 1] = 1e6
            ps = D.posterior_smoother(context, draws, observations, varobs; forecast = 8, forecast_draws = [z[1], bad])
            setup.difference = original
            @test calls[] > 1
            @test all(ps.successful)
            @test ps.smoothed_variables.mean == ref.smoothed_variables.mean
            @test all(isnan, ps.per_draw.point_forecast[:, :, 2]) && !any(isnan, ps.per_draw.point_forecast[:, :, 1])
            @test all(isnan, ps.per_draw.mean_forecast[:, :, 2])
            @test ps.mean_forecast.mean == ref.per_draw.mean_forecast[:, :, 1]
            @test ps.point_forecast.mean == ref.per_draw.point_forecast[:, :, 1]
        end

        @testset "the estimation command: MCMC, then the forecasts" begin
            context = ofm_context(dir, "cmd"; nobs = 60, horizon = 12, ivf = false, me = true, lik_init = 1, replic = 50)
            ps = context.results.model_results[1].estimation.posterior_smoother
            @test ps isa D.PosteriorSmootherResults && size(ps.draws, 1) == 10
            n = length(ps.endogenous_names)
            @test size(ps.mean_forecast.mean) == (12, n) && size(ps.point_forecast.deciles) == (9, 12, n)
            @test size(ps.point_forecast_me.mean) == (12, 3)
            # the graphs of the forecasts take them as without OccBin
            figs = D.posterior_smoother_figures(ps, ["y", "inom", "pi"], String.(context.work.observed_variables))
            @test all(any(occursin(f, g.file) for g in figs) for f in ("MeanForecast", "PointForecast", "PointForecastME"))
            # in levels: the nominal rate at or above its lower bound without shocks (inomlb = 1)
            inom = findfirst(==("inom"), ps.endogenous_names)
            @test all(>=(1 - 1e-10), filter(!isnan, ps.per_draw.mean_forecast[:, inom, :]))
        end

        # the options of the filter and random initial states (make_fixtures_options.m, checks_options.txt)
        for f in ("nkm_rw.inc", "occopt_rw_full.csv")
            cp(joinpath(OFM_DIR, "..", "occbin_filter_options", f), joinpath(dir, f))
        end
        #        case  unit root  options                             random initial states
        cases2 = (("d8", true, "diffuse_filter", false), ("e8", true, "lik_init=5", false), ("n8", false, "lik_init=5", false),
                  ("s8", false, "presample=10", false), ("u8", false, "smoothed_state_uncertainty", true),
                  ("w8", true, "diffuse_filter, smoothed_state_uncertainty", true))
        @testset "$tag: $(rw ? "unit root, " : "")$options" for (tag, rw, options, random) in cases2
            h = 8
            context = ofm_options_context(dir, tag, rw, options)
            varobs = context.work.observed_variables
            observations = D.get_transposed_data!(context, joinpath(dir, rw ? "occopt_rw_full.csv" : "nkm_data.csv"),
                                                  D.EstimationOptions().data, varobs, D.Undated(typemin(Int)), D.Undated(typemin(Int)), 60)
            fx = collect(ofm_read("$tag.csv"))
            of(q, j) = [r for r in fx if r.quantity == q && r.stat == string(j)]
            names = D.matlab_parameter_name.(D.get_parameter_names(context.work.estimated_parameters))
            draws = [only(r.value for r in of("param", j) if r.name == n) for j in 1:10, n in names]
            z = [reshape([r.value for r in of("z", j)], :, h) for j in 1:10]
            z0 = nothing
            if random
                z0, period0 = initial_state_z(context, draws, observations, varobs, isl_read(joinpath(OFM_DIR, "$(tag)_initial.csv")), "fixed")
                for (k, g) in sort!(collect(period0))
                    @test g <= 1e-9
                    @printf("  %-4s period 0, %-5s gap %.1e\n", tag, k, g)
                end
            end
            ps = D.posterior_smoother(context, draws, observations, varobs; forecast = h, forecast_draws = z,
                                      state_uncertainty = random, initial_state_draws = z0)
            @test all(ps.successful)
            endo = Dict(n => i for (i, n) in enumerate(ps.endogenous_names))
            for (q, X) in (("last", ps.per_draw.smoothed[end:end, :, :]), ("mean", ps.per_draw.mean_forecast), ("point", ps.per_draw.point_forecast))
                rows = [r for r in fx if r.quantity == q]
                @test length(rows) == length(X)
                gap = maximum(ofm_gap(X[r.period, endo[r.name], parse(Int, r.stat)], r.value) for r in rows)
                @test gap <= 1e-9
                @printf("  %-4s %-5s per draw    gap %.1e\n", tag, q, gap)
            end
            last_regimes = [ps.per_draw.regimes[j][60] for j in 1:10]
            @test [r.regime[1][1] for r in last_regimes] == [only(of("binding", j)).value == 1 for j in 1:10]
            @test [r.regimestart[1][end] - 1 for r in last_regimes] == [only(of("duration", j)).value for j in 1:10]
            @test all(r.regime[1][1] for r in last_regimes)     # the constraint binds in the last smoothed period
            stock = collect(ofm_read("stock_$tag.csv"))
            for (f, m) in (("MeanForecast", ps.mean_forecast), ("PointForecast", ps.point_forecast))
                rows = [r for r in fx if r.quantity == f]
                @test length(rows) == 3 * h * length(endo)
                gap = maximum(ofm_gap(ofm_stat(m, r.stat, r.period, endo[r.name]), r.value) for r in rows)
                @test gap <= 1e-9
                @printf("  %-4s %-15s gap %.1e\n", tag, f, gap)
                tag == "s8" && continue
                rows = [r for r in stock if r.quantity == f]
                gap = maximum(ofm_gap(ofm_stat(m, r.stat, r.period, endo[r.name]), r.value) for r in rows)
                @test_broken gap <= 1e-9      # stock 7.2: the bugs of the README
                @printf("  %-4s %-15s gap %.1e with stock 7.2 (its bugs)\n", tag, f, gap)
            end
            if tag == "s8"
                # stock 7.2 stops: from its wrong initial state the simulation with shocks of one of the draws fails
                @test only(stock).quantity == "error"
                @test occursin("Index in position 2 exceeds array bounds", only(stock).stat)
            end
        end

        @testset "lik_init = 4: runs" begin
            # no reference on an M-series Mac: Dynare 7.2's kalman_steady_state mex file doesn't load there, and MATLAB's
            # estimation stops (checks_options.txt; ../lik_init45/README.md)
            D.Random.seed!(20261225)
            context = ofm_options_context(dir, "r4", false, "lik_init=4"; replic = 50)
            ps = context.results.model_results[1].estimation.posterior_smoother
            @test ps isa D.PosteriorSmootherResults && all(ps.successful)
            @test size(ps.mean_forecast.mean) == (8, length(ps.endogenous_names)) && all(isfinite, ps.mean_forecast.mean) && all(isfinite, ps.point_forecast.mean)
        end
    end
end
