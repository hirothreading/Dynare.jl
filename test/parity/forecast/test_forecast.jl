# Parity test: the `forecast` command and the `forecast` option of `estimation` against MATLAB Dynare
# 7.2 (fixtures, models and MATLAB's behaviour: README.md here).
#
# Tolerance: |Julia - MATLAB| <= 1e-9 max(1, |MATLAB|) for every deterministic object (Mean, the
# analytic bands at order 1, the bands of the estimation's forecast); variable lists exact.
# Simulated bands at order 2 (README, "Replaying the simulated bands"): replayed with MATLAB's
# stored standard normal draws, compared at 1e-9 too. The measurement-error bands at order 2 also
# use draws MATLAB did not store: compared statistically (Julia's own measurement-error draws,
# MATLAB's shock draws): each bound must lie within 4 standard errors of MATLAB's, the standard
# error of the difference of two 1000-draw quantiles of a normal distribution,
# sqrt(2 p (1-p) / 1000) / phi(norminv(p)) * sigma, sigma estimated from MATLAB's band.
# The forecast after an MCMC (fs_est_fc_mh: oo_.PointForecast, oo_.MeanForecast, per posterior
# draw) is not ported: the estimation raises an error, checked here.
using Dynare
using Test
using Dynare.Printf: @printf
import Dynare.Random

const FC_DIR = @__DIR__
const FC_TOL = 1e-9

fc_gap(j, m) = j == m ? 0.0 : abs(j - m) / max(1.0, abs(m))
fc_gap(j::AbstractVector, m::AbstractVector) = length(j) == length(m) ? maximum(fc_gap.(j, m); init = 0.0) : Inf
fc_num(s) = s == "NaN" ? NaN : s == "Inf" ? Inf : s == "-Inf" ? -Inf : parse(Float64, s)

const FC_FX = let d = Dict{Tuple{String,String,String}, Vector{Float64}}()
    for l in eachline(joinpath(FC_DIR, "fixtures_forecast.csv"))
        startswith(l, "#") && continue
        f = split(l, ',')
        d[(f[1], f[2], f[3])] = [fc_num(strip(x)) for x in f[4:end] if !isempty(strip(x))]
    end
    d
end
const FC_INFO = let d = Dict{Tuple{String,String,String}, String}()
    for l in eachline(joinpath(FC_DIR, "fixtures_forecast_info.csv"))
        (startswith(l, "#") || startswith(l, "run,kind")) && continue
        f = split(l, ','; limit = 4)
        d[(f[1], f[2], f[3])] = length(f) == 4 ? String(f[4]) : ""
    end
    d
end
# the stored standard normal draws: run => [randn(2, horizon) per replication]
const FC_DRAWS = let d = Dict{String, Vector{Vector{Float64}}}()
    for l in eachline(joinpath(FC_DIR, "fixtures_forecast_draws.csv"))
        startswith(l, "#") && continue
        f = split(l, ',')
        v = get!(d, String(f[1]), Vector{Vector{Float64}}())
        @assert parse(Int, f[2]) == length(v) + 1
        push!(v, [fc_num(x) for x in f[3:end]])
    end
    d
end
fc_fx(run, object, name) = FC_FX[(run, object, name)]
fc_info(run, kind, name) = FC_INFO[(run, kind, name)]

const FC_TMP = mktempdir()
let
    for f in readdir(FC_DIR)
        (endswith(f, ".mod") || endswith(f, ".inc")) && cp(joinpath(FC_DIR, f), joinpath(FC_TMP, f))
    end
    P = joinpath(FC_DIR, "..")
    for f in (joinpath(P, "sw2007", "sw2007_common.inc"), joinpath(P, "sw2007", "usmodel_data.csv"),
              joinpath(P, "sw2007", "usmodel_mode.mat"), joinpath(P, "fs2000_likelihood", "fs2000_data.csv"),
              joinpath(P, "mode_file", "fs2000_rho005_mode.mat"))
        cp(f, joinpath(FC_TMP, basename(f)); force = true)
    end
end

function fc_run(case)
    try
        ctx = redirect_stdout(devnull) do
            cd(() -> dynare(joinpath(FC_TMP, case * ".mod"), "stoponerror"), FC_TMP)
        end
        return ctx, nothing
    catch e
        return nothing, sprint(showerror, e)
    end
end

function fc_report(case, what, g)
    @printf("  %-22s %-36s gap %.1e\n", case, what, g)
    return g
end

# every deterministic object of a run: the stored variables per object and their values
function fc_check(fr, case; objects = ("Mean", "HPDinf", "HPDsup", "HPDinf_ME", "HPDsup_ME"))
    @test fr isa Dynare.ForecastResults
    fr isa Dynare.ForecastResults || return
    for obj in objects
        key = (case, "field", obj)
        haskey(FC_INFO, key) || (@test isempty(getfield(fr, Symbol(obj))); continue)
        vars = split(FC_INFO[key])
        @test sort(collect(keys(getfield(fr, Symbol(obj))))) == sort(vars)
        g = 0.0
        for v in vars
            haskey(getfield(fr, Symbol(obj)), v) || continue
            g = max(g, fc_gap(getfield(fr, Symbol(obj))[v], fc_fx(case, obj, v)))
        end
        @test fc_report(case, obj, g) <= FC_TOL
    end
    if haskey(FC_INFO, (case, "option", "conf_sig"))
        @test fr.conf_sig == fc_num(fc_info(case, "option", "conf_sig"))
    end
end

@testset "forecast (MATLAB Dynare 7.2 parity)" begin
    D = Dynare

    @testset "forecast command, order 1" begin
        for case in ("fs_fc", "fs_fc_list", "fs_fc_histval", "fs_fc_me", "sw_fc", "small_initval")
            ctx, err = fc_run(case)
            @test err === nothing
            err === nothing || (println(case, ": ", first(err, 400)); continue)
            fr = D.forecast_results(ctx)
            fc_check(fr, case)
            haskey(FC_INFO, (case, "option", "periods")) && fc_info(case, "option", "periods") != "0" &&
                (@test fr.horizon == parse(Int, fc_info(case, "option", "periods")))
            # the accessor: the Mean path after the initial point
            tbl = D.forecast(context = ctx)
            v = fr.variables[1]
            @test Matrix(tbl[:, Symbol(v)])[2:end] == fr.Mean[v]
            if case == "fs_fc_list"
                # the graphs (every fixture has nograph): smoke test
                D.plot_forecast_bands(ctx, fr; nodisplay = true)
                @test isfile(joinpath(FC_TMP, "fs_fc_list", "graphs", "forecast_1.png"))
            end
        end
    end

    @testset "forecast command with varexo_det (small_det)" begin
        # not ported: the first-order solution of Dynare.jl has no derivatives with respect to the
        # deterministic exogenous variables (MATLAB's oo_.dr.ghud)
        ctx, err = fc_run("small_det")
        err === nothing || println("small_det: ", first(err, 300))
        @test_broken err === nothing
    end

    @testset "forecast command, order 2 (simulated bands)" begin
        for case in ("fs_fc_order2", "fs_fc_order2_me")
            ctx, err = fc_run(case)
            @test err === nothing
            err === nothing || (println(case, ": ", first(err, 400)); continue)
            fr = D.forecast_results(ctx)
            @test fr.order == 2
            ss = ctx.results.model_results[1].stoch_simul
            # Broken, as measured (2026-12-21, Apple M4): Dynare.jl's order-2 decision rule of fs2000 is
            # wrong (one entry of ghxx is 1.9e13, the others are O(1); the simulated paths explode
            # after 3 periods), a bug of the order-2 solution that the three models of
            # ../stoch_simul don't show; under investigation. The comparisons below run as soon as
            # the rule is finite and of ordinary size (this @test_broken then reports an
            # unexpected pass: remove the guard).
            if maximum(abs, ss.dr.ghxx) > 1e6
                @test_broken maximum(abs, ss.dr.ghxx) <= 1e6
                continue
            end
            fc_check(fr, case; objects = ("Mean",))
            # replay with MATLAB's draws
            draws = [reshape(z, 2, fr.horizon) for z in FC_DRAWS[case]]
            @test length(draws) == D.FORECAST_REPLIC
            Random.seed!(11)
            fr2 = D.forecast_core(ctx, ss.dr, fr.initial_value, fr.horizon, fr.variables, fr.conf_sig, 2, false;
                                  draws = draws)
            fc_check(fr2, case; objects = ("Mean", "HPDinf", "HPDsup"))
            if case == "fs_fc_order2_me"
                # measurement-error bands: statistical comparison (MATLAB's ME draws are not stored)
                z = 0.0
                for (obj, p) in (("HPDinf_ME", 0.05), ("HPDsup_ME", 0.95))
                    @test sort(collect(keys(getfield(fr2, Symbol(obj))))) == sort(split(fc_info(case, "field", obj)))
                    for v in keys(getfield(fr2, Symbol(obj)))
                        lo = fc_fx(case, "HPDinf_ME", v)
                        hi = fc_fx(case, "HPDsup_ME", v)
                        σ = (hi .- lo) ./ (2*1.6448536269514722)
                        se = sqrt(2*p*(1 - p)/D.FORECAST_REPLIC) / D.StatsFuns.normpdf(D.StatsFuns.norminvcdf(p)) .* σ
                        z = max(z, maximum(abs.(getfield(fr2, Symbol(obj))[v] .- fc_fx(case, obj, v)) ./ se))
                    end
                end
                @printf("  %-22s %-36s max z %.2f (limit 4)\n", case, "HPDinf_ME, HPDsup_ME", z)
                @test z <= 4
            end
        end
    end

    @testset "estimation(forecast = 8)" begin
        for case in ("fs_est_fc", "fs_est_fc_conf", "fs_est_fc_nosmoother", "sw_est_fc_default", "sw_est_fc_original")
            ctx, err = fc_run(case)
            @test err === nothing
            err === nothing || (println(case, ": ", first(err, 400)); continue)
            fr = D.forecast_results(ctx)
            @test fr.task == "smoother"
            @test fr.horizon == parse(Int, fc_info(case, "option", "forecast"))
            fc_check(fr, case)
        end
        # after an MCMC MATLAB forecasts per posterior draw (oo_.PointForecast, oo_.MeanForecast; no
        # oo_.forecast): not ported, the estimation stops with an error before the MCMC
        ctx, err = fc_run("fs_est_fc_mh")
        @test err !== nothing && occursin("forecast", err) && occursin("not supported yet", err)
        @test_broken err === nothing
    end
end
