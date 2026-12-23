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
# draw): the estimation runs and stores MATLAB's objects; values in ../mcmc_options.
using Dynare
using Test
using Dynare.Printf: @printf
import Dynare.Random

const FC_DIR = @__DIR__
const FC_TOL = 1e-9

fc_gap(j, m) = j == m ? 0.0 : abs(j - m) / max(1.0, abs(m))
fc_gap(j::AbstractVector, m::AbstractVector) = length(j) == length(m) ? maximum(fc_gap.(j, m); init = 0.0) : Inf
fc_num(s) = s == "NaN" ? NaN : s == "Inf" ? Inf : s == "-Inf" ? -Inf : parse(Float64, s)

# make_fixtures.m and make_fixtures_exodet.m (the varexo_det runs) write the same formats
const FC_FX = let d = Dict{Tuple{String,String,String}, Vector{Float64}}()
    for file in ("fixtures_forecast.csv", "fixtures_forecast_exodet.csv"), l in eachline(joinpath(FC_DIR, file))
        startswith(l, "#") && continue
        f = split(l, ',')
        @assert !haskey(d, (f[1], f[2], f[3]))
        d[(f[1], f[2], f[3])] = [fc_num(strip(x)) for x in f[4:end] if !isempty(strip(x))]
    end
    d
end
const FC_INFO = let d = Dict{Tuple{String,String,String}, String}()
    for file in ("fixtures_forecast_info.csv", "fixtures_forecast_exodet_info.csv"), l in eachline(joinpath(FC_DIR, file))
        (startswith(l, "#") || startswith(l, "run,kind")) && continue
        f = split(l, ','; limit = 4)
        @assert !haskey(d, (f[1], f[2], f[3])) || file == "fixtures_forecast_exodet_info.csv"
        haskey(d, (f[1], f[2], f[3])) && continue   # small_det: the values of make_fixtures.m
        d[(f[1], f[2], f[3])] = length(f) == 4 ? String(f[4]) : ""
    end
    d
end
# the decision rule of the varexo_det runs (make_fixtures_exodet.m): (run, object, index) => values
const FC_DR = let d = Dict{Tuple{String,String,String}, Vector{Float64}}()
    for l in eachline(joinpath(FC_DIR, "fixtures_exodet_dr.csv"))
        startswith(l, "#") && continue
        f = split(l, ',')
        d[(f[1], f[2], f[3])] = [fc_num(strip(x)) for x in f[4:end] if !isempty(strip(x))]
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
                @test isfile(joinpath(FC_TMP, "fs_fc_list", "graphs", "forcst_1.png"))   # MATLAB's forcst1 (before 2026-12-22: forecast_1.png)
            end
        end
    end

    @testset "stoch_simul and forecast with varexo_det" begin
        # small_det: unit root, no static variable; det2: static, purely forward, two varexo_det
        # with a non-zero steady state, forecast longer than the deterministic path; det2_short:
        # shorter (MATLAB's path grows with zeros, see README), variable list, conf_sig;
        # det2_noperiods: no periods option (horizon 5, MATLAB's path grows with zeros from period 2);
        # det_xshock: a deterministic shock on a varexo lengthens exo_det_length (MATLAB)
        for case in ("small_det", "det2", "det2_short", "det2_noperiods", "det_xshock")
            ctx, err = fc_run(case)
            @test err === nothing
            err === nothing || (println(case, ": ", first(err, 400)); continue)
            fr = D.forecast_results(ctx)
            fc_check(fr, case; objects = ("Mean", "HPDinf", "HPDsup", "HPDinf_ME", "HPDsup_ME", "Exogenous"))
            p = parse(Int, fc_info(case, "option", "periods"))
            @test fr.horizon == (p == 0 ? 5 : p)
            # the decision rule of stoch_simul (oo_.dr, decision-rule order)
            ss = ctx.results.model_results[1].stoch_simul
            dr = ss.dr
            @test dr.order_var == Int.(FC_DR[(case, "order_var", "0")])
            @test dr.exo_det_length == Int(only(FC_DR[(case, "exo_det_length", "0")]))
            nk = count(k -> k[1] == case && startswith(k[2], "ghud_") && k[3] == "1", keys(FC_DR))
            @test length(dr.ghud) == nk
            for (obj, A) in (("ghx", [dr.ghx]), ("ghu", [dr.ghu]), ("ghud", dr.ghud))
                g = 0.0
                for k in eachindex(A), i in axes(A[k], 1)
                    key = (case, obj == "ghud" ? "ghud_$k" : obj, string(i))
                    g = max(g, haskey(FC_DR, key) ? fc_gap(A[k][i, :], FC_DR[key]) : Inf)
                end
                @test fc_report(case, obj, g) <= FC_TOL
            end
            @test fc_report(case, "ys", fc_gap(dr.ys, FC_DR[(case, "ys", "0")])) <= FC_TOL
            xds = ctx.results.model_results[1].trends.exogenous_det_steady_state
            @test fc_report(case, "exo_det_steady_state", fc_gap(xds, FC_DR[(case, "exo_det_steady_state", "0")])) <= FC_TOL
            # theoretical moments (MATLAB: NaN for small_det, which has a unit root)
            V = [FC_DR[(case, "var", string(i))] for i in 1:ctx.models[1].original_endogenous_nbr]
            if !isempty(V) && !any(isnan, reduce(vcat, V))
                g = maximum(fc_gap(ss.theoretical_moments.var[i, :], V[i]) for i in eachindex(V))
                @test fc_report(case, "theoretical variance", g) <= FC_TOL
            end
        end
        # the steady command with varexo_det: MATLAB's steady state of det2 (oo_.dr.ys, the same model)
        write(joinpath(FC_TMP, "det2_steady.mod"), "@#include \"det2_common.inc\"\nsteady;\n")
        ctx, err = fc_run("det2_steady")
        @test err === nothing
        if err === nothing
            ys = ctx.results.model_results[1].trends.endogenous_steady_state
            @test fc_report("det2_steady", "steady", fc_gap(ys, FC_DR[("det2", "ys", "0")])) <= FC_TOL
        else
            println("det2_steady: ", first(err, 400))
        end
        # purely forward and purely backward models: MATLAB's error (stochastic_solvers.m)
        ctx, err = fc_run("det_bwd")
        @test err !== nothing && occursin(fc_info("det_bwd", "error", "dynare"), err)
        # Dynare.jl can't load purely forward models at all (UndefVarError:
        # assemble_lead_lag_incidence_2 in the model set-up, with or without varexo_det), so it
        # stops before MATLAB's error
        ctx, err = fc_run("det_fwd")
        @test_broken err !== nothing && occursin(fc_info("det_fwd", "error", "dynare"), err)
        # the check command with varexo_det: the moduli of the eigenvalues (MATLAB's oo_.dr.eigval
        # of det2's stoch_simul, the same first-order problem)
        write(joinpath(FC_TMP, "det2_check.mod"), "@#include \"det2_common.inc\"\nsteady;\ncheck;\n")
        ctx, err = fc_run("det2_check")
        @test err === nothing
        if err === nothing
            ev = sort(abs.(ctx.workspaces[:check].eigenvalues))
            @test fc_report("det2_check", "check eigenvalues", fc_gap(ev, FC_DR[("det2", "eigval_abs", "0")])) <= FC_TOL
        else
            println("det2_check: ", first(err, 400))
        end
        # order 2 on this linear model: stoch_simul falls back to order 1 and forecast stops, as in
        # MATLAB (fixtures of ../varexo_det_order2, case small_det_o2; the order-2 varexo_det terms
        # are tested there); order 3: MATLAB's k_order_pert error (case small_det_o3 there)
        src = read(joinpath(FC_DIR, "small_det.mod"), String)
        write(joinpath(FC_TMP, "small_det_o2.mod"), replace(src, "order=1" => "order=2"))
        ctx, err = fc_run("small_det_o2")
        @test err !== nothing && occursin("MATLAB Dynare 7.2 stops here too", err)
        write(joinpath(FC_TMP, "small_det_o3.mod"), replace(src, "order=1" => "order=3"))
        ctx, err = fc_run("small_det_o3")
        @test err !== nothing && occursin("k_order_pert was unable to compute the solution", err)
    end

    @testset "forecast command, order 2 (simulated bands)" begin
        for case in ("fs_fc_order2", "fs_fc_order2_me")
            ctx, err = fc_run(case)
            @test err === nothing
            err === nothing || (println(case, ": ", first(err, 400)); continue)
            fr = D.forecast_results(ctx)
            @test fr.order == 2
            ss = ctx.results.model_results[1].stoch_simul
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
        # oo_.forecast). Ported 2026-12-21 (src/estimation/posterior_smoother.jl); the values are
        # compared with MATLAB's draws replayed in ../mcmc_options (MATLAB's MCMC can't be
        # reproduced here); this case checks that the estimation runs and stores MATLAB's objects:
        # the 14 variables of forecast_checks.txt, horizon 4, deciles 9 x horizon
        ctx, err = fc_run("fs_est_fc_mh")
        @test err === nothing
        if err === nothing
            @test D.forecast_results(ctx) === nothing        # no oo_.forecast after an MCMC
            ps = ctx.results.model_results[1].estimation.posterior_smoother
            endo = String.(D.get_endogenous(ctx.symboltable))
            checks = filter(l -> startswith(l, "fs_est_fc_mh oo_.MeanForecast.Mean:"), readlines(joinpath(FC_DIR, "forecast_checks.txt")))
            vars = split(split(only(checks), "variables ")[2], ";")[1] |> split
            @test all(v -> v in endo, vars)
            for pm in (ps.mean_forecast, ps.point_forecast)
                @test pm isa D.PosteriorMoments
                @test size(pm.mean, 1) == 4 && size(pm.deciles)[1:2] == (9, 4)
                j = [findfirst(==(v), endo) for v in vars]
                @test all(isfinite, pm.mean[:, j]) && all(pm.hpd_inf[:, j] .<= pm.hpd_sup[:, j])
            end
            # one chain, default sub_draws: the 160 kept draws, in order (prior_posterior_statistics.m)
            x, _ = D.mh_kept_draws(ctx.results.model_results[1].estimation.mh_chains,
                                   D.MHOptions(replic = 200, nblck = 1, drop = 0.2))
            @test ps.draws == x
        else
            println("fs_est_fc_mh: ", first(err, 400))
        end
    end
end
