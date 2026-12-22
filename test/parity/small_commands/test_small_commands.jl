# Parity test: the small commands against MATLAB Dynare 7.2 (fixtures, models and MATLAB's behaviour:
# README.md here): dsample, set_dynare_seed, histval, histval_file, estimated_params_bounds,
# estimated_params_remove, and the resid cases of this folder (the other resid cases are in
# ../resid/test_resid.jl).
#
# Tolerance: |Julia - MATLAB| <= 1e-9 max(1, |MATLAB|) for every deterministic object (histval
# tables, forecasts, residuals, steady states, bounds, log prior and log posterior kernel at a
# point); names, counts and option values exact; error cases: an error whose message contains
# MATLAB's key words. Random output: MATLAB's random numbers can't be reproduced in Julia
# (different generators): set_dynare_seed is checked through what it records and the
# reproducibility it gives in Dynare.jl, and the simulation after histval (hv_sim) is replayed with
# MATLAB's own shocks.
using Dynare
using CSV
using Test
using Dynare.Printf: @printf
import Dynare.JSON
import Dynare.Random

const SC_DIR = @__DIR__
const SC_TOL = 1e-9

sc_gap(j, m) = j == m ? 0.0 : abs(j - m) / max(1.0, abs(m))
sc_gap(j::AbstractVector, m::AbstractVector) = length(j) == length(m) ? maximum(sc_gap.(j, m); init = 0.0) : Inf

sc_num(s) = s == "NaN" ? NaN : s == "Inf" ? Inf : s == "-Inf" ? -Inf : parse(Float64, s)

# fixtures_small.csv: run,object,name,v1,... -> Dict((run, object, name) => values)
const SC_FX = let d = Dict{Tuple{String,String,String}, Vector{Float64}}()
    for l in eachline(joinpath(SC_DIR, "fixtures_small.csv"))
        startswith(l, "#") && continue
        f = split(l, ',')
        d[(f[1], f[2], f[3])] = [sc_num(strip(x)) for x in f[4:end] if !isempty(strip(x))]
    end
    d
end
# fixtures_small_info.csv: run,kind,name,value
const SC_INFO = let d = Dict{Tuple{String,String,String}, String}()
    for (i, l) in enumerate(eachline(joinpath(SC_DIR, "fixtures_small_info.csv")))
        (startswith(l, "#") || startswith(l, "run,kind")) && continue
        f = split(l, ','; limit = 4)
        d[(f[1], f[2], f[3])] = length(f) == 4 ? String(f[4]) : ""
    end
    d
end
sc_fx(run, object, name) = SC_FX[(run, object, name)]
sc_info(run, kind, name) = SC_INFO[(run, kind, name)]

const SC_TMP = mktempdir()
let
    for f in readdir(SC_DIR)
        any(endswith(f, e) for e in (".mod", ".inc", ".csv", ".m", ".mat", ".xlsx")) || continue
        f in ("make_fixtures.m",) && continue
        startswith(f, "fixtures") && continue
        cp(joinpath(SC_DIR, f), joinpath(SC_TMP, f))
    end
    P = joinpath(SC_DIR, "..")
    for f in (joinpath(P, "sw2007", "sw2007_common.inc"), joinpath(P, "sw2007", "usmodel_data.csv"),
              joinpath(P, "occbin_nkm", "NKM_common.inc"), joinpath(P, "fs2000_likelihood", "fs2000_data.csv"))
        cp(f, joinpath(SC_TMP, basename(f)); force = true)
    end
end

# runs a .mod of this folder; (context, nothing) or (nothing, error message)
function sc_run(case)
    try
        ctx = redirect_stdout(devnull) do
            cd(() -> dynare(joinpath(SC_TMP, case * ".mod"), "stoponerror"), SC_TMP)
        end
        return ctx, nothing
    catch e
        return nothing, sprint(showerror, e)
    end
end

sc_statement(case, name) =
    only(s for s in JSON.parsefile(joinpath(SC_TMP, case, "model", "json", "modfile.json"))["statements"]
         if s["statementName"] == name)

function sc_report(case, what, g)
    @printf("  %-22s %-34s gap %.1e\n", case, what, g)
    return g
end

# M_.endo_histval and M_.exo_histval rows of a run against Dynare.jl's
function sc_histval_check(ctx, case)
    endo = Dynare.get_endogenous(ctx.symboltable)
    exo = Dynare.get_exogenous(ctx.symboltable)
    eh = Dynare.endo_histval(ctx)
    xh = Dynare.exo_histval(ctx)
    @test size(eh, 1) == length(endo)
    @test size(xh, 1) == length(exo)
    g = 0.0
    for (i, v) in enumerate(endo)
        g = max(g, sc_gap(eh[i, :], sc_fx(case, "endo_histval", v)))
    end
    for (i, v) in enumerate(exo)
        g = max(g, sc_gap(xh[i, :], sc_fx(case, "exo_histval", v)))
    end
    @test sc_report(case, "endo_histval, exo_histval", g) <= SC_TOL
end

function sc_forecast_check(ctx, case)
    fr = Dynare.forecast_results(ctx)
    @test fr isa Dynare.ForecastResults
    fr === nothing && return
    g = 0.0
    n = 0
    for v in fr.variables
        haskey(SC_FX, (case, "forecast.Mean", v)) || continue
        g = max(g, sc_gap(fr.Mean[v], sc_fx(case, "forecast.Mean", v)))
        n += 1
    end
    @test n == count(k -> k[1] == case && k[2] == "forecast.Mean", keys(SC_FX))
    @test sc_report(case, "forecast Mean", g) <= SC_TOL
end

function sc_ep_check(ctx, case, datafile, nobs)
    D = Dynare
    ep = ctx.work.estimated_parameters
    perm = D.matlab_parameter_order(ep)
    names = D.matlab_parameter_name.(D.get_parameter_names(ep))[perm]
    # MATLAB's names, "stderr e_a stderr e_m alp ..." in the info file
    tokens = split(sc_info(case, "field", "bayestopt_.name"))
    mnames = String[]
    i = 1
    while i <= length(tokens)
        if tokens[i] == "stderr"
            push!(mnames, "stderr " * tokens[i + 1]); i += 2
        else
            push!(mnames, tokens[i]); i += 1
        end
    end
    @test names == mnames
    counts = sc_fx(case, "nvx_nvn_np", "counts")   # nvx nvn np ncx ncn
    types = ep.parametertype[perm]
    @test count(t -> t == D.EstSDShock, types) == counts[1]
    @test count(t -> t == D.EstSDMeasurement, types) == counts[2]
    @test count(t -> t == D.EstParameter, types) == counts[3]
    np = length(names)
    b = sc_fx(case, "point", "prior_bounds_lb_ub_used")
    g = max(sc_gap(ep.lower_bound[perm], b[1:np]), sc_gap(ep.upper_bound[perm], b[np+1:end]))
    @test sc_report(case, "bounds (prior and given)", g) <= SC_TOL
    # prior means (bayestopt_.p1) and standard deviations (p2, where finite)
    p1 = sc_fx(case, "bayestopt_.p1", "all")
    p2 = sc_fx(case, "bayestopt_.p2", "all")
    pr = ep.prior[perm]
    g = max(sc_gap(D.Distributions.mean.(pr), p1),
            maximum(isfinite(p2[k]) ? sc_gap(D.Distributions.std(pr[k]), p2[k]) : 0.0 for k in 1:np))
    @test sc_report(case, "prior mean, std", g) <= SC_TOL
    # the starting point, the log prior and minus the log posterior kernel there
    x0 = sc_fx(case, "point", "xparam1")
    θ0 = D.get_initial_value_or_mean(context = ctx)
    @test sc_report(case, "starting point", sc_gap(θ0[perm], x0)) <= SC_TOL
    θ = x0[invperm(perm)]
    varobs = ctx.work.observed_variables
    obs = D.get_transposed_data!(ctx, joinpath(SC_TMP, datafile), D.EstimationOptions().data, varobs,
                                 D.Undated(typemin(Int)), D.Undated(typemin(Int)), nobs)
    lp = D.logpriordensity(θ, ep)
    ll = D.loglikelihood(θ, ctx, obs, D.SSWs(ctx, obs, varobs))
    @test sc_report(case, "log prior", sc_gap(lp, only(sc_fx(case, "point", "log_prior")))) <= SC_TOL
    g = sc_report(case, "minus log posterior kernel",
                  sc_gap(-(lp + ll), only(sc_fx(case, "point", "minus_log_posterior_kernel"))))
    # the ep_fs fixtures were made with MATLAB's default riccati_tol = 1e-6 (make_fixtures.m sets no
    # riccati_tol), with which MATLAB's Kalman filter switches to its steady state on fs2000;
    # Dynare.jl's default is the same since 2026-12-22 (the ep_fs_remove and ep_fs_both gaps were
    # 6.3e-8 and 1.1e-9 with the full filter)
    @test g <= SC_TOL

end

@testset "small commands (MATLAB Dynare 7.2 parity)" begin
    D = Dynare

    # ------------------------------------------------------------------------------------------
    @testset "dsample" begin
        for (case, smpl) in (("dsample_b", [1, 10]), ("dsample_c", [10, 20]))
            ctx, err = sc_run(case)
            @test err === nothing
            err === nothing || (println(case, ": ", first(err, 300)); continue)
            @test ctx.workspaces[:dsample] == Int.(sc_fx(case, "options_.smpl", "value"))
            # dyn2vec's periods of oo_.endo_simul (MATLAB's simulation put in place of Julia's)
            ss = ctx.results.model_results[1].stoch_simul
            @test size(ss.endo_simul) == (3, Int(sc_num(sc_info(case, "option", "periods"))))
            ss.endo_simul[1, :] .= sc_fx(case, "endo_simul", "x_full")
            g = sc_gap(D.dyn2vec(ctx, "x"), sc_fx(case, "dyn2vec", "x"))
            @test sc_report(case, "dyn2vec", g) <= SC_TOL
        end
        for case in ("dsample_err", "dsample_err2")
            ctx, err = sc_run(case)
            @test err !== nothing && occursin(sc_info(case, "error", "dynare"), err)
        end
    end

    # ------------------------------------------------------------------------------------------
    @testset "set_dynare_seed" begin
        draws = Dict{String, Vector{Float64}}()
        for case in ("seed_5", "seed_12345", "seed_default", "seed_clock", "seed_mcg16807", "seed_mlfg6331_64",
                     "seed_mrg32k3a", "seed_mt19937ar", "seed_shr3cong", "seed_swb2712", "seed_after_reset")
            ctx, err = sc_run(case)
            @test err === nothing
            err === nothing || (println(case, ": ", first(err, 300)); continue)
            draws[case] = randn(5)
            st = ctx.workspaces[:dynare_random_streams]
            @test st.algo == sc_info(case, "option", "algo")
            # the clock seed is not reproducible: only its range
            case == "seed_clock" ? (@test 0 <= st.seed < 2^32) : (@test st.seed == parse(Int, sc_info(case, "option", "seed")))
        end
        # 'reset' rewinds: the draws after it are those after set_dynare_seed(5) (MATLAB: difference 0)
        @test draws["seed_after_reset"] == draws["seed_5"]
        # same seed, same draws; another seed or algorithm, other draws (as MATLAB)
        @test draws["seed_default"] == (Random.seed!(0); randn(5))
        @test draws["seed_5"] != draws["seed_12345"]
        @test allunique([draws["seed_$a"] for a in ("mcg16807", "mlfg6331_64", "mrg32k3a", "mt19937ar", "shr3cong", "swb2712")])
        @test draws["seed_mt19937ar"] != draws["seed_default"]
        # MATLAB resets its stream (seed 0) at the start of every run (global_initialization.m), so
        # seed_none = seed_default; so does Dynare.jl (parser), whatever was drawn before the run
        Random.seed!(99); randn(7)
        ctx, err = sc_run("seed_none")
        @test err === nothing
        @test randn(5) == draws["seed_default"]
        err === nothing && @test ctx.workspaces[:dynare_random_streams] == Dynare.DynareRandomStreams("mt19937ar", 0)
        # a bad algorithm: MATLAB's error (its message is blank)
        ctx, err = sc_run("seed_err_algo")
        @test err !== nothing && occursin("set_dynare_seed", err)
        # simulations after set_dynare_seed are reproducible
        for case in ("seed_5_sim", "seed_mrg32k3a_sim")
            ctx1, err1 = sc_run(case)
            ctx2, err2 = sc_run(case)
            @test err1 === nothing && err2 === nothing
            err1 === nothing && err2 === nothing || continue
            s1 = ctx1.results.model_results[1].stoch_simul
            s2 = ctx2.results.model_results[1].stoch_simul
            @test size(s1.endo_simul, 2) == length(sc_fx(case, "endo_simul", "x"))
            @test s1.exo_simul == s2.exo_simul
            @test s1.endo_simul == s2.endo_simul
        end
        # without set_dynare_seed: two runs of the same file give the same simulation, whatever was
        # drawn before and between them (reproducibility in Dynare.jl, not a parity check: MATLAB's
        # draws can't be reproduced), and the draws are those of set_dynare_seed('default')
        write(joinpath(SC_TMP, "seed_rerun_sim.mod"), """
              @#include "small2_common.inc"
              stoch_simul(order=1, periods=12, drop=0, irf=0, nograph);
              """)
        write(joinpath(SC_TMP, "seed_rerun_sim_default.mod"), """
              @#include "small2_common.inc"
              set_dynare_seed('default');
              stoch_simul(order=1, periods=12, drop=0, irf=0, nograph);
              """)
        Random.seed!(1); randn(3)
        ctx1, err1 = sc_run("seed_rerun_sim")
        ctx5, err5 = sc_run("seed_5_sim")
        randn(11)
        ctx2, err2 = sc_run("seed_rerun_sim")
        ctxd, errd = sc_run("seed_rerun_sim_default")
        @test err1 === nothing && err2 === nothing && err5 === nothing && errd === nothing
        if err1 === nothing && err2 === nothing && err5 === nothing && errd === nothing
            s1, s2, s5, sd = (c.results.model_results[1].stoch_simul for c in (ctx1, ctx2, ctx5, ctxd))
            @test size(s1.exo_simul, 1) == 12
            @test s1.exo_simul == s2.exo_simul && s1.endo_simul == s2.endo_simul
            @test s1.exo_simul == sd.exo_simul && s1.endo_simul == sd.endo_simul
            @test s1.exo_simul != s5.exo_simul
        end
        # extended_path: MATLAB resets the stream to seed 0 at every extended_path command
        # (ep/extended_path_initialization.m, Dynare 7.2, lines 97-100), whatever set_dynare_seed
        # says, so its shocks are always those of seed 0; so does Dynare.jl (the values of the
        # draws are Julia's, not MATLAB's: compared run to run, not with a fixture)
        for (name, seedline) in (("seed_ep_none", ""), ("seed_ep_5", "set_dynare_seed(5);\n"))
            write(joinpath(SC_TMP, name * ".mod"), """
                  @#include "small2_common.inc"
                  $(seedline)extended_path(periods=6, solver_periods=20);
                  """)
        end
        Random.seed!(3); randn(4)
        ctxa, erra = sc_run("seed_ep_none")
        ctxb, errb = sc_run("seed_ep_5")
        @test erra === nothing && errb === nothing
        if erra === nothing && errb === nothing
            ea, eb = (c.workspaces[:extended_path] for c in (ctxa, ctxb))
            @test ea.status && eb.status
            @test any(!=(0), ea.exo_simul)
            @test ea.exo_simul == eb.exo_simul && ea.endo_simul == eb.endo_simul
            # the recorded streams are those of set_dynare_seed(5): MATLAB discards the return value
            @test ctxb.workspaces[:dynare_random_streams] == Dynare.DynareRandomStreams("mt19937ar", 5)
            # called again on the context: the same shocks again
            Random.seed!(8)
            res = Dynare.extended_path_simulation!(ctxa; periods = 6, solver_periods = 20)
            @test res.exo_simul == ea.exo_simul
        end
    end

    # ------------------------------------------------------------------------------------------
    @testset "histval" begin
        for case in ("hv_a", "hv_b", "hv_c", "hv_expr")
            ctx, err = sc_run(case)
            @test err === nothing
            err === nothing || (println(case, ": ", first(err, 300)); continue)
            sc_histval_check(ctx, case)
            sc_forecast_check(ctx, case)
        end
        ctx, err = sc_run("hv_none")
        @test err === nothing
        if err === nothing
            @test isempty(D.endo_histval(ctx))
            sc_forecast_check(ctx, "hv_none")
        end
        # the simulation of stoch_simul starts from the histval point: replay with MATLAB's shocks
        ctx, err = sc_run("hv_sim")
        @test err === nothing
        if err === nothing
            sc_histval_check(ctx, "hv_sim")
            st = sc_statement("hv_sim", "stoch_simul")
            X = reshape(sc_fx("hv_sim", "exo_simul", "e"), :, 1)
            redirect_stdout(devnull) do
                D.stoch_simul_core!(ctx, D.DynamicWs(ctx), D.StochSimulOptions(st["options"]); exo_simul = X)
            end
            ss = ctx.results.model_results[1].stoch_simul
            endo = D.get_endogenous(ctx.symboltable)
            g = maximum(sc_gap(ss.endo_simul[i, :], sc_fx("hv_sim", "endo_simul", v)) for (i, v) in enumerate(endo))
            @test sc_report("hv_sim", "endo_simul (MATLAB's shocks)", g) <= SC_TOL
        end
        # perfect foresight: histval gives the initial column
        for case in ("hv_pf", "hvf_pf")
            ctx, err = sc_run(case)
            @test err === nothing
            err === nothing || (println(case, ": ", first(err, 300)); continue)
            sc_histval_check(ctx, case)
            res = D.deterministic_simulation(ctx)
            endo = D.get_endogenous(ctx.symboltable)
            g = maximum(sc_gap(res.endo_simul[i, :], sc_fx(case, "endo_simul", v)) for (i, v) in enumerate(endo))
            g = max(g, sc_gap(res.exo_simul[:, 1], sc_fx(case, "exo_simul", "e")))
            @test sc_report(case, "endo_simul, exo_simul", g) <= SC_TOL
        end
    end

    # ------------------------------------------------------------------------------------------
    @testset "histval_file" begin
        for case in ("hvf_csv_nodates", "hvf_csv_dates", "hvf_m", "hvf_mat", "hvf_first_sim", "hvf_last_obs",
                     "hvf_two_rows", "hvf_no_first_obs", "hvf_filename", "hvf_nkm")
            ctx, err = sc_run(case)
            @test err === nothing
            err === nothing || (println(case, ": ", first(err, 300)); continue)
            sc_histval_check(ctx, case)
            sc_forecast_check(ctx, case)
        end
        # spreadsheets: no reader among Dynare.jl's dependencies (MATLAB reads hv.xlsx)
        ctx, err = sc_run("hvf_xlsx")
        @test err !== nothing && occursin("spreadsheet", err)
        @test_broken err === nothing
        for (case, words) in (("hvf_err_missing", "some variables are missing"),
                              ("hvf_err_first_obs", "first_obs = 9 is larger than the number of observations in the data file (5)"))
            @test occursin(words, sc_info(case, "error", "dynare"))
            ctx, err = sc_run(case)
            @test err !== nothing && occursin(words, err)
        end
    end

    # ------------------------------------------------------------------------------------------
    @testset "smoother2histval after an MCMC, model with an auxiliary variable (s2h_*)" begin
        # PYDYNARE_TRIAGE.md #266 (README.md, fixtures_s2h.csv from make_s2h_fixtures.m). After an
        # MCMC, MATLAB's posterior smoothed variables are the original endogenous variables only
        # (prior_posterior_statistics.m:118-120), so smoother2histval warns and leaves the auxiliary
        # variable (w(-2)) at its steady state; after the classical smoother it copies its smoothed
        # value. w and z are observed without measurement error, so their smoothed values (and the
        # auxiliary variable's, w in the period before) are the data, the same in every draw and at
        # every mode, and the steady state does not depend on the estimated parameters: every entry
        # compared below is independent of the MCMC draws and of the mode search.
        fx = CSV.File(joinpath(SC_DIR, "fixtures_s2h.csv"); comment = "#", stringtype = String)
        val(run, q, name) = only(r.value for r in fx if r.run == run && r.quantity == q && coalesce(r.name, "") == name)
        for run in ("s2h_mcmc", "s2h_mode")
            @testset "$run" begin
                ctx = nothing
                err = nothing
                logs = Test.collect_test_logs(; min_level = Base.CoreLogging.Warn) do
                    ctx, err = sc_run(run)
                end[1]
                @test err === nothing
                err === nothing || (println(run, ": ", first(err, 400)); continue)
                warned = any(l -> occursin("smoothed values have not been computed for all endogenous", string(l.message)), logs)
                @test warned == (val(run, "warning", "") == 1)
                endo = String.(Dynare.get_endogenous(ctx.symboltable))
                eh = Dynare.endo_histval(ctx)
                @test size(eh, 2) == Int(val(run, "maximum_lag", ""))
                ys = ctx.results.model_results[1].trends.endogenous_steady_state
                g = 0.0
                for (i, v) in enumerate(endo)
                    @test ys[i] == val(run, "steady_state", v)
                    g = max(g, sc_gap(eh[i, end], val(run, "endo_histval", v)))
                end
                # the auxiliary variable: at its steady state after the MCMC, at its smoothed value
                # (w in the period before, observed) after the classical smoother
                k = findfirst(startswith("AUX"), endo)
                @test (eh[k, end] == ys[k]) == (run == "s2h_mcmc")
                @test sc_report(run, "endo_histval", g) <= SC_TOL
            end
        end
    end

    # ------------------------------------------------------------------------------------------
    @testset "estimated_params_bounds, estimated_params_remove" begin
        for (case, datafile, nobs) in (("ep_fs_base", "fs2000_data.csv", 192), ("ep_fs_bounds", "fs2000_data.csv", 192),
                                       ("ep_fs_remove", "fs2000_data.csv", 192), ("ep_fs_both", "fs2000_data.csv", 192),
                                       ("ep_sw_base", "usmodel_data.csv", 0), ("ep_sw_bounds_remove", "usmodel_data.csv", 0))
            @testset "$case" begin
                ctx, err = sc_run(case)
                @test err === nothing
                err === nothing && sc_ep_check(ctx, case, datafile, nobs)
                err === nothing || println(case, ": ", first(err, 300))
            end
        end
        ctx, err = sc_run("ep_fs_err_remove")
        @test err !== nothing && occursin(sc_info("ep_fs_err_remove", "error", "dynare"), err)
    end
    # ------------------------------------------------------------------------------------------
    @testset "resid" begin
        for case in ("resid_ok", "resid_wrong", "resid_wrong_nz", "resid_wrong_partial", "fs_resid")
            ctx, err = sc_run(case)
            @test err === nothing
            err === nothing || (println(case, ": ", first(err, 300)); continue)
            z = ctx.workspaces[:resid]
            zm = sc_fx(case, "resid_z", "all_equations")
            tol0 = sc_num(sc_info(case, "option", "solve_tolf")) / 100
            @test length(z) == length(zm)
            # MATLAB prints a residual below solve_tolf/100 as 0: such residuals are compared that way
            g = maximum(abs(zm[i]) < tol0 ? (abs(z[i]) < tol0 ? 0.0 : Inf) : sc_gap(z[i], zm[i]) for i in eachindex(zm))
            @test sc_report(case, "residuals", g) <= SC_TOL
            ys, _ = D.current_steady_state(ctx)
            no = ctx.models[1].original_endogenous_nbr
            g = sc_gap(ys[1:no], sc_fx(case, "steady_state", "all_endo_declaration_order")[1:no])
            @test sc_report(case, "steady state after resid", g) <= SC_TOL
            # non_zero stays set for the rest of the run
            @test get(ctx.workspaces, :steady_non_zero, false) == (sc_info(case, "option", "steady_non_zero") == "1")
        end
    end
end
