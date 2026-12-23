# Parity test: deterministic exogenous variables (varexo_det) at order 2 against MATLAB Dynare 7.2
# (fixtures, models and MATLAB's behaviour: README.md here). stoch_simul's decision rule (ghx, ghu,
# ghxx, ghxu, ghuu, ghs2 and the varexo_det terms ghud, ghxud, ghuud, ghudud), its theoretical moments,
# the forecast (Mean; the simulated bands replayed with MATLAB's stored standard normal draws) and
# MATLAB's errors.
#
# Tolerance: |Julia - MATLAB| <= 1e-9 max(1, |MATLAB|) for every number.
using Dynare
using Test
using Dynare.Printf: @printf

const XD_DIR = @__DIR__
const XD_TOL = 1e-9

# NaN where MATLAB has NaN (the theoretical moments of a model with a unit root) counts as equal
xd_gap(j, m) = (j == m || (isnan(j) && isnan(m))) ? 0.0 : isnan(j - m) ? Inf : abs(j - m) / max(1.0, abs(m))
xd_gap(j::AbstractVector, m::AbstractVector) = length(j) == length(m) ? maximum(xd_gap.(j, m); init = 0.0) : Inf
xd_num(s) = s == "NaN" ? NaN : s == "Inf" ? Inf : s == "-Inf" ? -Inf : parse(Float64, s)

function xd_read(file)
    d = Dict{Tuple{String,String,String}, Vector{Float64}}()
    for l in eachline(joinpath(XD_DIR, file))
        startswith(l, "#") && continue
        f = split(l, ',')
        @assert !haskey(d, (f[1], f[2], f[3]))
        d[(f[1], f[2], f[3])] = [xd_num(strip(x)) for x in f[4:end] if !isempty(strip(x))]
    end
    return d
end
const XD_DR = xd_read("fixtures_dr.csv")
const XD_FX = xd_read("fixtures_forecast.csv")
const XD_INFO = let d = Dict{Tuple{String,String,String}, String}()
    for l in eachline(joinpath(XD_DIR, "fixtures_info.csv"))
        (startswith(l, "#") || startswith(l, "run,kind")) && continue
        f = split(l, ','; limit = 4)
        d[(f[1], f[2], f[3])] = length(f) == 4 ? String(f[4]) : ""
    end
    d
end
# the standard normal draws of the simulated bands: run => [randn(nxs, sim_horizon) per replication]
const XD_DRAWS = let d = Dict{String, Vector{Vector{Float64}}}()
    for l in eachline(joinpath(XD_DIR, "fixtures_draws.csv"))
        startswith(l, "#") && continue
        f = split(l, ',')
        v = get!(d, String(f[1]), Vector{Vector{Float64}}())
        @assert parse(Int, f[2]) == length(v) + 1
        push!(v, [xd_num(x) for x in f[3:end]])
    end
    d
end
xd_info(run, kind, name) = XD_INFO[(run, kind, name)]
xd_int(run, name) = parse(Int, xd_info(run, "option", name))

const XD_TMP = mktempdir()
for f in readdir(XD_DIR)
    (endswith(f, ".mod") || endswith(f, ".inc")) && cp(joinpath(XD_DIR, f), joinpath(XD_TMP, f))
end
# the runs that stop at forecast in MATLAB, without their forecast command (the decision rule and the
# moments of stoch_simul are compared on these)
for case in ("o2_det1_pruning", "small_det_o2")
    src = read(joinpath(XD_DIR, case * ".mod"), String)
    write(joinpath(XD_TMP, case * "_ss.mod"), join(filter(l -> !startswith(l, "forecast"), split(src, '\n')), '\n'))
end

function xd_run(case)
    try
        ctx = redirect_stdout(devnull) do
            cd(() -> dynare(joinpath(XD_TMP, case * ".mod"), "stoponerror"), XD_TMP)
        end
        return ctx, nothing
    catch e
        return nothing, sprint(showerror, e)
    end
end

function xd_report(case, what, g)
    @printf("  %-18s %-34s gap %.1e\n", case, what, g)
    return g
end

# a matrix against the fixture rows (run, obj, 1..rows)
function xd_matrix_gap(case, obj, A)
    g = 0.0
    for i in axes(A, 1)
        key = (case, obj, string(i))
        g = max(g, haskey(XD_DR, key) ? xd_gap(A[i, :], XD_DR[key]) : Inf)
    end
    # no extra rows in the fixtures
    haskey(XD_DR, (case, obj, string(size(A, 1) + 1))) && (g = Inf)
    return g
end

# oo_.dr of stoch_simul and its theoretical moments
function xd_check_dr(ctx, case; fixture = case)
    ss = ctx.results.model_results[1].stoch_simul
    dr = ss.dr
    @test dr.order_var == Int.(XD_DR[(fixture, "order_var", "0")])
    @test [dr.nstatic, dr.npred, dr.nboth, dr.nfwrd] == Int.(XD_DR[(fixture, "counts", "0")])
    @test dr.exo_det_length == Int(only(XD_DR[(fixture, "exo_det_length", "0")]))
    @test xd_report(case, "ys", xd_gap(dr.ys, XD_DR[(fixture, "ys", "0")])) <= XD_TOL
    xds = ctx.results.model_results[1].trends.exogenous_det_steady_state
    @test xd_report(case, "exo_det_steady_state", xd_gap(xds, XD_DR[(fixture, "exo_det_steady_state", "0")])) <= XD_TOL
    for obj in ("ghx", "ghu", "ghxx", "ghxu", "ghuu")
        if haskey(XD_DR, (fixture, obj, "1"))
            @test xd_report(case, obj, xd_matrix_gap(fixture, obj, getfield(dr, Symbol(obj)))) <= XD_TOL
        else
            @test isempty(getfield(dr, Symbol(obj)))
        end
    end
    if haskey(XD_DR, (fixture, "ghs2", "0"))
        @test xd_report(case, "ghs2", xd_gap(dr.ghs2, XD_DR[(fixture, "ghs2", "0")])) <= XD_TOL
    else
        @test isempty(dr.ghs2)
    end
    for obj in ("ghud", "ghxud", "ghuud")
        A = getfield(dr, Symbol(obj))
        key = (fixture, "option", "numel_$obj")
        if haskey(XD_INFO, key)
            @test length(A) == parse(Int, XD_INFO[key])
            g = 0.0
            for k in eachindex(A)
                g = max(g, xd_matrix_gap(fixture, "$(obj)_$k", A[k]))
            end
            @test xd_report(case, obj, g) <= XD_TOL
        else
            @test isempty(A)
        end
    end
    if haskey(XD_INFO, (fixture, "option", "size_ghudud"))
        C = dr.ghudud
        @test collect(size(C)) == parse.(Int, split(XD_INFO[(fixture, "option", "size_ghudud")]))
        g = 0.0
        for j in axes(C, 1), i in axes(C, 2)
            if haskey(XD_DR, (fixture, "ghudud_$(j)_$(i)", "1"))
                g = max(g, xd_matrix_gap(fixture, "ghudud_$(j)_$(i)", C[j, i]))
            else
                g = max(g, isempty(C[j, i]) ? 0.0 : Inf)   # MATLAB's empty cells (j > i)
            end
        end
        @test xd_report(case, "ghudud", g) <= XD_TOL
    else
        @test isempty(dr.ghudud)
    end
    # theoretical moments of stoch_simul (oo_.mean, oo_.var: original endogenous variables)
    if haskey(XD_DR, (fixture, "mean", "0"))
        tm = ss.theoretical_moments
        @test xd_report(case, "theoretical mean", xd_gap(tm.mean, XD_DR[(fixture, "mean", "0")])) <= XD_TOL
        nv = length(XD_DR[(fixture, "mean", "0")])
        g = size(tm.var, 1) == nv ? maximum(xd_gap(tm.var[i, :], XD_DR[(fixture, "var", string(i))]) for i in 1:nv) : Inf
        @test xd_report(case, "theoretical variance", g) <= XD_TOL
    end
    return dr
end

# oo_.forecast: Mean of the run (zero shocks), bands replayed with MATLAB's draws, Exogenous
function xd_check_forecast(ctx, case; mean_fixture = case)
    D = Dynare
    fr = D.forecast_results(ctx)
    @test fr isa D.ForecastResults
    fr isa D.ForecastResults || return
    @test fr.order == 2
    horizon = xd_int(case, "horizon")
    @test fr.horizon == horizon
    @test fr.conf_sig == xd_num(xd_info(case, "option", "conf_sig"))
    for obj in ("Mean", "HPDinf", "HPDsup", "Exogenous")
        @test sort(collect(keys(getfield(fr, Symbol(obj))))) == sort(split(xd_info(case, "field", obj)))
    end
    @test isempty(fr.HPDinf_ME)
    g = maximum(xd_gap(fr.Mean[v], XD_FX[(mean_fixture, "Mean", v)]) for v in keys(fr.Mean))
    @test xd_report(case, "Mean" * (mean_fixture == case ? "" : " (vs $mean_fixture)"), g) <= XD_TOL
    g = maximum(xd_gap(fr.Exogenous[v], XD_FX[(case, "Exogenous", v)]) for v in keys(fr.Exogenous))
    @test xd_report(case, "Exogenous", g) <= XD_TOL
    # replay of the simulated bands
    nxs = xd_int(case, "nxs")
    Tsim = xd_int(case, "sim_horizon")
    draws = [reshape(z, nxs, Tsim) for z in XD_DRAWS[case]]
    @test length(draws) == D.FORECAST_REPLIC == xd_int(case, "forecast_replic")
    ss = ctx.results.model_results[1].stoch_simul
    X = D.forecast_exo_det_simul(ctx, xd_int(case, "periods"), horizon)
    @test size(X, 1) - ctx.models[1].maximum_lag == Tsim
    fr2 = D.forecast_core(ctx, ss.dr, fr.initial_value, horizon, fr.variables, fr.conf_sig, 2, false;
                          draws = draws, exo_det_simul = X)
    @test fr2.Mean == fr.Mean
    for obj in ("HPDinf", "HPDsup")
        g = maximum(xd_gap(getfield(fr2, Symbol(obj))[v], XD_FX[(case, obj, v)]) for v in fr.variables)
        @test xd_report(case, obj * " (replayed)", g) <= XD_TOL
    end
    return fr
end

@testset "varexo_det at order 2 (MATLAB Dynare 7.2 parity)" begin
    @testset "stoch_simul and forecast" begin
        # o2_det1: one varexo_det, shocks in periods 1, 2, 4; o2_det1_short: horizon 2 < exo_det_length,
        # conf_sig = 0.8; o2_det2: two varexo_det, a deterministic shock on the stochastic e in period
        # 7 (exo_det_length 7), a cross term of e and tau; o2_aux: auxiliary variables (z(-2), c(+2))
        # o2_noshock: no deterministic shock (exo_det_length = 0, one cell of each varexo_det term)
        for case in ("o2_det1", "o2_det1_short", "o2_det2", "o2_aux", "o2_noshock")
            ctx, err = xd_run(case)
            @test err === nothing
            err === nothing || (println(case, ": ", first(err, 600)); continue)
            xd_check_dr(ctx, case)
            xd_check_forecast(ctx, case)
        end
    end

    @testset "forecast with a variable list (DYNARE_BUGS.md #368)" begin
        # MATLAB's order-2 Mean of the i-th listed variable is the path of the i-th declared variable
        # (simult_varexo_det.m doesn't select the listed variables at order 2); the bands are right.
        # The fixtures themselves show it: o2_det1_list's Mean of k is o2_det1's Mean of y
        @test XD_FX[("o2_det1_list", "Mean", "k")] == XD_FX[("o2_det1", "Mean", "y")]
        @test XD_FX[("o2_det1_list", "HPDinf", "k")] == XD_FX[("o2_det1", "HPDinf", "k")]
        ctx, err = xd_run("o2_det1_list")
        @test err === nothing
        if err === nothing
            xd_check_dr(ctx, "o2_det1_list")
            # Dynare.jl stores each variable's own path: o2_det1's Mean (the same model and horizon)
            fr = xd_check_forecast(ctx, "o2_det1_list"; mean_fixture = "o2_det1")
            @test fr.variables == ["k", "c", "y"]
            # MATLAB's mislabelled Mean is not reproduced (Known discrepancies of PORTING_STATUS.md)
            @test_broken maximum(xd_gap(fr.Mean[v], XD_FX[("o2_det1_list", "Mean", v)]) for v in fr.variables) <= XD_TOL
        else
            println("o2_det1_list: ", first(err, 600))
        end
    end

    @testset "pruning: stoch_simul runs, forecast stops" begin
        ctx, err = xd_run("o2_det1_pruning_ss")
        @test err === nothing
        if err === nothing
            @test ctx.results.model_results[1].stoch_simul.pruning
            xd_check_dr(ctx, "o2_det1_pruning"; fixture = "o2_det1_pruning")
        else
            println("o2_det1_pruning_ss: ", first(err, 600))
        end
        ctx, err = xd_run("o2_det1_pruning")
        @test err !== nothing && occursin(xd_info("o2_det1_pruning", "error", "forecast"), err)
    end

    @testset "order 3 and k_order_solver: MATLAB's error (DYNARE_BUGS.md #959)" begin
        # order 3, order 2 with k_order_solver, order 1 with k_order_solver, and order 3 on the linear
        # model (MATLAB falls back to order 1 and calls k_order_pert at order 1: the same error)
        for case in ("o2_det1_o3", "o2_det1_korder", "o2_det1_o1_korder", "small_det_o3")
            ctx, err = xd_run(case)
            @test err !== nothing && occursin(xd_info(case, "error", "stoch_simul"), err)
        end
    end

    @testset "linear model: order 1 fallback, forecast stops" begin
        # MATLAB: stoch_simul warns and solves at order 1 (zero Hessian), oo_.dr has ghud only;
        # forecast then simulates at options_.order = 2 and stops (Unrecognized field name "ghs2")
        @test occursin("using order = 1 because Hessian is equal to zero", xd_info("small_det_o2", "warning", "lastwarn"))
        ctx, err = xd_run("small_det_o2_ss")
        @test err === nothing
        if err === nothing
            ss = ctx.results.model_results[1].stoch_simul
            @test ss.order == 1 && ss.options_order == 2
            xd_check_dr(ctx, "small_det_o2")
        else
            println("small_det_o2_ss: ", first(err, 600))
        end
        @test haskey(XD_INFO, ("small_det_o2", "error", "forecast"))
        ctx, err = xd_run("small_det_o2")
        @test err !== nothing && occursin("MATLAB Dynare 7.2 stops here too", err)
    end

    @testset "order-2 simulation and IRFs with varexo_det run (smoke test)" begin
        # moments, IRFs and simulations ignore varexo_det in MATLAB (only simult_varexo_det.m and
        # stochastic_solvers.m read ghxud, ghuud, ghudud); random draws: not compared
        src = read(joinpath(XD_DIR, "o2_det1.mod"), String)
        src = replace(src, "stoch_simul(order=2, irf=0, nograph);" => "stoch_simul(order=2, periods=200, irf=4, nograph);")
        src = join(filter(l -> !startswith(l, "forecast") && !startswith(l, "set_dynare_seed"), split(src, '\n')), '\n')
        write(joinpath(XD_TMP, "o2_det1_sim.mod"), src)
        ctx, err = xd_run("o2_det1_sim")
        @test err === nothing
        err === nothing || println("o2_det1_sim: ", first(err, 600))
        if err === nothing
            ss = ctx.results.model_results[1].stoch_simul
            @test size(ss.endo_simul, 2) == 200 || size(ss.endo_simul, 1) == 200
        end
    end
end
