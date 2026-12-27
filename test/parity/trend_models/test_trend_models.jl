# Parity test: models with a stochastic trend with drift (test/models/stochastic_trend_drift*) against
# MATLAB Dynare 7.2: steady with nocheck, stoch_simul with a unit root, calib_smoother with trends and
# the diffuse filter. Fixtures, what MATLAB does with each file and the Dynare.jl twins: README.md here
# (made by make_fixtures.m, run_matlab.sh). The .mod files run through dynare() in a temporary folder.
using Dynare
using Dynare.Printf: @printf
using Test
include(joinpath(@__DIR__, "..", "preprocessor_binary.jl"))   # PP_72, PP_JULIA_SYNTAX

const TM_DIR = @__DIR__
const TM_TOL = 1e-9     # |Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)

function tm_read_values(path)
    fx = Dict{Tuple{String, String, String}, Vector{Float64}}()
    for line in eachline(path)
        startswith(line, "#") && continue
        f = split(line, ',')
        fx[(String(f[1]), String(f[2]), String(f[3]))] = parse.(Float64, f[4:end])
    end
    return fx
end

function tm_read_info(path)
    rows = NamedTuple{(:run, :kind, :name, :value), NTuple{4, String}}[]
    for line in eachline(path)
        (startswith(line, "#") || startswith(line, "run,kind")) && continue
        f = split(line, ','; limit = 4)
        push!(rows, (run = String(f[1]), kind = String(f[2]), name = String(f[3]), value = length(f) > 3 ? String(f[4]) : ""))
    end
    return rows
end

const TM_FX = tm_read_values(joinpath(TM_DIR, "fixtures_tm.csv"))
const TM_INFO = tm_read_info(joinpath(TM_DIR, "fixtures_tm_info.csv"))

tm_info(run, kind, name) = [r.value for r in TM_INFO if r.run == run && r.kind == kind && r.name == name]
tm_gap(a, b) = maximum(abs(x - y) / max(1.0, abs(y)) for (x, y) in zip(a, b); init = 0.0)

# runs a .mod of this folder in a temporary copy of it; returns the context or the exception
function tm_run(modfile)
    tmp = mktempdir()
    for f in readdir(TM_DIR)
        (endswith(f, ".mod") || f == "data.csv") && cp(joinpath(TM_DIR, f), joinpath(tmp, f))
    end
    return cd(tmp) do
        try
            dynare(modfile, "stoponerror")
        catch e
            e
        end
    end
end

const TM_ENDO = ["y", "ygap", "ypot", "infl", "r"]
const TM_EXO = ["eg", "ep"]

# steady state and decision rules (rows in declaration order; columns: MATLAB's state variables,
# shocks) against MATLAB's run `run`
function tm_check_solution(context, run)
    m = context.models[1]
    results = context.results.model_results[1]
    st = context.symboltable
    @testset "steady state" begin
        ys = results.trends.endogenous_steady_state
        gap = tm_gap([ys[st[v].orderintype] for v in TM_ENDO], [TM_FX[(run, "steady_state", v)][1] for v in TM_ENDO])
        @printf("  %-20s steady state: gap %.2e\n", run, gap)
        @test gap <= TM_TOL
    end
    @testset "decision rules" begin
        lre = results.linearrationalexpectations
        states = split(tm_info(run, "dr", "state_variables")[1])
        # Julia's g1_1 columns: the backward state variables m.i_bkwrd_b (declaration indices)
        cols = [findfirst(==(st[String(s)].orderintype), m.i_bkwrd_b) for s in states]
        gx = gu = 0.0
        for v in TM_ENDO
            i = st[v].orderintype
            gx = max(gx, tm_gap(lre.g1_1[i, cols], TM_FX[(run, "ghx", v)]))
            gu = max(gu, tm_gap(lre.g1_2[i, :], TM_FX[(run, "ghu", v)]))
        end
        @printf("  %-20s ghx gap %.2e, ghu gap %.2e\n", run, gx, gu)
        @test gx <= TM_TOL
        @test gu <= TM_TOL
    end
end

# smoothed and updated variables, smoothed shocks (the first period on its own), trends and constants
# `broken_shocks`: two observed variables and one unit root, so Finf is singular and
# KalmanFilterTools takes its univariate diffuse step, whose shocks of the diffuse periods were
# computed from the wrong r before the fork revision f88a02f (README.md): period 2 is printed
# with Julia's period 1 for the record, and tested.
# `ypot_trend`: the Dynare.jl files with `deterministic_trends; y (g); ypot (g);`: Dynare.jl adds the
# trend to the unobserved ypot too, MATLAB's twin (observation_trends on y) doesn't; the expected ypot
# is MATLAB's plus MATLAB's trend of y (oo_.Smoother.Trend.y), the trend coefficients of y and ypot
# MATLAB's coefficient of y.
function tm_check_smoother(context, run; broken_shocks = false, ypot_trend = false)
    results = context.results.model_results[1]
    s = results.estimation.smoother
    ci = results.estimation.calib_smoother
    first_obs = parse(Int, tm_info(run, "option", "first_obs")[1])
    nobs = parse(Int, tm_info(run, "option", "nobs")[1])
    @test ci.first_obs == first_obs
    @test ci.nobs == nobs
    @test size(s.smoothed_variables, 1) == nobs
    for (object, names, julia) in (("SmoothedVariables", TM_ENDO, v -> s.smoothed_variables[:, findfirst(==(v), s.endogenous_names)]),
                                   ("UpdatedVariables", TM_ENDO, v -> s.updated_variables[:, findfirst(==(v), s.endogenous_names)]),
                                   ("SmoothedShocks", TM_EXO, v -> s.smoothed_shocks[:, findfirst(==(v), s.exogenous_names)]))
        @testset "$object" begin
            for v in names
                x = julia(v)
                ref = TM_FX[(run, object, v)]
                if ypot_trend && v == "ypot" && object != "SmoothedShocks"
                    ref = ref .+ TM_FX[(run, "Smoother.Trend", "y")]
                end
                gap = tm_gap(x, ref)
                @printf("  %-20s %-18s %-5s gap %.2e (period 1: %.2e, periods 3 to end: %.2e)\n", run, object, v, gap,
                        tm_gap(x[1:1], ref[1:1]), tm_gap(x[3:end], ref[3:end]))
                if broken_shocks && object == "SmoothedShocks"
                    # with KalmanFilterTools a8f919e: gap 0.93 (eg) and 1.0 (ep) in period 2
                    @test tm_gap(x[2:2], ref[2:2]) <= TM_TOL
                    @test tm_gap(x[3:end], ref[3:end]) <= TM_TOL
                    @printf("  %-20s %-18s %-5s period 2: Julia %.6g, MATLAB %.6g; Julia's period 1: %.6g\n",
                            run, object, v, x[2], ref[2], x[1])
                else
                    @test gap <= TM_TOL
                end
                # the first period on its own (the shock of period 1 comes from r_0)
                @test tm_gap(x[1:1], ref[1:1]) <= TM_TOL
            end
        end
    end
    @testset "trend, constant, steady state" begin
        coeffs = copy(TM_FX[(run, "Smoother.TrendCoeffs", "all_endo_in_declaration_order")])
        ypot_trend && (coeffs[findfirst(==("ypot"), s.endogenous_names)] = coeffs[findfirst(==("y"), s.endogenous_names)])
        @test tm_gap(ci.trend_coeffs, coeffs) <= TM_TOL
        @test tm_gap(ci.steady_state, TM_FX[(run, "Smoother.SteadyState", "all_endo_in_declaration_order")]) <= TM_TOL
        names = s.endogenous_names
        for (j, v) in enumerate(names)
            # MATLAB's oo_.Smoother.Trend: the trend of the observed variables, zeros for the others
            if v in s.observed_names
                @test tm_gap(ci.trend_coeffs[j] .* (first_obs:(first_obs + nobs - 1)), TM_FX[(run, "Smoother.Trend", v)]) <= TM_TOL
            elseif !(ypot_trend && v == "ypot")
                @test tm_gap(ci.trend_coeffs[j] .* (first_obs:(first_obs + nobs - 1)), TM_FX[(run, "Smoother.Trend", v)]) <= TM_TOL
            end
            @test tm_gap(fill(ci.constant[j], nobs), TM_FX[(run, "Smoother.Constant", v)]) <= TM_TOL
        end
    end
end

@testset verbose = true "trend models (MATLAB Dynare 7.2)" begin
    @testset "steady without a steady_state_model block: no solution, as MATLAB" begin
        # MATLAB: "Impossible to find the steady state (the sum of squared residuals of the static
        # equations is 4.0000) ..." (the static ypot equation has the residual -g everywhere)
        for run in ("calib1_noblock", "calib1_matlab_noblock", "trend1_noblock")
            msg = tm_info(run, "error", "dynare")
            @test length(msg) == 1
            m = match(r"sum of squared residuals of the static equations is ([0-9.]+)", msg[1])
            e = tm_run(run * ".mod")
            @test e isa Dynare.DynareSteadyStateError
            if e isa Dynare.DynareSteadyStateError
                # the message (with MATLAB's sum of squares) and the residual of each equation
                @test occursin("Impossible to find the steady state (the sum of squared residuals of the static equations is $(m[1]))", e.message)
                for line in tm_info(run, "message", "log")
                    r = match(r"Equation number (\d+): \w+\s*:\s*(\S+)", line)
                    r === nothing && continue
                    @test abs(e.residuals[parse(Int, r[1])] - parse(Float64, r[2])) <= 1e-6   # MATLAB prints 6 decimals
                end
            end
        end
    end

    @testset "trend1_matlab: steady(nocheck) with a block, stoch_simul with a unit root" begin
        context = tm_run("trend1_matlab.mod")
        @test context isa Dynare.Context
        context isa Dynare.Context && tm_check_solution(context, "trend1_matlab")
    end

    @testset "trend1_jl_orig: trend1.mod (Dynare.jl syntax) with a steady_state_model block" begin
        context = tm_run("trend1_jl_orig.mod")
        if !PP_JULIA_SYNTAX
            # stoch_simul(nonstationary) is Julia-only syntax (DynarePreprocessor_jll's own commit
            # 7d3a9984): the 7.2 preprocessor (DYNARE_PREPROCESSOR) rejects it, with its message
            @test_broken context isa Dynare.Context
            @test occursin("syntax error", pp_last_error_message()) && occursin("DYNARE_PREPROCESSOR", pp_last_error_message())
        else
        @test context isa Dynare.Context
        context isa Dynare.Context && tm_check_solution(context, "trend1_matlab")
        end
    end

    @testset "calib1_jl_orig: calib1.mod (Dynare.jl syntax, no diffuse_filter) with a steady_state_model block" begin
        context = tm_run("calib1_jl_orig.mod")
        if !PP_JULIA_SYNTAX
            # stoch_simul(nonstationary): Julia-only syntax, rejected by the 7.2 preprocessor
            @test_broken context isa Dynare.Context
            @test occursin("syntax error", pp_last_error_message()) && occursin("DYNARE_PREPROCESSOR", pp_last_error_message())
        else
        @test context isa Dynare.Context
        end
        if context isa Dynare.Context
            tm_check_solution(context, "calib1_matlab_2obs")
            tm_check_smoother(context, "calib1_matlab_2obs"; broken_shocks = true, ypot_trend = true)
        end
    end

    @testset "calib1_matlab.mod unchanged: observation_trends, diffuse filter, one observed variable" begin
        context = tm_run("calib1_matlab.mod")
        @test context isa Dynare.Context
        if context isa Dynare.Context
            tm_check_solution(context, "calib1_matlab")
            tm_check_smoother(context, "calib1_matlab")
        end
    end

    @testset "calib1_matlab_2obs.mod unchanged: observation_trends, two observed variables" begin
        context = tm_run("calib1_matlab_2obs.mod")
        @test context isa Dynare.Context
        if context isa Dynare.Context
            tm_check_solution(context, "calib1_matlab_2obs")
            tm_check_smoother(context, "calib1_matlab_2obs"; broken_shocks = true)
        end
    end

    @testset "calib1_jl: calib_smoother, diffuse filter, one observed variable" begin
        context = tm_run("calib1_jl.mod")
        @test context isa Dynare.Context
        if context isa Dynare.Context
            tm_check_solution(context, "calib1_matlab")
            tm_check_smoother(context, "calib1_matlab")
        end
    end

    @testset "calib1_jl_2obs: calib_smoother, diffuse filter, two observed variables" begin
        # MATLAB switches to the univariate diffuse smoother (fewer unit roots than observed variables)
        @test any(occursin("Switching to univariate filter", l) for l in tm_info("calib1_matlab_2obs", "message", "log"))
        context = tm_run("calib1_jl_2obs.mod")
        @test context isa Dynare.Context
        if context isa Dynare.Context
            tm_check_solution(context, "calib1_matlab_2obs")
            tm_check_smoother(context, "calib1_matlab_2obs"; broken_shocks = true)
        end
    end
end
