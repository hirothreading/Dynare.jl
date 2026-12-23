# Parity test of the fixes of the local patches of the Dynare 7.2 install that Dynare.jl implements
# (README.md here): the rejection of implausible OccBin PKF likelihoods (local patch of
# estimation/dsge_likelihood.m) against MATLAB with the patch, and its switch to stock Dynare 7.2
# against MATLAB with the stock files; the scalar error code of the OccBin solver inside the PKF
# update (local patch of +occbin/solver.m). The mh_recover cases (local patch of
# posterior_sampler_core.m) are in ../mcmc_options/test_mcmc_options.jl.
using Dynare
using CSV
using Test

const LOCAL_FIXES_DIR = @__DIR__
const LOCAL_FIXES_NKM = joinpath(LOCAL_FIXES_DIR, "..", "occbin_nkm")

include(joinpath(LOCAL_FIXES_DIR, "..", "measured_noise.jl"))

# Points listed as ill conditioned (the measured-noise criterion, ../measured_noise.jl): stock MATLAB's
# own objective moves there by more than the plain tolerance allows when the parameters are nudged
# by 1e-13 relative (move measured by make_trap_noise.m with the stock files, trap_noise.csv). One
# shock standard deviation is 1000 times smaller than at the mode-file point: the forecast-error
# variance is ill conditioned (cond(F_t) up to 4.8e8 at sigz_x0.001, 3.8e5 at sigs_x0.001, 2.3e7 at
# sigi_x0.001, against at most 290 at the mode-file point; stock_trace.csv), and the
# filtered states, then the likelihood contributions (up to 9e6 a period), amplify rounding from
# one period to the next. The regimes are those of MATLAB in every period (stock_trace.csv), and
# Dynare.jl's own objective moves as much under the same perturbations (README.md). Measured moves
# (M4, MATLAB R2026a, stock files, 2026-12-23): sigz_x0.001 1.08e6 (objective 6.19e7), sigs_x0.001
# 0.90 (6.73e7), sigi_x0.001 737 (1.14e8); bounds 10 move + 1e-9 max(1, |MATLAB|): 1.08e7 (0.17
# relative: the check asserts little there), 9.1, 7.4e3.
const STOCK_ILL_CONDITIONED = ["sigz_x0.001", "sigs_x0.001", "sigi_x0.001"]
# Points where the regime of every period is compared with stock_trace.csv. Not sigz_x0.001: there the
# regime history itself moves under the perturbations of the noise measurement (Dynare.jl: 12, 0, 3
# and 3 of the 120 periods change in its 4 perturbed runs; README.md).
const STOCK_REGIMES_COMPARED = ["mode_file_point", "sigs_x0.001", "sigi_x0.001"]

@testset "Local patches of Dynare 7.2: fixes in Dynare.jl" begin
    D = Dynare
    fx = CSV.File(joinpath(LOCAL_FIXES_DIR, "fixtures_trap.csv"); comment = "#", stringtype = String)
    value(point, quantity, name = "") =
        only(r.value for r in fx if r.point == point && r.quantity == quantity && coalesce(r.name, "") == name)
    points = unique([r.point for r in fx])
    noise = Dict(r.point => r for r in CSV.File(joinpath(LOCAL_FIXES_DIR, "trap_noise.csv"); comment = "#", stringtype = String))
    tr = CSV.File(joinpath(LOCAL_FIXES_DIR, "stock_trace.csv"); comment = "#", stringtype = String,
                  types = Dict(:value => Float64))
    # the noise and the trace must come from the machine of the fixtures (MATLAB differs in the last bits between platforms)
    @test measured_noise_machine(joinpath(LOCAL_FIXES_DIR, "trap_noise.csv")) ==
          measured_noise_machine(joinpath(LOCAL_FIXES_DIR, "fixtures_trap.csv")) ==
          measured_noise_machine(joinpath(LOCAL_FIXES_DIR, "stock_trace.csv")) !== nothing
    @test sort(collect(keys(noise))) == sort(points)
    mktempdir() do dir
        for file in ("NKM_common.inc", "nkm_data.csv", "nkm_pkf.mod")
            cp(joinpath(LOCAL_FIXES_NKM, file), joinpath(dir, file))
        end
        modfile = joinpath(dir, "nkm_pkf.mod")
        write(modfile, replace(read(modfile, String), r"estimation\([^;]*\);" => ""))
        context = cd(() -> dynare(modfile, "stoponerror"), dir)
        @test context.work.occbin.likelihood_trap          # the fix is on by default
        ep = context.work.estimated_parameters
        names = D.get_parameter_names(ep)
        varobs = context.work.observed_variables
        observations = D.get_transposed_data!(context, joinpath(dir, "nkm_data.csv"), D.EstimationOptions().data,
                                              varobs, D.Undated(typemin(Int)), D.Undated(typemin(Int)), 120)
        f = D.newrat_objective(context, observations, varobs)
        posterior = D.DSGELogPosteriorDensity(context, observations, varobs)

        # dsge_likelihood.m: with the OccBin likelihood, |likelihood| > 1e7 is a rejection
        # (fval = Inf, info(1) = 50, info(4) = 0.1) with the patch, a finite value with info = 0
        # in stock Dynare 7.2. Stock: |Julia - MATLAB| <= 1e-9 max(1, |MATLAB|), codes equal.
        @testset "rejection of implausible PKF likelihoods: $point" for point in points
            θ = [value(point, "param", n) for n in names]
            @test value(point, "in_bounds") == 1
            stock = value(point, "stock_fval")
            big = abs(stock) > 1e7       # the objective is minus log likelihood minus log prior
            # patched MATLAB (the default of Dynare.jl)
            D.set_occbin_likelihood_trap!(context, true)
            fv, info1, info4, _ = f(θ)
            @test info1 == value(point, "patched_info1")
            @test info4 == value(point, "patched_info4")
            if isinf(value(point, "patched_fval"))
                @test big
                @test fv == Inf
                @test info1 == 50 && info4 == 0.1
                @test posterior(θ) == -Inf                                     # MCMC, Hessian
                @test D.occbin_pkf_loglikelihood(θ, context, observations) == -Inf
            else
                @test !big
                @test abs(fv - value(point, "patched_fval")) <= 1e-9 * max(1, abs(value(point, "patched_fval")))
            end
            # stock Dynare 7.2 (the switch off)
            D.set_occbin_likelihood_trap!(context, false)
            fv, info1, info4, _ = f(θ)
            @test info1 == value(point, "stock_info1") == 0
            @test isfinite(fv) && (abs(fv) > 1e7) == big
            fp = -posterior(θ)
            @test fp == fv                     # the MCMC's log posterior is the same value
            D.set_occbin_likelihood_trap!(context, true)
            # the keyword overrides the setting
            loglik = D.occbin_pkf_loglikelihood(θ, context, observations; likelihood_trap = false)
            @test -(loglik + D.logpriordensity(θ, ep)) == fv
            if point in STOCK_ILL_CONDITIONED
                n = noise[point]
                @test n.objective == stock        # the noise was measured at this point's objective
                @test n.status == "ok"
                c = measured_noise_check("$point: stock objective", fv, stock, n.move)
                @test c.listable
                @test c.ok
            else
                @test abs(fv - stock) <= 1e-9 * max(1, abs(stock))
            end
            if point in STOCK_REGIMES_COMPARED
                _, trace = D.occbin_pkf_loglikelihood(θ, context, observations; likelihood_trap = false, trace = true)
                rows = [r for r in tr if coalesce(r.point, "") == point]
                @test length(trace.lik) == maximum(coalesce(r.period, 0) for r in rows if r.quantity == "lik")
                regimes_ok = true
                for t in eachindex(trace.lik)
                    regime = sort([r for r in rows if coalesce(r.period, 0) == t && r.quantity == "regime_1"], by = r -> r.col)
                    start = sort([r for r in rows if coalesce(r.period, 0) == t && r.quantity == "regimestart_1"], by = r -> r.col)
                    regimes_ok &= trace.regimes[t].regime[1] == [r.value == 1 for r in regime] &&
                                  trace.regimes[t].regimestart[1] == [Int(r.value) for r in start]
                end
                @test regimes_ok
            end
        end
        @test count(p -> isinf(value(p, "patched_fval")), points) == 3

        # initial_estimation_checks with the patch: info 50 at the starting point is MATLAB's error
        θ = [value("sigz_x0.001", "param", n) for n in names]
        @test_throws ErrorException D.initial_estimation_checks(context, θ, observations, varobs)
        D.set_occbin_likelihood_trap!(context, false)
        @test D.initial_estimation_checks(context, θ, observations, varobs) === nothing
        D.set_occbin_likelihood_trap!(context, true)

        # the switch in a .mod file (a native statement)
        write(modfile, read(modfile, String) * "\noptions_.occbin.likelihood.trap = false;\n")
        context2 = cd(() -> dynare(modfile, "stoponerror"), dir)
        @test !context2.work.occbin.likelihood_trap
        @test_throws ErrorException D.set_occbin_likelihood_trap!(context2, "options_.occbin.likelihood.trap = 2;")
        D.set_occbin_likelihood_trap!(context2, "options_.occbin.likelihood.trap = 1;")
        @test context2.work.occbin.likelihood_trap
    end

    # +occbin/solver.m: stock 7.2 returns resol's info vector, e.g. [24 NaN] (MATLAB with gbar =
    # NaN, fixtures_solver_flag.csv), and `if info` in kalman_update_engine.m then raises "NaN values
    # cannot be converted to logicals"; with the patch the first element, and the failed update
    # ends in an infinite likelihood (dsge_likelihood's info 320). Dynare.jl's error codes are
    # integers: the update engine with failing updates returns the code and Inf, no exception.
    @testset "solver error code inside the PKF update" begin
        sf = CSV.File(joinpath(LOCAL_FIXES_DIR, "fixtures_solver_flag.csv"); comment = "#", stringtype = String)
        flag(side, q) = only(r.value for r in sf if r.side == side && r.quantity == q)
        @test flag("stock", "error_flag_length") == 2 && isnan(flag("stock", "error_flag_2"))
        @test flag("stock", "if_error_flag_raises") == 1
        @test flag("patched", "error_flag_length") == 1 && flag("patched", "if_error_flag_raises") == 0
        code = Int(flag("patched", "error_flag_1"))
        @test code == flag("stock", "error_flag_1")
        base = D.occbin_base_regime(1)
        attempts = Ref(0)
        failing = (regimes0, guess) -> (attempts[] += 1;
                                        (a = fill(NaN, 2, 2), regimes = [base, base, base], error_flag = code, lik = Inf))
        for previous in ([base, base], [D.OccbinRegime([[true, false]], [[1, 3]]), base])
            attempts[] = 0
            res, error_flag, lik = D.occbin_kalman_update_engine_core(failing, previous)
            @test error_flag == code
            @test lik == Inf
            @test attempts[] > 1        # the fallbacks ran (second attempt, brute-force guesses)
        end
    end
end
