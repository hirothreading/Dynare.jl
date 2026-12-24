# Parity test: estimation options of Smets and Wouters (2007) against MATLAB Dynare 7.2 (fixtures
# and how they were made: README.md here): the original set-up (sw2007_original.mod: presample = 4,
# lik_init = 2, prefilter = 0), its log likelihood at three points and its smoother at the mode
# file. Tolerance: |Julia - MATLAB| <= 1e-9 max(1, |MATLAB|).
using Dynare
using CSV
using LinearAlgebra
using Dynare.Printf: @sprintf, @printf   # Printf is not a test dependency
using Test

const SW2007_OPTIONS_DIR = @__DIR__

sw2007_options_fixture(file) = CSV.File(joinpath(SW2007_OPTIONS_DIR, file); comment = "#", stringtype = String,
                                        types = Dict(:value => Float64, :name => String, :name2 => String), validate = false)
sw2007_options_gap(julia, matlab) = abs(julia - matlab) / max(1.0, abs(matlab))

function sw2007_options_error(f)
    try
        f()
    catch e
        return sprint(showerror, e)
    end
    return nothing
end

@testset "Smets and Wouters (2007): estimation options (MATLAB Dynare 7.2)" begin
    D = Dynare
    gap = sw2007_options_gap
    mktempdir() do tmp
        for f in ("sw2007_common.inc", "sw2007_original.mod", "usmodel_data.csv", "usmodel_mode.mat")
            cp(joinpath(SW2007_OPTIONS_DIR, f), joinpath(tmp, f))
        end
        run(name) = cd(() -> dynare(joinpath(tmp, name * ".mod"), "stoponerror"), tmp)
        original = read(joinpath(tmp, "sw2007_original.mod"), String)

        # ------------------------------------------------------------------------------------------
        @testset "sw2007_original.mod: presample = 4, lik_init = 2, prefilter = 0" begin
            fl = sw2007_options_fixture("fixtures_likelihood.csv")
            fp = sw2007_options_fixture("fixtures_points.csv")
            fx = sw2007_options_fixture("fixtures_smoother_original.csv")
            lik(point, quantity) = only(r.value for r in fl if r.setup == "original" && r.point == point && r.quantity == quantity)

            # the whole file runs, with its last command shock_decomposition y (ported 2026-12-20;
            # this test expected "Unrecognized statement" before); its values are compared with
            # MATLAB's in test_sw2007.jl
            let full = run("sw2007_original")
                sd = full.results.model_results[1].estimation.shock_decomposition
                @test sd !== nothing && size(sd.shock_decomposition, 2) == length(sd.exogenous_names) + 2
                @test size(sd.shock_decomposition, 3) == 230
            end
            write(joinpath(tmp, "sw2007_original_estimation.mod"), replace(original, "shock_decomposition y;" => ""))
            context = run("sw2007_original_estimation")
            results = context.results.model_results[1]
            @test context.work.likelihood == D.LikelihoodOptions(presample = 4, lik_init = 2)
            ep = context.work.estimated_parameters
            names = D.matlab_parameter_name.(D.get_parameter_names(ep))
            point(p) = [only(r.value for r in fp if r.point == p && r.name == n) for n in names]
            @test collect(Float64, results.estimation.posterior_mode) == point("mode_file")
            g = gap(results.estimation.marginal_density["LaplaceApproximation"], lik("mode_file", "laplace"))
            @printf("  %-34s gap %.1e\n", "Laplace approximation", g)
            @test g <= 1e-9

            varobs = context.work.observed_variables
            observations = D.get_transposed_data!(context, joinpath(tmp, "usmodel_data.csv"), D.EstimationOptions().data,
                                                  varobs, D.Undated(typemin(Int)), D.Undated(typemin(Int)), 230)
            ssws = D.SSWs(context, observations, varobs)
            @testset "log likelihood at $p" for p in ("mode_file", "initial_values", "prior_mean")
                θ = point(p)
                logprior = D.logpriordensity(θ, ep)
                # loglik: MATLAB's default riccati_tol (make_fixtures.m: dsge_likelihood with options_),
                # Dynare.jl's default; loglik_full: options_full.riccati_tol = -1, set the same way here
                # (equal on SW2007: no switch within 230 periods at 1e-6)
                default_options = context.work.likelihood
                D.set_riccati_tol!(context, -1)
                loglik_full = D.loglikelihood(θ, context, observations, ssws)
                context.work.likelihood = default_options
                loglik = D.loglikelihood(θ, context, observations, ssws)
                gaps = (prior = gap(logprior, lik(p, "logprior")), loglik = gap(loglik, lik(p, "loglik")),
                        logpost = gap(logprior + loglik, lik(p, "logpost")), loglik_full = gap(loglik_full, lik(p, "loglik_full")),
                        logpost_full = gap(logprior + loglik_full, lik(p, "logpost_full")))
                @printf("  %-34s gaps prior %.1e, loglik %.1e, posterior %.1e (full filter %.1e, %.1e)\n", p, gaps.prior,
                        gaps.loglik, gaps.logpost, gaps.loglik_full, gaps.logpost_full)
                @test gaps.prior <= 1e-9
                @test gaps.loglik <= 1e-9
                @test gaps.logpost <= 1e-9
                @test gaps.loglik_full <= 1e-9
                @test gaps.logpost_full <= 1e-9
            end

            @testset "smoother at the mode file" begin
                s = results.estimation.smoother
                idx = Dict(n => i for (i, n) in enumerate(s.endogenous_names))
                xidx = Dict(n => i for (i, n) in enumerate(s.exogenous_names))
                gaps = Dict{String, Float64}()
                for r in fx
                    f = r.field
                    v = f == "SmoothedVariables" ? s.smoothed_variables[r.period, idx[r.name]] :
                        f == "UpdatedVariables" ? s.updated_variables[r.period, idx[r.name]] :
                        f == "SmoothedShocks" ? s.smoothed_shocks[r.period, xidx[r.name]] :
                        error("unexpected field $f")
                    gaps[f] = max(get(gaps, f, 0.0), gap(v, r.value))
                end
                @test Set(keys(gaps)) == Set(["SmoothedVariables", "UpdatedVariables", "SmoothedShocks"])
                for (f, g) in sort(collect(gaps))
                    @printf("  %-34s gap %.1e\n", f, g)
                    @test g <= 1e-9
                end
            end
        end

        # ------------------------------------------------------------------------------------------
        @testset "options that raise an error" begin
            # lik_init 4 and 5 are ported (2026-12-24, ../lik_init45); on this model the Riccati equation of lik_init = 4 has
            # no stabilizing solution: the likelihood switches to lik_init = 1, the smoother stops, as MATLAB's would.
            # prefilter = 1 is ported (2026-12-21,
            # ../estimation_options2): on this model, whose observed variables have a non-zero
            # steady state, it raises MATLAB's own error (fixture sw_pref_error there). lik_init = 3
            # (the diffuse filter) runs since its smoother was ported (2026-12-21,
            # ../estimation_options3): see the testset below
            for (opt, expected) in ("lik_init=4" => "the smoother with lik_init = 4: the Riccati equation can't be solved",
                                    "prefilter=1" => "The option \"prefilter\" is inconsistent with the non-zero mean measurement equations in the model.")
                name = "sw2007_" * replace(opt, "=" => "_")
                key = startswith(opt, "lik_init") ? "lik_init=2" : "prefilter=0"
                write(joinpath(tmp, name * ".mod"), replace(original, key => opt, "shock_decomposition y;" => ""))
                msg = sw2007_options_error(() -> run(name))
                @test msg !== nothing && occursin(expected, msg)
            end
        end

        # ------------------------------------------------------------------------------------------
        @testset "lik_init = 3: the smoother of the diffuse filter on this stationary model" begin
            # compute_Pinf_Pstar.m gives Pinf = 0 and Pstar = the unconditional variance: the smoothed
            # variables are those of lik_init = 1 (presample doesn't change the smoother), MATLAB's
            # fixtures_smoother_default.csv at the same mode-file point
            write(joinpath(tmp, "sw2007_lik_init_3.mod"), replace(original, "lik_init=2" => "lik_init=3", "shock_decomposition y;" => ""))
            context = run("sw2007_lik_init_3")
            results = context.results.model_results[1]
            @test results.estimation.smoother_info.kalman_algo == 3
            s = results.estimation.smoother
            fd = sw2007_options_fixture("fixtures_smoother_default.csv")
            idx = Dict(n => i for (i, n) in enumerate(s.endogenous_names))
            xidx = Dict(n => i for (i, n) in enumerate(s.exogenous_names))
            g = 0.0
            for r in fd
                v = r.field == "SmoothedVariables" ? s.smoothed_variables[r.period, idx[r.name]] :
                    r.field == "UpdatedVariables" ? s.updated_variables[r.period, idx[r.name]] :
                    r.field == "SmoothedShocks" ? s.smoothed_shocks[r.period, xidx[r.name]] : continue
                g = max(g, gap(v, r.value))
            end
            @printf("  %-34s gap %.1e\n", "lik_init = 3 smoother vs lik_init = 1", g)
            @test g <= 1e-9
        end
    end
end
