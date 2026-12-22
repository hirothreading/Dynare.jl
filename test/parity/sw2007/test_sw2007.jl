# Parity test: Smets and Wouters (2007) against MATLAB Dynare 7.2 (fixtures and how they were made:
# README.md here). Three parts: the default estimation set-up (sw2007_default.mod), the first-order
# solution (sw2007_stoch_simul.mod) and the original estimation options (sw2007_original.mod: the
# options Dynare.jl does not support yet must raise "not supported yet", so that this test tells when
# that changes).
#
# Tolerances (a gap is |Julia - MATLAB| / max(1, |MATLAB|)):
#   - 1e-9 for every deterministic quantity: log likelihood, log prior, log posterior, Laplace
#     approximation, steady state, smoother output, decision rules, IRFs;
#   - 1e-6 was allowed for the theoretical moments (they come from a Lyapunov solver in both
#     programs) but was not needed: all gaps are below 1e-11. The measured gaps are printed.
# A comparison that fails because Dynare.jl differs from MATLAB is written as @test_broken with the
# measured gap in a comment; nothing is loosened to get green.
using Dynare
using CSV
using LinearAlgebra
using Dynare.Printf: @sprintf, @printf   # Printf is not a test dependency
using Test

const SW2007_DIR = @__DIR__
const SW2007_TOL = 1e-9

read_sw2007_fixture(file) = CSV.File(joinpath(SW2007_DIR, file); comment = "#", stringtype = String,
                                     types = Dict(:value => Float64))

# the log likelihood at θ with Dynare.jl's default riccati_tol (MATLAB's default 1e-6: make_fixtures.m's
# `loglik`, dsge_likelihood with options_) and with riccati_tol = -1 (its `loglik_full`,
# options_full.riccati_tol = -1, the full Kalman filter in every period), in that order; the last
# evaluation is the default one. On SW2007 the two are equal (no switch within 230 periods at 1e-6).
function sw2007_loglik_default_full(θ, context, observations, ssws)
    D = Dynare
    default_options = context.work.likelihood
    D.set_riccati_tol!(context, -1)
    full = D.loglikelihood(θ, context, observations, ssws)
    context.work.likelihood = default_options
    return D.loglikelihood(θ, context, observations, ssws), full
end

# Runs a .mod file from `tmp` once as `dynare(modfile, "stoponerror")`.
sw2007_dynare(tmp, modname) = cd(() -> dynare(joinpath(tmp, modname * ".mod"), "stoponerror"), tmp)

function sw2007_copy(tmp, files)
    for f in files
        cp(joinpath(SW2007_DIR, f), joinpath(tmp, f))
    end
end

# the message of the error `f` raises (nothing if it doesn't)
function sw2007_error_message(f)
    try
        f()
    catch e
        return sprint(showerror, e)
    end
    return nothing
end

gap(julia, matlab) = abs(julia - matlab) / max(1.0, abs(matlab))

# max gap per smoother field between a D.SmootherResults and the fixture rows `fx`
function sw2007_smoother_gaps(s, fx)
    idx = Dict(n => i for (i, n) in enumerate(s.endogenous_names))
    xidx = Dict(n => i for (i, n) in enumerate(s.exogenous_names))
    gaps = Dict{String, Float64}()
    for r in fx
        f = r.field
        v = f == "SmoothedVariables" ? s.smoothed_variables[r.period, idx[r.name]] :
            f == "UpdatedVariables" ? s.updated_variables[r.period, idx[r.name]] :
            f == "FilteredVariables" ? s.filtered_variables[r.period, idx[r.name]] :
            f == "SmoothedShocks" ? s.smoothed_shocks[r.period, xidx[r.name]] :
            f == "FilteredVariablesKStepAhead" ?
                s.filtered_variables_k_step_ahead[findfirst(==(r.step), s.filter_step_ahead), idx[r.name], r.period] :
            f == "State_uncertainty" ? s.state_uncertainty[idx[r.name], idx[r.name2], r.period] :
            error("unexpected fixture field $f")
        gaps[f] = max(get(gaps, f, 0.0), gap(v, r.value))
    end
    return gaps
end

@testset "Smets and Wouters (2007) parity (MATLAB Dynare 7.2)" begin
    D = Dynare
    mktempdir() do tmp
        sw2007_copy(tmp, ["sw2007_common.inc", "sw2007_default.mod", "sw2007_original.mod", "sw2007_stoch_simul.mod",
                          "usmodel_data.csv", "usmodel_mode.mat"])

        # ------------------------------------------------------------------------------------------
        @testset "sw2007_default.mod: estimation at the mode file, default filter" begin
            fl = read_sw2007_fixture("fixtures_likelihood.csv")
            fp = read_sw2007_fixture("fixtures_points.csv")
            fs = read_sw2007_fixture("fixtures_steady_state.csv")
            fx = CSV.File(joinpath(SW2007_DIR, "fixtures_smoother_default.csv"); comment = "#", stringtype = String,
                          types = Dict(:value => Float64, :name => String, :name2 => String))
            lik(point, quantity) = only(r.value for r in fl if r.setup == "default" && r.point == point && r.quantity == quantity)

            context = sw2007_dynare(tmp, "sw2007_default")
            results = context.results.model_results[1]
            ep = context.work.estimated_parameters
            # MATLAB's names: "stderr ea" for Dynare.jl's "Std(ea)"
            names = D.matlab_parameter_name.(D.get_parameter_names(ep))
            varobs = context.work.observed_variables
            @test varobs == ["dy", "dc", "dinve", "labobs", "pinfobs", "dw", "robs"]
            observations = D.get_transposed_data!(context, joinpath(tmp, "usmodel_data.csv"), D.EstimationOptions().data,
                                                  varobs, D.Undated(typemin(Int)), D.Undated(typemin(Int)), 230)
            @test size(observations) == (7, 230)
            point(p) = [only(r.value for r in fp if r.point == p && r.name == n) for n in names]
            @test sort(names) == sort(unique(r.name for r in fp))

            @testset "estimation command at the mode file" begin
                @test collect(Float64, results.estimation.posterior_mode) == point("mode_file")
                laplace = results.estimation.marginal_density["LaplaceApproximation"]
                g = gap(laplace, lik("mode_file", "laplace"))
                @printf("  %-34s gap %.1e\n", "Laplace approximation", g)
                @test g <= SW2007_TOL
            end

            ssws = D.SSWs(context, observations, varobs)
            endogenous = D.get_endogenous(context.symboltable)
            @testset "log likelihood, log prior, log posterior, steady state at $p" for p in ("mode_file", "initial_values", "prior_mean")
                θ = point(p)
                logprior = D.logpriordensity(θ, ep)
                loglik, loglik_full = sw2007_loglik_default_full(θ, context, observations, ssws)
                gaps = (prior = gap(logprior, lik(p, "logprior")),
                        loglik = gap(loglik, lik(p, "loglik")), logpost = gap(logprior + loglik, lik(p, "logpost")),
                        loglik_full = gap(loglik_full, lik(p, "loglik_full")),
                        logpost_full = gap(logprior + loglik_full, lik(p, "logpost_full")))
                @printf("  %-34s gaps prior %.1e, loglik %.1e, posterior %.1e (full filter %.1e, %.1e)\n", p, gaps.prior,
                        gaps.loglik, gaps.logpost, gaps.loglik_full, gaps.logpost_full)
                @test gaps.prior <= SW2007_TOL
                @test gaps.loglik <= SW2007_TOL
                @test gaps.logpost <= SW2007_TOL
                @test gaps.loglik_full <= SW2007_TOL
                @test gaps.logpost_full <= SW2007_TOL
                # loglikelihood has just set the parameters and computed the steady state
                steady_state = results.trends.endogenous_steady_state
                sgap = maximum(gap(steady_state[findfirst(==(r.name), endogenous)], r.value) for r in fs if r.point == p)
                @printf("  %-34s steady state gap %.1e\n", p, sgap)
                @test sgap <= SW2007_TOL
            end

            @testset "smoother at the mode file" begin
                # the fixtures were made with riccati_tol = -1 (make_fixtures.m, a verbatim block in a
                # copy of the .mod); this run has the default: the smoothers never switch to the
                # steady-state filter (DsgeSmoother.m and its Kalman smoothers take no riccati_tol,
                # nor does Dynare.jl's smoother), so the option doesn't enter
                s = results.estimation.smoother
                @test s isa D.SmootherResults
                @test s.filter_step_ahead == [1, 2, 3, 4]
                gaps = sw2007_smoother_gaps(s, fx)
                for f in ("SmoothedVariables", "UpdatedVariables", "FilteredVariables", "FilteredVariablesKStepAhead",
                          "SmoothedShocks", "State_uncertainty")
                    @printf("  %-34s gap %.1e\n", f, gaps[f])
                    @test gaps[f] <= SW2007_TOL
                end
            end
        end

        # ------------------------------------------------------------------------------------------
        @testset "sw2007_stoch_simul.mod: first-order solution at the calibration" begin
            fx = CSV.File(joinpath(SW2007_DIR, "fixtures_stoch_simul.csv"); comment = "#", stringtype = String,
                          types = Dict(:value => Float64, :name => String, :name2 => String, :index => String))
            rows(q) = [r for r in fx if r.quantity == q]
            index(r) = parse(Int, r.index)

            # irf=20 as in the .mod file. (Before the fix in irfs! the run failed with "Column names must
            # be unique": pinf and pinfobs are both 'Inflation'; the tables now use the variables' names.)
            context = sw2007_dynare(tmp, "sw2007_stoch_simul")
            model = context.models[1]
            results = context.results.model_results[1]
            L = results.linearrationalexpectations
            endogenous = D.get_endogenous(context.symboltable)
            exogenous = D.get_exogenous(context.symboltable)
            eidx = Dict(n => i for (i, n) in enumerate(endogenous))
            xidx = Dict(n => i for (i, n) in enumerate(exogenous))
            n = model.endogenous_nbr
            @test model.original_endogenous_nbr == n == 40

            @testset "calibration and steady state" begin
                @test maximum(gap(sqrt(model.Sigma_e[xidx[r.name], xidx[r.name]]), r.value) for r in rows("stderr")) <= SW2007_TOL
                g = maximum(gap(results.trends.endogenous_steady_state[eidx[r.name]], r.value) for r in rows("steady_state"))
                @printf("  %-34s gap %.1e\n", "steady state", g)
                @test g <= SW2007_TOL
            end

            @testset "decision rules" begin
                # MATLAB's rows are in decision-rule order and its columns the state variables
                # (order_var(nstatic+1:nstatic+nspred)); the fixture names both. Dynare.jl's g1_1 has
                # the variables in declaration order and the columns of model.i_bkwrd_b (the variables
                # with a lag), g1_2 the shocks.
                @test model.n_states == 20
                states = Dict(endogenous[i] => k for (k, i) in enumerate(model.i_bkwrd_b))
                @test Set(r.name2 for r in rows("ghx")) == Set(keys(states))
                gx = maximum(gap(L.g1_1[eidx[r.name], states[r.name2]], r.value) for r in rows("ghx"))
                gu = maximum(gap(L.g1_2[eidx[r.name], xidx[r.name2]], r.value) for r in rows("ghu"))
                @printf("  %-34s gap %.1e\n", "ghx", gx)
                @printf("  %-34s gap %.1e\n", "ghu", gu)
                @test gx <= SW2007_TOL
                @test gu <= SW2007_TOL
            end

            @testset "theoretical moments" begin
                V = L.endogenous_variance
                @test all(L.stationary_variables)
                gv = maximum(gap(V[eidx[r.name], eidx[r.name]], r.value) for r in rows("variance"))
                sd = sqrt.(diag(V))
                gc = maximum(gap(V[eidx[r.name], eidx[r.name2]] / (sd[eidx[r.name]] * sd[eidx[r.name2]]), r.value)
                             for r in rows("correlation"))
                @printf("  %-34s gap %.1e\n", "variances", gv)
                @printf("  %-34s gap %.1e\n", "correlations", gc)
                @test gv <= SW2007_TOL
                @test gc <= SW2007_TOL

                # autocorrelations and the variance decomposition are not stored in the results:
                # stoch_simul computes them to display them (display_autocorrelation,
                # display_variance_decomposition), with these calls
                nar = 5
                n1 = count(L.stationary_variables)
                ar = [zeros(n1) for _ in 1:nar]
                S1a = zeros(n1, n)
                S1b = similar(S1a)
                S2 = zeros(n - model.n_bkwrd - model.n_both, n)
                ar = D.LRE.autocorrelation!(ar, L, S1a, S1b, S2, model.i_bkwrd_b, L.stationary_variables)
                ga = maximum(gap(ar[index(r)][eidx[r.name]], r.value) for r in rows("autocorr"))
                @printf("  %-34s gap %.1e\n", "autocorrelations (lags 1 to 5)", ga)
                @test ga <= SW2007_TOL
                lrews = D.LRE.LinearRationalExpectationsWs("GS", model.exogenous_nbr, model.i_fwrd_b, model.i_current,
                                                           model.i_bkwrd_b, model.i_static)
                VD = D.LRE.variance_decomposition(L, lrews, model.Sigma_e, n, model.exogenous_nbr, model.n_bkwrd + model.n_both)
                # Dynare.jl's VD is a fraction of the variance (rows sum to 1) although its display is
                # titled "(in percent)" (src/perturbations.jl display_variance_decomposition); MATLAB's
                # oo_.variance_decomposition is in percent
                @test all(abs.(sum(VD, dims = 2) .- 1) .<= 1e-9)
                gd = maximum(gap(100 * VD[eidx[r.name], xidx[r.name2]], r.value) for r in rows("variance_decomposition"))
                @printf("  %-34s gap %.1e\n", "variance decomposition", gd)
                @test gd <= SW2007_TOL
            end

            @testset "IRFs read from results.irfs" begin
                # results.irfs[shock] is a table of 20 periods x variables (names, since the long names
                # are not unique); kept instead of recomputing the recursion from g1_1/g1_2 here,
                # because this is what the user gets and the decision rules are tested above
                # keys: the shocks' long names (unique in this model); columns: the variables' names
                irfs = results.irfs
                shock_key = Dict(zip(exogenous, Symbol.(D.get_exogenous_longname(context.symboltable))))
                @test Set(keys(irfs)) == Set(values(shock_key))
                @test all(size(t) == (20, 40) for t in values(irfs))
                gi = maximum(gap(irfs[shock_key[r.name2]][index(r), Symbol(r.name)], r.value) for r in rows("irf"))
                @printf("  %-34s gap %.1e\n", "IRFs (20 periods, results.irfs)", gi)
                @test gi <= SW2007_TOL
            end

            @testset "regression: steady state from an empty start vector" begin
                # compute_steady_state! used to start its solver from Vector{Float64}(undef, n)
                # (random memory: the steady state of this model failed at random). Now the vectors are
                # zeros, so the result is the same on every call; five calls from empty vectors
                trends = results.trends
                ss = [r.value for r in rows("steady_state")]
                names = [r.name for r in rows("steady_state")]
                for _ in 1:5
                    trends.endogenous_steady_state = Float64[]
                    trends.exogenous_steady_state = Float64[]
                    D.compute_steady_state!(context)
                    @test all(isfinite, trends.endogenous_steady_state)
                    @test maximum(gap(trends.endogenous_steady_state[eidx[nm]], v) for (nm, v) in zip(names, ss)) <= SW2007_TOL
                    @test trends.exogenous_steady_state == zeros(model.exogenous_nbr)
                end
            end
        end

        # ------------------------------------------------------------------------------------------
        @testset "sw2007_original.mod: presample=4, lik_init=2, prefilter=0" begin
            fl = read_sw2007_fixture("fixtures_likelihood.csv")
            fp = read_sw2007_fixture("fixtures_points.csv")
            fx = CSV.File(joinpath(SW2007_DIR, "fixtures_smoother_original.csv"); comment = "#", stringtype = String,
                          types = Dict(:value => Float64, :name => String, :name2 => String))
            lik(point, quantity) = only(r.value for r in fl if r.setup == "original" && r.point == point && r.quantity == quantity)

            # the whole file, with its last command, shock_decomposition y (ported 2026-12-20; this
            # test expected "Unrecognized statement" before): MATLAB's oo_.shock_decomposition of y
            let context = sw2007_dynare(tmp, "sw2007_original")
                sd = context.results.model_results[1].estimation.shock_decomposition
                fsd = collect(read_sw2007_fixture("fixtures_shock_decomposition.csv"))
                rows = isempty(sd.i_var) ? sd.endogenous_names : sd.endogenous_names[sd.i_var]
                nx = length(sd.exogenous_names)
                component(c) = c == "initial_values" ? nx + 1 : c == "smoothed" ? nx + 2 : findfirst(==(c), sd.exogenous_names)
                g = maximum(gap(sd.shock_decomposition[findfirst(==(r.variable), rows), component(r.component), r.period], r.value)
                            for r in fsd)
                @printf("  %-34s gap %.1e (%d values)\n", "shock_decomposition y", g, length(fsd))
                @test length(fsd) == 9 * 230
                @test g <= SW2007_TOL
            end

            # the same file without that command: Laplace approximation, likelihood and smoother
            write(joinpath(tmp, "sw2007_original_est.mod"),
                  replace(read(joinpath(SW2007_DIR, "sw2007_original.mod"), String), "shock_decomposition y;" => ""))
            context = sw2007_dynare(tmp, "sw2007_original_est")
            results = context.results.model_results[1]
            ep = context.work.estimated_parameters
            names = D.matlab_parameter_name.(D.get_parameter_names(ep))
            varobs = context.work.observed_variables
            observations = D.get_transposed_data!(context, joinpath(tmp, "usmodel_data.csv"), D.EstimationOptions().data,
                                                  varobs, D.Undated(typemin(Int)), D.Undated(typemin(Int)), 230)
            point(p) = [only(r.value for r in fp if r.point == p && r.name == n) for n in names]

            g = gap(results.estimation.marginal_density["LaplaceApproximation"], lik("mode_file", "laplace"))
            @printf("  %-34s gap %.1e\n", "Laplace approximation (original)", g)
            @test g <= SW2007_TOL

            ssws = D.SSWs(context, observations, varobs)
            @testset "log likelihood, log prior, log posterior at $p" for p in ("mode_file", "initial_values", "prior_mean")
                θ = point(p)
                logprior = D.logpriordensity(θ, ep)
                loglik, loglik_full = sw2007_loglik_default_full(θ, context, observations, ssws)
                gaps = (prior = gap(logprior, lik(p, "logprior")),
                        loglik = gap(loglik, lik(p, "loglik")), logpost = gap(logprior + loglik, lik(p, "logpost")),
                        loglik_full = gap(loglik_full, lik(p, "loglik_full")),
                        logpost_full = gap(logprior + loglik_full, lik(p, "logpost_full")))
                @printf("  %-34s gaps prior %.1e, loglik %.1e, posterior %.1e (full filter %.1e, %.1e)\n", p, gaps.prior,
                        gaps.loglik, gaps.logpost, gaps.loglik_full, gaps.logpost_full)
                @test gaps.prior <= SW2007_TOL
                @test gaps.loglik <= SW2007_TOL
                @test gaps.logpost <= SW2007_TOL
                @test gaps.loglik_full <= SW2007_TOL
                @test gaps.logpost_full <= SW2007_TOL
            end

            @testset "smoother at the mode file" begin
                # fixtures_smoother_original.csv has no FilteredVariables (MATLAB doesn't return them with lik_init=2)
                gaps = sw2007_smoother_gaps(results.estimation.smoother, fx)
                for f in sort(collect(keys(gaps)))
                    @printf("  %-34s gap %.1e\n", f, gaps[f])
                    @test gaps[f] <= SW2007_TOL
                end
            end
        end
    end
end
