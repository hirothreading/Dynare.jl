# Parity test: what the estimation command and the commands that take `parameter_set` leave for the
# commands after them, against MATLAB Dynare 7.2 (fixtures and how they were made: README.md here),
# on Smets and Wouters (2007) (../sw2007) and NKM with OccBin (../occbin_nkm):
#   1. start_*: the estimation command from an infeasible starting point stops with MATLAB's error,
#      with mode_compute = 4 and 5 (PYDYNARE_TRIAGE.md #977);
#   2. se_*: a command with parameter_set = prior_mean (or forecast) between the estimation and
#      stoch_simul (or forecast) leaves the parameters, Sigma_e and the decision rule as MATLAB
#      leaves them (PYDYNARE_TRIAGE.md #82).
# Tolerance: |Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|) for every value.
using Dynare
using CSV
using Dynare.Printf: @printf   # Printf is not a test dependency
using Test

const SE_DIR = @__DIR__
const SE_TOL = 1e-9

se_gap(julia, matlab) = abs(julia - matlab) / max(1.0, abs(matlab))

# runs <run>.mod with the inputs of ../sw2007 in a temporary folder; returns (context, error message)
function se_run(run)
    tmp = mktempdir()
    cp(joinpath(SE_DIR, "$run.mod"), joinpath(tmp, "$run.mod"))
    for f in ("sw2007_common.inc", "usmodel_data.csv", "usmodel_mode.mat")
        cp(joinpath(SE_DIR, "..", "sw2007", f), joinpath(tmp, f))
    end
    for f in ("NKM_common.inc", "nkm_data.csv")
        cp(joinpath(SE_DIR, "..", "occbin_nkm", f), joinpath(tmp, f))
    end
    try
        ctx = cd(() -> dynare(joinpath(tmp, "$run.mod"), "stoponerror"), tmp)
        # dynare returns an empty vector, without an error, when the preprocessor fails
        ctx isa Dynare.Context || return nothing, "preprocessing failed (dynare returned $(repr(ctx)))"
        return ctx, nothing
    catch e
        return nothing, sprint(showerror, e)
    end
end

se_csv(file) = CSV.File(joinpath(SE_DIR, file); comment = "#", stringtype = String)

@testset "estimation side effects (MATLAB Dynare 7.2 parity)" begin
    D = Dynare

    @testset "infeasible starting point" begin
        # MATLAB stops before the mode search (dynare_estimation_init.m: check_prior_bounds;
        # dynare_estimation_1.m: prior density; initial_estimation_checks.m: the likelihood), with
        # the same message for both optimizers. Dynare.jl went on to the mode search and reported
        # its starting point as the posterior mode (newrat, csminwel: "Bad initial parameter.")
        for r in se_csv("fixtures_start.csv")
            @testset "$(r.run)" begin
                @test r.status == "error"
                ctx, err = se_run(r.run)
                @test err !== nothing
                err === nothing && continue
                # MATLAB's message, with its line breaks written as spaces in the fixture
                msg = replace(err, "\n" => " ")
                println("  $(r.run): ", first(msg, 200))
                @test occursin(r.message, msg)
            end
        end
    end

    @testset "parameter_set commands between estimation and stoch_simul / forecast" begin
        status = Dict(r.run => r for r in se_csv("fixtures_side_effects_status.csv"))
        fx = se_csv("fixtures_side_effects.csv")
        rows(run, q) = [r for r in fx if r.run == run && r.quantity == q]
        for (run, st) in sort(collect(status), by = first)
            @testset "$run" begin
                ctx, err = se_run(run)
                if st.status != "ok"
                    # se_icd: the preprocessor rejects parameter_set in initial_condition_decomposition
                    @test err !== nothing
                    println("  $run: MATLAB: $(st.message); Dynare.jl: ", err === nothing ? "ran" : first(err, 200))
                    continue
                end
                @test err === nothing
                err === nothing || (println("  $run: ", first(err, 600)); continue)
                pnames = String.(D.get_parameter(ctx.symboltable))
                exo = String.(D.get_exogenous(ctx.symboltable))
                model = ctx.models[1]
                # the parameters (the three that the .mod file never sets are NaN in both)
                gp = 0.0
                for r in rows(run, "param")
                    v = ctx.work.params[findfirst(==(r.name), pnames)]
                    isnan(r.value) ? (@test isnan(v)) : (gp = max(gp, se_gap(v, r.value)))
                end
                gs = maximum(se_gap(model.Sigma_e[k, k], only(x.value for x in rows(run, "Sigma_e") if x.name == e))
                             for (k, e) in enumerate(exo))
                @printf("  %-12s parameters gap %.1e, Sigma_e gap %.1e\n", run, gp, gs)
                @test gp <= SE_TOL
                @test gs <= SE_TOL
                # IRFs of the final stoch_simul (MATLAB's oo_.irfs.<variable>_<shock>)
                ri = rows(run, "irf")
                if !isempty(ri)
                    irfs = ctx.results.model_results[1].irfs
                    shock_key = Dict(zip(exo, Symbol.(D.get_exogenous_longname(ctx.symboltable))))
                    gi = 0.0
                    for r in ri
                        e = only(x for x in exo if endswith(r.name, "_" * x))
                        v = r.name[1:end-length(e)-1]
                        gi = max(gi, se_gap(irfs[shock_key[e]][r.index, Symbol(v)], r.value))
                    end
                    @printf("  %-12s IRFs (%d values) gap %.1e\n", run, length(ri), gi)
                    @test gi <= SE_TOL
                end
                # the forecast command's results (oo_.forecast)
                if !isempty(rows(run, "forecast_Mean"))
                    fr = D.forecast_results(ctx)
                    gf = Dict{String, Float64}()
                    for (q, d) in (("forecast_Mean", fr.Mean), ("forecast_HPDinf", fr.HPDinf), ("forecast_HPDsup", fr.HPDsup))
                        g = 0.0
                        for r in rows(run, q)
                            g = max(g, se_gap(d[r.name][r.index], r.value))
                        end
                        gf[q] = g
                    end
                    @printf("  %-12s forecast gaps: Mean %.1e, HPDinf %.1e, HPDsup %.1e\n", run,
                            gf["forecast_Mean"], gf["forecast_HPDinf"], gf["forecast_HPDsup"])
                    if run == "se_cs_fc"
                        # MATLAB's calib_smoother leaves oo_.dr at the parameters of parameter_set
                        # (evaluate_smoother.m stores DsgeSmoother's dr in oo_; M_.params are not
                        # changed), and forecast then uses that decision rule with the estimation's
                        # Sigma_e. Dynare.jl's calib_smoother restores the parameters and re-solves the
                        # model (evaluate_smoother!), so its forecast is at the estimation's parameters
                        # (that of se_fc_only). Not ported: see PORTING_STATUS.md
                        @test_broken gf["forecast_Mean"] <= SE_TOL && gf["forecast_HPDinf"] <= SE_TOL &&
                                     gf["forecast_HPDsup"] <= SE_TOL
                    else
                        @test gf["forecast_Mean"] <= SE_TOL
                        @test gf["forecast_HPDinf"] <= SE_TOL
                        @test gf["forecast_HPDsup"] <= SE_TOL
                    end
                end
            end
        end
    end
end
