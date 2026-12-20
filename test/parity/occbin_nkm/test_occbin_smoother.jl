# Parity test: the OccBin smoother (piecewise Kalman smoother) of the estimation command on the NKM
# model against MATLAB Dynare 7.2: the first estimation command of Dynare 7.2's NKM.mod
# (nkm_pkf_smoother.mod, at the mode file's point). Fixtures (fixtures_smoother_pkf.csv,
# fixtures_smoother_regimes.csv, fixtures_smoother_pkf_trace.csv) and how they were made:
# README.md here, "Smoother fixtures". Tolerance: |Julia - MATLAB| <= 1e-9 max(1, |MATLAB|) for
# every number; regimes, flags and the iteration count exactly.
using Dynare
using CSV
using LinearAlgebra
using Dynare.Printf: @sprintf, @printf   # Printf is not a test dependency
using Test

const OCCBIN_NKM_SMOOTHER_DIR = @__DIR__

# largest |Julia - MATLAB| / max(1, |MATLAB|) of each field of fixtures_smoother_pkf.csv
function occbin_smoother_gaps(s, lin, laplace, fx)
    idx = Dict(n => i for (i, n) in enumerate(s.endogenous_names))
    xidx = Dict(n => i for (i, n) in enumerate(s.exogenous_names))
    gap = Dict{String, Float64}()
    for r in fx
        f = r.field
        v = f == "SmoothedVariables" ? s.smoothed_variables[r.period, idx[r.name]] :
            f == "UpdatedVariables" ? s.updated_variables[r.period, idx[r.name]] :
            f == "FilteredVariables" ? s.filtered_variables[r.period, idx[r.name]] :
            f == "SmoothedShocks" ? s.smoothed_shocks[r.period, xidx[r.name]] :
            f == "FilteredVariablesKStepAhead" ?
                s.filtered_variables_k_step_ahead[findfirst(==(r.step), s.filter_step_ahead), idx[r.name], r.period] :
            f == "State_uncertainty" ? s.state_uncertainty[idx[r.name], idx[coalesce(r.name2, r.name)], r.period] :
            f == "Init_State" ? s.initial_state[idx[r.name]] :
            f == "linear_SmoothedVariables" ? lin.smoothed_variables[r.period, idx[r.name]] :
            f == "linear_UpdatedVariables" ? lin.updated_variables[r.period, idx[r.name]] :
            f == "linear_SmoothedShocks" ? lin.smoothed_shocks[r.period, xidx[r.name]] :
            f == "scalar" && r.name == "LaplaceApproximation" ? laplace :
            error("unexpected fixture field $f")
        gap[f] = max(get(gap, f, 0.0), abs(v - r.value) / max(1.0, abs(r.value)))
    end
    return gap
end

# a regime history of fixtures_smoother_regimes.csv
function occbin_fixture_history(rg, run, history, iteration)
    ints(x) = parse.(Int, split(strip(x)))
    rows = sort([r for r in rg if r.run == run && r.history == history && r.iteration == iteration],
                by = r -> r.period)
    @assert [r.period for r in rows] == 1:length(rows)
    return [Dynare.OccbinRegime([Bool.(ints(r.regime))], [ints(r.regimestart)]) for r in rows]
end

occbin_fixture_scalar(rg, run, name) = only(r.iteration for r in rg if r.run == run && r.history == name)

@testset "OccBin smoother parity (MATLAB Dynare 7.2)" begin
    D = Dynare
    fx = CSV.File(joinpath(OCCBIN_NKM_SMOOTHER_DIR, "fixtures_smoother_pkf.csv"); comment = "#",
                  stringtype = String, types = Dict(:value => Float64, :name => String, :name2 => String))
    rg = CSV.File(joinpath(OCCBIN_NKM_SMOOTHER_DIR, "fixtures_smoother_regimes.csv"); comment = "#",
                  stringtype = String, types = Dict(:regime => String, :regimestart => String))
    tr = CSV.File(joinpath(OCCBIN_NKM_SMOOTHER_DIR, "fixtures_smoother_pkf_trace.csv"); comment = "#",
                  stringtype = String, types = Dict(:value => Float64))
    mktempdir() do dir
        for file in ("NKM_common.inc", "nkm_data.csv", "nkm_pkf_smoother.mod")
            cp(joinpath(OCCBIN_NKM_SMOOTHER_DIR, file), joinpath(dir, file))
        end
        # Dynare.jl looks for the mode file next to the .mod file
        cp(joinpath(OCCBIN_NKM_SMOOTHER_DIR, "full_7.2", "NKM_mh_mode_saved.mat"), joinpath(dir, "NKM_mh_mode_saved.mat"))
        context = cd(() -> dynare(joinpath(dir, "nkm_pkf_smoother.mod"), "stoponerror"), dir)
        results = context.results.model_results[1]
        s = results.estimation.smoother
        o = results.occbin.smoother

        @testset "results of the estimation command" begin
            @test s isa D.SmootherResults
            @test o isa D.OccbinSmootherResults
            n = length(s.endogenous_names)
            @test s.filter_step_ahead == collect(1:8)
            @test size(s.smoothed_variables) == (120, n)
            @test size(s.filtered_variables_k_step_ahead) == (8, n, 128)
            @test size(s.state_uncertainty) == (n, n, 120)
            @test issubset(Set(r.name for r in fx if r.field == "SmoothedVariables"), Set(s.endogenous_names))
            @test size(results.smoother) == (120, n + length(s.exogenous_names))
            gaps = occbin_smoother_gaps(s, o.linear_smoother, results.estimation.marginal_density["LaplaceApproximation"], fx)
            for f in ("SmoothedVariables", "UpdatedVariables", "FilteredVariables", "FilteredVariablesKStepAhead",
                      "SmoothedShocks", "State_uncertainty", "Init_State", "linear_SmoothedVariables",
                      "linear_UpdatedVariables", "linear_SmoothedShocks", "scalar")
                @test gaps[f] <= 1e-9
                @printf("  %-28s gap %.1e\n", f, gaps[f])
            end
        end

        @testset "regimes and flags" begin
            @test o.regime_history == occbin_fixture_history(rg, "pkf", "final", 1)
            @test o.realtime_regime_history == occbin_fixture_history(rg, "pkf", "realtime", 1)
            niter = occbin_fixture_scalar(rg, "pkf", "n_iterations")
            @test length(o.regime_history_iter) - 1 == niter
            @test all(o.regime_history_iter[k] == occbin_fixture_history(rg, "pkf", "iter", k) for k in 1:niter+1)
            @test o.error_flag == occbin_fixture_scalar(rg, "pkf", "error_flag")
            @test o.warning_flag == occbin_fixture_scalar(rg, "pkf", "warning_flag")
            # the test is not vacuous: the constraint binds in some periods of MATLAB's history
            binds(h) = [k for (k, r) in enumerate(h) if r.regime[1][1] && r.regimestart[1][1] == 1]
            @test !isempty(binds(occbin_fixture_history(rg, "pkf", "final", 1)))
            @test binds(o.regime_history) == binds(occbin_fixture_history(rg, "pkf", "final", 1))
        end

        @testset "realtime pass against MATLAB's trace" begin
            # the first DsgeSmoother call of DSGE_smoother.m: the univariate smoother whose regimes
            # come from the OccBin Kalman update (deviations from the steady state)
            varobs = context.work.observed_variables
            observations = D.get_transposed_data!(context, joinpath(dir, "nkm_data.csv"), D.EstimationOptions().data,
                                                  varobs, D.Undated(typemin(Int)), D.Undated(typemin(Int)), 120)
            D.set_estimated_parameters!(context, results.estimation.posterior_mode)
            (; m, Y, data_index, P0) = D.occbin_smoother_setup(context, observations)
            @test m.rv == 1:length(s.endogenous_names)
            rt = D.occbin_univariate_smoother(m, Y, data_index, 8, zeros(length(m.rv)), P0; update = true,
                                              state_uncertainty = true)
            @test rt.error_flag == 0
            @test rt.regimes == o.realtime_regime_history
            idx = Dict(n => i for (i, n) in enumerate(s.endogenous_names))
            xidx = Dict(n => i for (i, n) in enumerate(s.exogenous_names))
            gap = Dict{String, Float64}()
            for r in tr
                r.stage == "realtime" || continue
                q = r.quantity
                v = q == "alphahat" ? rt.alphahat[idx[r.name], r.period] :
                    q == "alphahat0" ? rt.alphahat0[idx[r.name]] :
                    q == "ahat" ? rt.ahat[idx[r.name], r.period] :
                    q == "etahat" ? rt.etahat[xidx[r.name], r.period] :
                    q == "P_diag" ? rt.P[idx[r.name], idx[r.name], r.period] :
                    q == "state_uncertainty_diag" ? rt.V[idx[r.name], idx[r.name], r.period] :
                    error("unexpected trace quantity $q")
                gap[q] = max(get(gap, q, 0.0), abs(v - r.value) / max(1.0, abs(r.value)))
            end
            for q in ("alphahat", "alphahat0", "ahat", "etahat", "P_diag", "state_uncertainty_diag")
                @test gap[q] <= 1e-9
                @printf("  realtime %-22s gap %.1e\n", q, gap[q])
            end
        end

        @testset "branches of DSGE_smoother.m at other parameter points" begin
            # fixtures_smoother_branches*.csv: points where the realtime regimes are not a fixed
            # point (conditional smoother, iterations, fallback, failures). At points 13 and 63
            # MATLAB's estimation command stops before the smoother (infinite likelihood); the
            # fixtures come from a direct call of occbin.DSGE_smoother, as here
            bfx = CSV.File(joinpath(OCCBIN_NKM_SMOOTHER_DIR, "fixtures_smoother_branches.csv"); comment = "#",
                           stringtype = String, types = Dict(:value => Float64, :name => String, :name2 => String))
            brg = CSV.File(joinpath(OCCBIN_NKM_SMOOTHER_DIR, "fixtures_smoother_branches_regimes.csv"); comment = "#",
                           stringtype = String, types = Dict(:regime => String, :regimestart => String))
            btr = CSV.File(joinpath(OCCBIN_NKM_SMOOTHER_DIR, "fixtures_smoother_branches_trace.csv"); comment = "#",
                           stringtype = String, types = Dict(:value => Float64))
            btrg = CSV.File(joinpath(OCCBIN_NKM_SMOOTHER_DIR, "fixtures_smoother_branches_trace_regimes.csv");
                            comment = "#", stringtype = String, types = Dict(:regime => String, :regimestart => String))
            bpt = CSV.File(joinpath(OCCBIN_NKM_SMOOTHER_DIR, "fixtures_smoother_branches_points.csv"); comment = "#",
                           stringtype = String)
            varobs = context.work.observed_variables
            observations = D.get_transposed_data!(context, joinpath(dir, "nkm_data.csv"), D.EstimationOptions().data,
                                                  varobs, D.Undated(typemin(Int)), D.Undated(typemin(Int)), 120)
            names = D.get_parameter_names(context.work.estimated_parameters)
            idx = Dict(n => i for (i, n) in enumerate(s.endogenous_names))
            xidx = Dict(n => i for (i, n) in enumerate(s.exogenous_names))
            ints(x) = parse.(Int, split(strip(x)))
            regime(r) = D.OccbinRegime([Bool.(ints(r.regime))], [ints(r.regimestart)])
            history(rows) = [regime(r) for r in sort(collect(rows), by = r -> r.period)]
            # scalar rows: value in the iteration column, period 0
            flag(draw, name) = only(r.iteration for r in brg if r.draw == draw && r.history == name && r.period == 0)
            for draw in sort(unique(r.draw for r in bpt))
                @testset "point $draw" begin
                    value = Dict(r.name => Float64(r.value) for r in bpt if r.draw == draw)
                    D.set_estimated_parameters!(context, [value[n] for n in names])
                    trace = Dict{String, Any}()
                    sb, ob = D.occbin_dsge_smoother(context, observations, varobs; filter_step_ahead = collect(1:8),
                                                    state_uncertainty = true, trace = trace)
                    # flags and regime histories
                    @test ob.error_flag == flag(draw, "error_flag")
                    @test ob.warning_flag == flag(draw, "warning_flag")
                    @test length(ob.regime_history_iter) - 1 == flag(draw, "loop_counter")
                    @test (trace["realtime"].error_flag == 0) == (flag(draw, "realtime_successful") == 1)
                    @test haskey(trace, "conditional") == (flag(draw, "conditional_ran") == 1)
                    @test (sb !== nothing) == (flag(draw, "results_stored") == 1)
                    @test ob.regime_history == history(r for r in brg if r.draw == draw && r.history == "final")
                    @test ob.realtime_regime_history == history(r for r in brg if r.draw == draw && r.history == "realtime")
                    niter = flag(draw, "loop_counter")
                    @test all(ob.regime_history_iter[k] ==
                              history(r for r in brg if r.draw == draw && r.history == "iter" && r.iteration == k)
                              for k in 1:niter+1)
                    for stage in ("realtime", "conditional")
                        rows = [r for r in btrg if r.draw == draw && r.stage == stage && r.direction == "out"]
                        isempty(rows) || @test trace[stage].regimes == history(rows)
                    end
                    # smoothed, updated, filtered variables, shocks and state uncertainty
                    if sb === nothing
                        @test only(r.value for r in bfx if r.draw == draw && r.field == "no_results") == ob.error_flag
                    else
                        gaps = occbin_smoother_gaps(sb, nothing, NaN, (r for r in bfx if r.draw == draw))
                        @test sort(collect(keys(gaps))) == ["FilteredVariables", "FilteredVariablesKStepAhead", "SmoothedShocks",
                                                            "SmoothedVariables", "State_uncertainty", "UpdatedVariables"]
                        for (f, g) in sort(collect(gaps))
                            @test g <= 1e-9
                            @printf("  point %3d %-28s gap %.1e\n", draw, f, g)
                        end
                    end
                    # each pass of the smoother (deviations from the steady state)
                    gap = Dict{String, Float64}()
                    for r in btr
                        r.draw == draw || continue
                        p = trace[r.stage]
                        q = r.quantity
                        v = q == "alphahat" ? p.alphahat[idx[r.name], r.period] :
                            q == "alphahat0" ? p.alphahat0[idx[r.name]] :
                            q == "ahat" ? p.ahat[idx[r.name], r.period] :
                            q == "etahat" ? p.etahat[xidx[r.name], r.period] :
                            error("unexpected trace quantity $q")
                        key = r.stage * " " * q
                        gap[key] = max(get(gap, key, 0.0), abs(v - r.value) / max(1.0, abs(r.value)))
                    end
                    @test Set(first.(split.(keys(gap)))) == Set(r.stage for r in btr if r.draw == draw)
                    for (k, g) in sort(collect(gap))
                        @test g <= 1e-9
                        @printf("  point %3d %-28s gap %.1e\n", draw, k, g)
                    end
                end
            end

            @testset "point 18 through the estimation command" begin
                # a mode file holding point 18 (MATLAB's order of the parameters; the Hessian of
                # NKM_mh_mode_saved.mat, which only enters the Laplace approximation)
                mat = D.MAT.matread(joinpath(dir, "NKM_mh_mode_saved.mat"))
                pnames = [String(strip(string(n))) for n in vec(mat["parameter_names"])]
                value = Dict(r.name => Float64(r.value) for r in bpt if r.draw == 18)
                sub = mktempdir(dir)
                for file in ("NKM_common.inc", "nkm_data.csv", "nkm_pkf_smoother.mod")
                    cp(joinpath(dir, file), joinpath(sub, file))
                end
                D.MAT.matwrite(joinpath(sub, "NKM_mh_mode_saved.mat"),
                               Dict("xparam1" => reshape([value[n] for n in pnames], :, 1), "hh" => mat["hh"],
                                    "parameter_names" => mat["parameter_names"]))
                c18 = cd(() -> dynare(joinpath(sub, "nkm_pkf_smoother.mod"), "stoponerror"), sub)
                s18 = c18.results.model_results[1].estimation.smoother
                o18 = c18.results.model_results[1].occbin.smoother
                @test (o18.error_flag, o18.warning_flag, length(o18.regime_history_iter) - 1) ==
                      (flag(18, "error_flag"), flag(18, "warning_flag"), flag(18, "loop_counter"))
                @test o18.regime_history == history(r for r in brg if r.draw == 18 && r.history == "final")
                gaps = occbin_smoother_gaps(s18, nothing, NaN, (r for r in bfx if r.draw == 18))
                @test length(gaps) == 6
                @test all(g <= 1e-9 for g in values(gaps))
                @printf("  point 18 (estimation command): largest gap %.1e\n", maximum(values(gaps)))
            end
        end

        @testset "options and commands that are not ported raise an error" begin
            text = read(joinpath(dir, "nkm_pkf_smoother.mod"), String)
            function run_variant(name, f)
                write(joinpath(dir, name * ".mod"), f(text))
                return try
                    cd(() -> dynare(joinpath(dir, name * ".mod"), "stoponerror"), dir)
                    nothing
                catch e
                    e
                end
            end
            message(e) = e === nothing ? "" : sprint(showerror, e)
            # the IVF smoother
            e = run_variant("nkm_ivf_smoother_variant",
                            t -> replace(t, "occbin_setup(likelihood_piecewise_kalman_filter);" =>
                                            "occbin_setup(likelihood_inversion_filter, smoother_inversion_filter);"))
            @test occursin("smoother_inversion_filter is not supported yet", message(e))
            # smoother_redux
            e = run_variant("nkm_redux", t -> replace(t, "smoothed_state_uncertainty);" => "smoothed_state_uncertainty, smoother_redux);"))
            @test occursin("estimation: option smoother_redux is not supported yet", message(e))
            # heteroskedastic_filter
            e = run_variant("nkm_hetero", t -> replace(t, "smoothed_state_uncertainty);" => "smoothed_state_uncertainty, heteroskedastic_filter);"))
            @test occursin("estimation: option heteroskedastic_filter is not supported yet", message(e))
            # the posterior smoother (smoother with an MCMC)
            e = run_variant("nkm_mcmc", t -> replace(t, "mh_replic=0" => "mh_replic=10"))
            @test occursin("posterior smoother) is not supported yet", message(e))
            # occbin_write_regimes and smoother2histval (commands not ported)
            e = run_variant("nkm_write_regimes", t -> replace(t, "occbin_setup(likelihood_piecewise_kalman_filter);" =>
                                                                 "occbin_setup(likelihood_piecewise_kalman_filter);\noccbin_write_regimes(smoother);"))
            @test e !== nothing && occursin("occbin_write_regimes", message(e))
            e = run_variant("nkm_histval", t -> replace(t, "occbin_setup(likelihood_piecewise_kalman_filter);" =>
                                                           "occbin_setup(likelihood_piecewise_kalman_filter);\nsmoother2histval(period = 42);"))
            # (the preprocessor calls the statement smoother_2_histval)
            @test e !== nothing && occursin(r"smoother_?2_?histval", message(e))
        end
    end
end
