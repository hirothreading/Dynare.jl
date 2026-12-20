# Parity test: the OccBin PKF smoother with measurement errors (calibrated: nkm_pkf_me_smoother.mod;
# estimated: nkm_pkf_me_est_smoother.mod) against MATLAB Dynare 7.2, at the mode-file point
# (estimation command) and at four scan points that take the other branches of DSGE_smoother.m
# (direct call): periodic regimes (draw 4, warning 321), a 5-pass loop ending in warning 320 (draw
# 135), the realtime fallback (137, warning 322), error 322 (13). Fixtures: README.md here,
# "Smoother fixtures". Tolerance: 1e-9 relative for every number; regimes, flags and loop counters
# exactly.
using Dynare
using CSV
using Dynare.Printf: @sprintf, @printf   # Printf is not a test dependency
using Test

const OCCBIN_SMOOTHER_ME_DIR = @__DIR__
include(joinpath(OCCBIN_SMOOTHER_ME_DIR, "..", "occbin_nkm", "occbin_smoother_testlib.jl"))

# flags, regime histories and trace of one smoother run against a set of fixtures
function occbin_smoother_me_check(prefix, run, s, o, trace; label = prefix)
    dir = OCCBIN_SMOOTHER_ME_DIR
    reg = read_occbin_smoother_regimes(joinpath(dir, "$(prefix)_regimes.csv"), run)
    @test o.error_flag == reg.flags["error_flag"]
    @test o.warning_flag == reg.flags["warning_flag"]
    @test length(o.regime_history_iter) - 1 == reg.flags["loop_counter"]
    @test (trace["realtime"].error_flag == 0) == (reg.flags["realtime_successful"] == 1)
    @test haskey(trace, "conditional") == (reg.flags["conditional_ran"] == 1)
    @test (s !== nothing) == (reg.flags["results_stored"] == 1)
    @test o.regime_history == reg.final
    @test o.realtime_regime_history == reg.realtime
    @test o.regime_history_iter == reg.iter
    gaps = occbin_smoother_trace_gaps(joinpath(dir, "$(prefix)_trace.csv"), trace,
                                      s === nothing ? o.linear_smoother : s)
    if s !== nothing
        fx = read_occbin_smoother_fixture(joinpath(dir, "$(prefix).csv"))
        merge!(gaps, occbin_smoother_field_gaps(s, o.linear_smoother, fx))
    end
    for (k, g) in sort(collect(gaps))
        @test g <= 1e-9
        @printf("  %-12s %-34s gap %.1e\n", label, k, g)
    end
    @printf("  %-12s flags: error %d, warning %d, loop counter %d\n", label, o.error_flag, o.warning_flag,
            length(o.regime_history_iter) - 1)
end

@testset "OccBin smoother with measurement errors (MATLAB Dynare 7.2)" begin
    D = Dynare
    mktempdir() do dir
        src = joinpath(OCCBIN_SMOOTHER_ME_DIR, "..", "occbin_nkm")
        for f in ("NKM_common.inc", "nkm_data.csv")
            cp(joinpath(src, f), joinpath(dir, f))
        end
        for f in ("NKM_common_me_est.inc", "nkm_pkf_me_smoother.mod", "nkm_pkf_me_est_smoother.mod",
                  "nkm_pkf_me_mode.mat", "nkm_pkf_me_est_mode.mat")
            cp(joinpath(OCCBIN_SMOOTHER_ME_DIR, f), joinpath(dir, f))
        end

        @testset "calibrated measurement errors, mode-file point (estimation command)" begin
            context = cd(() -> dynare(joinpath(dir, "nkm_pkf_me_smoother.mod"), "stoponerror"), dir)
            results = context.results.model_results[1]
            s = results.estimation.smoother
            o = results.occbin.smoother
            @test results.estimation.posterior_mode ==
                  read_occbin_smoother_point(joinpath(OCCBIN_SMOOTHER_ME_DIR, "fixtures_smoother_pkf_me_point.csv"), context)
            # the trace: the same smoother called directly at the point
            varobs = context.work.observed_variables
            observations = D.get_transposed_data!(context, joinpath(dir, "nkm_data.csv"), D.EstimationOptions().data,
                                                  varobs, D.Undated(typemin(Int)), D.Undated(typemin(Int)), 120)
            trace = Dict{String, Any}()
            D.set_estimated_parameters!(context, results.estimation.posterior_mode)
            s2, o2 = D.occbin_dsge_smoother(context, observations, varobs; filter_step_ahead = collect(1:4),
                                            state_uncertainty = true, trace = trace)
            @test s2.smoothed_variables == s.smoothed_variables && o2.regime_history == o.regime_history
            occbin_smoother_me_check("fixtures_smoother_pkf_me", "mode_file_point", s, o, trace; label = "me")

            # the scan points, by direct calls
            for (suffix, label) in (("periodic", "me draw 4"), ("iter5_320", "me draw 135"),
                                    ("fallback", "me draw 137"), ("error322", "me draw 13"))
                prefix = "fixtures_smoother_pkf_me_$suffix"
                @testset "$label ($suffix)" begin
                    point = read_occbin_smoother_point(joinpath(OCCBIN_SMOOTHER_ME_DIR, "$(prefix)_point.csv"), context)
                    run = split(label)[end]
                    D.set_estimated_parameters!(context, point)
                    trace = Dict{String, Any}()
                    sp, op = D.occbin_dsge_smoother(context, observations, varobs; filter_step_ahead = collect(1:4),
                                                    state_uncertainty = true, trace = trace)
                    occbin_smoother_me_check(prefix, run, sp, op, trace; label = label)
                end
            end
        end

        @testset "estimated measurement error, mode-file point (estimation command)" begin
            context = cd(() -> dynare(joinpath(dir, "nkm_pkf_me_est_smoother.mod"), "stoponerror"), dir)
            results = context.results.model_results[1]
            s = results.estimation.smoother
            o = results.occbin.smoother
            @test results.estimation.posterior_mode ==
                  read_occbin_smoother_point(joinpath(OCCBIN_SMOOTHER_ME_DIR, "fixtures_smoother_pkf_me_est_point.csv"), context)
            varobs = context.work.observed_variables
            observations = D.get_transposed_data!(context, joinpath(dir, "nkm_data.csv"), D.EstimationOptions().data,
                                                  varobs, D.Undated(typemin(Int)), D.Undated(typemin(Int)), 120)
            trace = Dict{String, Any}()
            D.set_estimated_parameters!(context, results.estimation.posterior_mode)
            D.occbin_dsge_smoother(context, observations, varobs; filter_step_ahead = collect(1:4),
                                   state_uncertainty = true, trace = trace)
            occbin_smoother_me_check("fixtures_smoother_pkf_me_est", "mode_file_point", s, o, trace; label = "me_est")
        end
    end
end
