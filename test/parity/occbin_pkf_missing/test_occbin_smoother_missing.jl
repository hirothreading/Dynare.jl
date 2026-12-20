# Parity test: the OccBin PKF smoother with missing observations (nkm_pkf_missing_smoother.mod, at
# the mode-file point) against MATLAB Dynare 7.2. Fixtures: README.md here, "Smoother fixtures".
# Tolerance: 1e-9 relative for every number; regimes, flags and loop counters exactly.
using Dynare
using CSV
using Dynare.Printf: @sprintf, @printf   # Printf is not a test dependency
using Test

const OCCBIN_SMOOTHER_MISSING_DIR = @__DIR__
include(joinpath(OCCBIN_SMOOTHER_MISSING_DIR, "..", "occbin_nkm", "occbin_smoother_testlib.jl"))

@testset "OccBin smoother with missing observations (MATLAB Dynare 7.2)" begin
    D = Dynare
    here = OCCBIN_SMOOTHER_MISSING_DIR
    mktempdir() do dir
        cp(joinpath(here, "..", "occbin_nkm", "NKM_common.inc"), joinpath(dir, "NKM_common.inc"))
        for f in ("nkm_data_missing.csv", "nkm_pkf_missing_smoother.mod", "nkm_pkf_missing_mode.mat")
            cp(joinpath(here, f), joinpath(dir, f))
        end
        context = cd(() -> dynare(joinpath(dir, "nkm_pkf_missing_smoother.mod"), "stoponerror"), dir)
        results = context.results.model_results[1]
        s = results.estimation.smoother
        o = results.occbin.smoother
        @test results.estimation.posterior_mode ==
              read_occbin_smoother_point(joinpath(here, "fixtures_smoother_pkf_missing_point.csv"), context)
        varobs = context.work.observed_variables
        observations = D.get_transposed_data!(context, joinpath(dir, "nkm_data_missing.csv"), D.EstimationOptions().data,
                                              varobs, D.Undated(typemin(Int)), D.Undated(typemin(Int)), 120)
        @test count(ismissing, observations) == 10    # 10 gaps, all three variables in period 80
        trace = Dict{String, Any}()
        D.set_estimated_parameters!(context, results.estimation.posterior_mode)
        D.occbin_dsge_smoother(context, observations, varobs; filter_step_ahead = collect(1:4),
                               state_uncertainty = true, trace = trace)
        reg = read_occbin_smoother_regimes(joinpath(here, "fixtures_smoother_pkf_missing_regimes.csv"), "mode_file_point")
        @test (o.error_flag, o.warning_flag, length(o.regime_history_iter) - 1) ==
              (reg.flags["error_flag"], reg.flags["warning_flag"], reg.flags["loop_counter"])
        @test o.regime_history == reg.final
        @test o.realtime_regime_history == reg.realtime
        @test o.regime_history_iter == reg.iter
        @test haskey(trace, "conditional") == (reg.flags["conditional_ran"] == 1)
        gaps = occbin_smoother_field_gaps(s, o.linear_smoother,
                                          read_occbin_smoother_fixture(joinpath(here, "fixtures_smoother_pkf_missing.csv")))
        merge!(gaps, occbin_smoother_trace_gaps(joinpath(here, "fixtures_smoother_pkf_missing_trace.csv"), trace, s))
        for (k, g) in sort(collect(gaps))
            @test g <= 1e-9
            @printf("  missing %-34s gap %.1e\n", k, g)
        end
    end
end
