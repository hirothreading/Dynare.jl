# Parity test of the graphs that the shock decompositions draw through the smoother, against MATLAB Dynare 7.2
# (README.md here): shock_decomposition, realtime_shock_decomposition and initial_condition_decomposition call
# matlab/kalman/evaluate_smoother.m with options_.nograph = true and options_.plot_priors = 0, so they draw no
# prior densities and no smoother graphs (Smets and Wouters (2007): the graph files other than the
# decompositions' own charts equal MATLAB's); with OccBin, +occbin/DSGE_smoother.m draws its "OccBin smoothed
# shocks" figures whatever nograph, at each smoother run (NKM.mod: every figure compared value by value, 119 of
# them for the realtime decomposition). The decompositions' own charts (plot_shock_decomposition) are not
# compared here.
using Dynare
using Test
using Dynare.Printf: @printf

include(joinpath(@__DIR__, "..", "occbin_smoother_plots", "osp_testlib.jl"))

const SDG_DIR = @__DIR__

# the decompositions' own charts (plot_shock_decomposition: MATLAB's <model>_shock_decomposition_<var>_<set>,
# <model>_initval_decomposition_<var>_...; not compared here)
sdg_keep(base) = !occursin("_decomposition", base)

@testset verbose = true "Shock decomposition graphs (evaluate_smoother.m)" begin
    tmp = mktempdir()
    osp_setup(tmp, SDG_DIR, [("sw2007", "sw2007_common.inc"), ("sw2007", "usmodel_data.csv"), ("sw2007", "usmodel_mode.mat"),
                             ("occbin_nkm", "NKM_common.inc"), ("occbin_nkm", "nkm_data.csv"),
                             ("occbin_nkm/full_7.2", "NKM_mh_mode_saved.mat")])
    mfiles = osp_matlab_files(SDG_DIR; keep = sdg_keep)
    for case in ("sdg_sw_sd", "sdg_sw_sd_calib", "sdg_sw_sd_est", "sdg_sw_rt", "sdg_sw_icd",
                 "sdg_nkm_sd", "sdg_nkm_rt", "sdg_nkm_icd")
        @testset "$case" begin
            f = osp_fixture(SDG_DIR, case)
            @test isempty(f.errors)
            c = osp_run(tmp, case)
            # no prior density or smoother graph is drawn by the decomposition (MATLAB: none in the figures
            # saved, apart from those of an estimation command before it)
            mother = [m.file for m in f.figs if sdg_keep(m.file) && !occursin("smoothedshocks_occbin", m.file)]
            @test all(m -> occursin(r"_(SmoothedShocks|HistoricalAndSmoothedVariables)[0-9]+$", m), mother)
            # the OccBin smoother's figures, one set per smoother run, in order
            plots = Dynare.occbin_smoother_plot_results(c)
            mocc = [m for m in f.figs if occursin("smoothedshocks_occbin", m.file)]
            osp_compare(plots, mocc, case; label = case)
            for (r, m) in zip([r for r in plots for _ in r.figures], mocc)
                @test r.nodisplay == m.nodisplay
                @test r.graph_format == m.formats
            end
            jfiles = osp_graph_files(tmp, case; keep = sdg_keep)
            @test jfiles == get(mfiles, case, Set{String}())
            jfiles == get(mfiles, case, Set{String}()) ||
                println("  $case: files $(sort(collect(jfiles))), MATLAB $(sort(collect(get(mfiles, case, Set{String}()))))")
        end
    end
end
