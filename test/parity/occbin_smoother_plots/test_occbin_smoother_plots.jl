# Parity test of the OccBin smoother's own plots (the figures "OccBin smoothed shocks" of
# matlab/+occbin/DSGE_smoother.m, Dynare 7.2) against MATLAB Dynare 7.2 (README.md here): every array drawn
# (MATLAB's XData and YData, read from the figures as dyn_saveas saved them), the panels, titles, styles, the
# limits MATLAB sets and the text boxes, and the graph files written, after calib_smoother and estimation on
# NKM.mod, under nograph, nodisplay, graph_format, the inversion filter, smoother_debug and
# options_.occbin.smoother.plot = false. The helpers are shared with ../shock_decomposition_graphs.
using Dynare
using Test
using Dynare.Printf: @printf

include(joinpath(@__DIR__, "osp_testlib.jl"))

const OSP_DIR = @__DIR__

@testset verbose = true "OccBin smoother plots (DSGE_smoother.m)" begin
    tmp = mktempdir()
    osp_setup(tmp, OSP_DIR, [("occbin_nkm", "NKM_common.inc"), ("occbin_nkm", "nkm_data.csv"),
                             ("occbin_nkm/full_7.2", "NKM_mh_mode_saved.mat")])
    mfiles = osp_matlab_files(OSP_DIR)
    # case => (drawn by MATLAB's dyn_saveas and compared value by value; the MCMC cases only by their files:
    # Dynare.jl's draws are its own)
    cases = ["osp_cs" => true, "osp_cs_ng" => true, "osp_cs_pdf" => true, "osp_cs_ivf" => true,
             "osp_cs_debug" => true, "osp_cs_noplot" => true, "osp_cs_err322" => true, "osp_cs_warn320" => true,
             "osp_cs_warn322" => true, "osp_est_mf" => true, "osp_est_pdf" => true,
             "osp_est0" => true, "osp_mcmc" => false, "osp_mcmc_nosm" => false]
    for (case, values) in cases
        @testset "$case" begin
            f = osp_fixture(OSP_DIR, case)
            # the MATLAB run went to the end
            @test isempty(f.errors)
            c = osp_run(tmp, case)
            plots = Dynare.occbin_smoother_plot_results(c)
            mocc = [m for m in f.figs if occursin("smoothedshocks_occbin", m.file)]
            if values
                osp_compare(plots, mocc, case; label = case)
            else
                @test sum(length(r.figures) for r in plots; init = 0) == length(mocc)
            end
            # the OccBin smoother's flags (the branches that decide whether it draws: no figure after error 322)
            # (those MATLAB stored in oo_.occbin.smoother; the MCMC cases: Dynare.jl's posterior mean is its own)
            o = c.results.model_results[1].occbin.smoother
            for flag in ("error_flag", "warning_flag")
                values && haskey(f.scalars, "flag,$flag") &&
                    @test getfield(o, Symbol(flag)) == parse(Int, only(f.scalars["flag,$flag"]))
            end
            # the options MATLAB drew them with (nodisplay: the figure's Visible property)
            for (r, m) in zip([r for r in plots for _ in r.figures], mocc)
                @test r.nodisplay == m.nodisplay
                @test r.nodisplay == (m.visible == "off")
                @test r.graph_format == m.formats
            end
            # the graph files (Dynare.jl's names, see osp_matlab_files)
            @test osp_graph_files(tmp, case) == get(mfiles, case, Set{String}())
            osp_graph_files(tmp, case) == get(mfiles, case, Set{String}()) ||
                println("  $case: files $(sort(collect(osp_graph_files(tmp, case)))), MATLAB $(sort(collect(get(mfiles, case, Set{String}()))))")
            # smoother_debug: MATLAB also saves Occbin_smoother_debug_regime_history.mat in the current folder
            # (not a graph); Dynare.jl doesn't (Known discrepancies)
            if case == "osp_cs_debug"
                @test haskey(osp_matlab_other_files(OSP_DIR), (case, ".", "Occbin_smoother_debug_regime_history.mat"))
                @test_broken isfile(joinpath(tmp, "Occbin_smoother_debug_regime_history.mat"))
            end
        end
    end
end
