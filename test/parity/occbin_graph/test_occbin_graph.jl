# Parity test: occbin_graph against MATLAB Dynare 7.2 (matlab/+occbin/graph.m). The arrays drawn
# in each panel, the axis limits, the figure and panel structure, the legends and the files are
# compared with what MATLAB's figures hold (fixtures_<case>.csv, read back from the figure
# handles by make_fixtures.m). Fixtures, tolerance and how to regenerate them: README.md here.
using Dynare
using CSV
using Test

const OCCBIN_GRAPH_DIR = @__DIR__

occbin_graph_fixture(case) = CSV.File(joinpath(OCCBIN_GRAPH_DIR, "fixtures_$case.csv"); comment = "#",
                                      stringtype = String,
                                      types = Dict(:what => String, :text => String, :value => Float64))

# |Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|), elementwise; Inf if the lengths differ
maxrelerr(J, M) = length(J) == length(M) ?
    maximum(abs(j - m) / max(1.0, abs(m)) for (j, m) in zip(J, M); init = 0.0) : Inf

function run_occbin_graph_case(case; args = ())
    graphs = joinpath(OCCBIN_GRAPH_DIR, case, "graphs")
    isdir(graphs) && rm(graphs; recursive = true)
    return cd(() -> dynare(joinpath(OCCBIN_GRAPH_DIR, case * ".mod"), "stoponerror", args...), OCCBIN_GRAPH_DIR)
end

# the MATLAB values of one panel: line => (x, y) sorted by point, plus limits, legend, grid, title
function fixture_panel(fx, fig, panel)
    rows = [r for r in fx if r.fig == fig && r.panel == panel]
    vals(what) = [r.value for r in sort([r for r in rows if r.what == what], by = r -> r.k)]
    return (title = only(r.text for r in rows if r.what == "title"),
            grid = Int.(vals("grid")),
            zero_x = vals("zero_x"), zero_y = vals("zero_y"),
            piecewise_x = vals("piecewise_x"), piecewise_y = vals("piecewise_y"),
            linear_x = vals("linear_x"), linear_y = vals("linear_y"),
            xlim = vals("xlim"), ylim = vals("ylim"),
            legend = [r.text for r in sort([r for r in rows if r.what == "legend"], by = r -> r.k)])
end

# compares one Julia panel with MATLAB's; returns the largest relative difference of its arrays
function compare_panel(p::Dynare.OccbinGraphPanel, m)
    n = length(p.piecewise)
    @test p.name == m.title
    @test m.zero_x == [1.0, n] && m.zero_y == [0.0, 0.0]
    @test m.piecewise_x == collect(1.0:n)
    worst = maxrelerr(p.piecewise, m.piecewise_y)
    if p.linear === nothing
        @test isempty(m.linear_y)
    else
        @test m.linear_x == collect(1.0:n)
        worst = max(worst, maxrelerr(p.linear, m.linear_y))
    end
    @test collect(p.xlims) == m.xlim
    worst = max(worst, maxrelerr(collect(p.ylims), m.ylim))
    return worst
end

function compare_occbin_graph(gr::Dynare.OccbinGraphResults, case)
    fx = occbin_graph_fixture(case)
    @test only(r.value for r in fx if r.what == "solver_error_flag") == 0
    names = [r.text for r in sort([r for r in fx if r.what == "figure"], by = r -> r.fig)]
    @test length(gr.figures) == length(names)
    worst = 0.0
    for (f, fig) in enumerate(gr.figures)
        f > length(names) && break
        @test fig.name == names[f]
        npanels = length(unique(r.panel for r in fx if r.fig == f && r.panel > 0))
        @test length(fig.panels) == npanels
        for (j, p) in enumerate(fig.panels)
            j > npanels && break
            m = fixture_panel(fx, f, j)
            # MATLAB's axes sit at subplot(nrows, ncols, j)
            @test m.grid == [fig.nrows, fig.ncols, j]
            worst = max(worst, compare_panel(p, m))
            @test m.legend == (j == 1 ? fig.legend : String[])
        end
    end
    @test worst <= 1e-9
    # MATLAB writes <case>_occbin_<k>.eps, Dynare.jl the same names as .png
    matlab_files = sort([r.text for r in fx if r.what == "file"])
    @test sort(basename.(gr.files)) == replace.(matlab_files, ".eps" => ".png")
    @test all(isfile, gr.files)
    return worst
end

@testset "occbin_graph parity (MATLAB Dynare 7.2)" begin
    contexts = Dict{String, Any}()
    for case in ("rbc_occbin", "rbc_occbin_all", "rbc_occbin_noconstant", "nkm_graph_all",
                 "nkm_graph_noconstant", "nkm_graph_dup", "nkm_graph_epsg")
        @testset "$case" begin
            context = run_occbin_graph_case(case)
            contexts[case] = context
            graphs = context.results.model_results[1].occbin.graphs
            @test length(graphs) == 1
            worst = compare_occbin_graph(only(graphs), case)
            println("occbin_graph $case: largest relative difference $worst")
        end
    end

    @testset "the 7.2 preprocessor gives the same figures" begin
        # Dynare 7.2's binary on the Mac mini (arm64) or the Mac Pro (x86_64)
        candidates = ["/Applications/Dynare/7.2-$a/preprocessor/dynare-preprocessor" for a in ("arm64", "x86_64")]
        i = findfirst(isfile, candidates)
        if i !== nothing
            withenv("DYNARE_PREPROCESSOR" => candidates[i]) do
                for case in ("rbc_occbin_noconstant", "nkm_graph_dup")
                    context = run_occbin_graph_case(case)
                    compare_occbin_graph(only(context.results.model_results[1].occbin.graphs), case)
                end
            end
        else
            @info "Dynare 7.2's preprocessor not found in /Applications/Dynare: test skipped"
        end
    end

    @testset "nograph, nodisplay, graph_format" begin
        # MATLAB's occbin.graph ignores nograph: dynare's nograph option still writes the files
        mfx = CSV.File(joinpath(OCCBIN_GRAPH_DIR, "fixtures_nograph.csv"); comment = "#", stringtype = String,
                       types = Dict(:what => String, :text => String, :value => Float64))
        @test only(r.value for r in mfx if r.what == "nograph") == 1
        context = run_occbin_graph_case("rbc_occbin"; args = ("nograph",))
        gr = only(context.results.model_results[1].occbin.graphs)
        @test basename.(gr.files) == replace.([r.text for r in mfx if r.what == "file"], ".eps" => ".png")
        @test all(isfile, gr.files)
        # the nograph keyword of the Julia function: the figures are computed, nothing is written
        graphs = joinpath(OCCBIN_GRAPH_DIR, "rbc_occbin", "graphs")
        rm(graphs; recursive = true)
        gr2 = Dynare.occbin_graph!(context; var_list = ["log_C", "epsilon", "Lambda", "log_K", "log_Invest", "A"],
                                   nograph = true)
        @test isempty(gr2.files) && !isdir(graphs)
        @test gr2.figures[1].panels[1].piecewise == gr.figures[1].panels[1].piecewise
        @test length(context.results.model_results[1].occbin.graphs) == 2
        # graph_format: eps and fig are saved as PNG, pdf as PDF, none saves nothing
        gr3 = Dynare.occbin_graph!(context; var_list = ["log_C"], graph_format = ["eps", "pdf"], nodisplay = true)
        @test basename.(gr3.files) == ["rbc_occbin_occbin_1.png", "rbc_occbin_occbin_1.pdf"]
        @test all(isfile, gr3.files)
        rm(graphs; recursive = true)
        gr4 = Dynare.occbin_graph!(context; var_list = ["log_C"], graph_format = ["none"])
        @test isempty(gr4.files) && isempty(readdir(graphs))
        @test_throws ErrorException Dynare.occbin_graph!(context; graph_format = ["jpg"])
    end

    @testset "intended results where MATLAB fails, and errors" begin
        message(f) = try
            f(); ""
        catch e
            sprint(showerror, e)
        end
        context = contexts["nkm_graph_all"]
        dup = occbin_graph_fixture("nkm_graph_dup")      # y pi epss
        epsg = occbin_graph_fixture("nkm_graph_epsg")    # c epsg inom (noconstant)
        # several shocks: MATLAB fails ("Index in position 2 is invalid"); Dynare.jl draws them,
        # each as MATLAB draws it alone
        gr = Dynare.occbin_graph!(context; var_list = ["y", "epss", "epsg"], nograph = true)
        f = only(gr.figures)
        @test [p.name for p in f.panels] == ["y", "epss", "epsg"]
        @test (f.nrows, f.ncols) == (3, 1)
        @test compare_panel(f.panels[1], fixture_panel(dup, 1, 1)) <= 1e-9
        @test compare_panel(f.panels[2], fixture_panel(dup, 1, 3)) <= 1e-9
        @test compare_panel(f.panels[3], fixture_panel(epsg, 1, 3)) <= 1e-9
        # a list of shocks only: MATLAB fails on the legend (undefined h2); Dynare.jl's legend
        # names the piecewise path only
        gr = Dynare.occbin_graph!(context; var_list = ["epss"], nograph = true)
        f = only(gr.figures)
        @test f.legend == ["Piecewise Linear"] && (f.nrows, f.ncols) == (1, 1)
        @test compare_panel(only(f.panels), fixture_panel(dup, 1, 3)) <= 1e-9
        # a shock without surprise shocks: MATLAB's error, naming the shock
        @test occursin("epsi was not part of the shocks for OccBin",
                       message(() -> Dynare.occbin_graph!(context; var_list = ["y", "epsi"], nograph = true)))
        # unknown symbols: MATLAB drops them silently and draws the rest (fixtures_nkm_graph_unknown.csv:
        # `occbin_graph y foo;` draws y alone); Dynare.jl does the same, with a warning
        unknown = occbin_graph_fixture("nkm_graph_unknown")
        @test only(unique(r.panel for r in unknown if r.panel > 0)) == 1
        ucontext = @test_logs (:warn, r"neither endogenous nor exogenous variables and are not drawn: foo") match_mode = :any run_occbin_graph_case("nkm_graph_unknown")
        ugr = only(ucontext.results.model_results[1].occbin.graphs)
        @test compare_panel(only(only(ugr.figures).panels), fixture_panel(unknown, 1, 1)) <= 1e-9
        # a parameter is not a variable either
        gr = @test_logs (:warn, r"not drawn: alpha") match_mode = :any Dynare.occbin_graph!(context; var_list = ["y", "alpha"], nograph = true)
        @test compare_panel(only(only(gr.figures).panels), fixture_panel(unknown, 1, 1)) <= 1e-9
        # an option that the manual doesn't list
        @test occursin("option foo is not supported",
                       message(() -> Dynare.occbin_graph!(context, Dict{String, Any}("options" => Dict{String, Any}("graph.foo" => 1)))))
        # no occbin_solver results
        context.results.model_results[1].occbin.simul = nothing
        @test occursin("run occbin_solver first", message(() -> Dynare.occbin_graph!(context; nograph = true)))
    end

    @testset "pltorg.m" begin
        # MATLAB's pltorg for 1 to 9 panels, and the last figure of larger counts
        @test [Dynare.occbin_pltorg(n)[2:3] for n in 1:9] ==
              [(1, 1), (2, 1), (3, 1), (2, 2), (3, 2), (3, 2), (3, 3), (3, 3), (3, 3)]
        @test Dynare.occbin_pltorg(0)[1] == 0
        @test Dynare.occbin_pltorg(18) == (2, 3, 3, 3, 3, 9)
        @test Dynare.occbin_pltorg(13) == (2, 3, 3, 2, 2, 9)
    end
end
