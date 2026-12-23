# The OccBin smoother's own plots: the figures "OccBin smoothed shocks" that the OccBin smoother draws at its
# end, the smoothed shocks of the linear smoother against those of the OccBin (piecewise-linear) smoother.
#
# Ported from Dynare 7.2 (Dynare Team, GPL-3+): matlab/+occbin/DSGE_smoother.m (lines 577-682: when the
# figures are drawn, their content and files), matlab/dyn_figure.m and matlab/dyn_saveas.m. The figures are
# described by `GraphFigure`s (src/estimation/posterior_graphs2.jl) and drawn with Plots.jl.

"""
    OccbinSmootherPlotResults

What one run of the OccBin smoother drew (matlab/+occbin/DSGE_smoother.m, Dynare 7.2, with
`options_.occbin.smoother.plot`): `command` (the command that ran the smoother), the figures
"OccBin smoothed shocks" ([`GraphFigure`](@ref)s: nine panels a figure on a 3 × 3 grid), for each figure
the text boxes MATLAB writes under the panels (`annotations`: text and RGB colour, in MATLAB's order), the
files written (all figures), and the options they were drawn with (MATLAB's `options_.nodisplay` and
`options_.graph_format`).
"""
struct OccbinSmootherPlotResults
    command::String
    figures::Vector{GraphFigure}
    annotations::Vector{Vector{Tuple{String, NTuple{3, Float64}}}}
    files::Vector{String}
    nodisplay::Bool
    graph_format::Vector{String}
end

# the first colour of MATLAB's default axes colour order (a line drawn without a colour; R2026a's, as the
# fixtures of test/parity/occbin_smoother_plots record it) and 'r'
const MATLAB_DEFAULT_BLUE = (0.066, 0.443, 0.745)
const MATLAB_RED = (1.0, 0.0, 0.0)

"""
    occbin_smoother_plot_figures(etahat, linear_etahat, exogenous_names, nobs, fname)
        -> (figures, annotations)

The figures of matlab/+occbin/DSGE_smoother.m (Dynare 7.2, lines 618-677) for the smoothed shocks
`etahat` of the OccBin smoother (`oo_.occbin.smoother.etahat`, shock × period) and those of the linear
smoother `linear_etahat` (`oo_.occbin.linear_smoother.etahat`; `nothing` without the linear smoother):
one panel for each shock whose OccBin smoothed values reach 1e-8 in absolute value somewhere, in
declaration order, nine a figure (3 × 3 grid), named "OccBin smoothed shocks". A panel holds the linear
smoother's shock (solid, MATLAB's first default colour, width 2), the OccBin smoother's (red, dashed,
width 2) and a dashed black zero line from 0 to `nobs`; x limits `[0, nobs]`, title the shock's name.
Text boxes under the panels: "Linear" (blue; for a full figure only with the linear smoother, for the
last figure always, as MATLAB) and "Piecewise" (red). Files: `<fname>_smoothedshocks_occbin<k>`.
"""
function occbin_smoother_plot_figures(etahat::AbstractMatrix, linear_etahat::Union{Nothing, AbstractMatrix},
                                      exogenous_names::AbstractVector, nobs::Integer, fname::AbstractString)
    figures = GraphFigure[]
    annotations = Vector{Tuple{String, NTuple{3, Float64}}}[]
    linear = linear_etahat !== nothing
    T = size(etahat, 2)
    j1 = 0
    panels = GraphPanel[]
    function close_figure!(with_linear::Bool)
        k = length(figures) + 1
        file = "$(fname)_smoothedshocks_occbin$(k)"
        push!(figures, GraphFigure("OccBin smoothed shocks", file, "graphs/$(file)", 3, 3, panels, String[]))
        push!(annotations, vcat(with_linear ? [("Linear", MATLAB_BLUE)] : Tuple{String, NTuple{3, Float64}}[],
                                [("Piecewise", MATLAB_RED)]))
        panels = GraphPanel[]
    end
    for j in axes(etahat, 1)
        maximum(abs, view(etahat, j, :); init = 0.0) > 1e-8 || continue
        j1 += 1
        series = GraphSeries[]
        linear && push!(series, GraphSeries(1:T, view(linear_etahat, j, :); color = MATLAB_DEFAULT_BLUE, width = 2))
        push!(series, GraphSeries(1:T, view(etahat, j, :); color = MATLAB_RED, linestyle = "--", width = 2))
        push!(series, GraphSeries([0, nobs], [0, 0]; color = MATLAB_BLACK, linestyle = "--", width = 0.5))
        push!(panels, GraphPanel(mod1(j1, 9), String(exogenous_names[j]), series, (0.0, Float64(nobs)), nothing))
        # a full figure: MATLAB writes "Linear" only with the linear smoother
        mod(j1, 9) == 0 && close_figure!(linear)
    end
    # the last figure (lines 663-666): both text boxes, whether or not the linear smoother ran
    mod(j1, 9) != 0 && close_figure!(true)
    return figures, annotations
end

"""
    occbin_smoother_plots!(context, command, occbin, smoother, nobs; nodisplay, graph_format)

The plots of the OccBin smoother after a run that stored its results (`occbin.stored`, MATLAB's
condition of DSGE_smoother.m line 577: the smoother converged, cycled, or ran with `smoother_debug` and
more than one iteration, and `error_flag == 0`), when `options_.occbin.smoother.plot` holds
(`context.work.occbin.smoother.plot`, default true): [`occbin_smoother_plot_figures`](@ref) on the
smoothed shocks of `smoother` (a [`SmootherResults`](@ref)) and those of the linear smoother
(`occbin.linear_smoother`), drawn and saved in `<model>/graphs` (graph formats as
[`graph_file_extensions`](@ref): eps and fig as PNG), shown unless `nodisplay`. As MATLAB, `nograph` does
not stop them (DSGE_smoother.m doesn't test `options_.nograph`; pydynare DYNARE_BUGS.md #71). The result,
an [`OccbinSmootherPlotResults`](@ref), is appended to [`occbin_smoother_plot_results`](@ref) and returned
(`nothing` when nothing is drawn).
"""
function occbin_smoother_plots!(context::Context, command::AbstractString, occbin, smoother, nobs::Integer;
                                nodisplay::Bool = false, graph_format = ["eps"])
    (occbin isa OccbinSmootherResults && occbin.stored && smoother !== nothing) || return nothing
    context.work.occbin.smoother.plot || return nothing
    etahat = Matrix{Float64}(transpose(smoother.smoothed_shocks))
    lin = occbin.linear_smoother
    linear_etahat = lin === nothing ? nothing : Matrix{Float64}(transpose(lin.smoothed_shocks))
    figures, annotations = occbin_smoother_plot_figures(etahat, linear_etahat, smoother.exogenous_names, nobs,
                                                        basename(context.modfileinfo.modfilepath))
    files = String[]
    if !isempty(figures)
        display = GRAPH_DISPLAY[] && !nodisplay
        path = estimation_graph_path(context)
        for (fig, annot) in zip(figures, annotations)
            # MATLAB's text boxes under the panels, in the title of the figure
            fig_title = GraphFigure(fig.name * " (" * join(first.(annot), ", ") * ")", fig.file, fig.matlab_file,
                                    fig.nr, fig.nc, fig.panels, String[])
            fig.files = draw_graph_figure!(fig_title, path, graph_format; display = display)
            append!(files, fig.files)
        end
    end
    r = OccbinSmootherPlotResults(String(command), figures, annotations, files, nodisplay, String.(graph_format))
    push!(get!(context.workspaces, :occbin_smoother_plots, OccbinSmootherPlotResults[]), r)
    return r
end

"""
    occbin_smoother_plot_results(context = context) -> Vector{OccbinSmootherPlotResults}

The plots of every run of the OccBin smoother that drew them in this context, oldest first
([`occbin_smoother_plots!`](@ref)).
"""
occbin_smoother_plot_results(context::Context = context) =
    get(context.workspaces, :occbin_smoother_plots, OccbinSmootherPlotResults[])

"""
    set_occbin_smoother_plot!(context, statement)

MATLAB's line `options_.occbin.smoother.plot = <value>;` in the `.mod` file (passed through as a native
statement): switches the OccBin smoother's plots on (`true`, `1`) or off (`false`, `0`). The 7.2
manual's `occbin_setup(smoother_plot)` is not this: matlab/+occbin/setup.m doesn't copy it, and
Dynare.jl raises an error for it.
"""
function set_occbin_smoother_plot!(context::Context, statement::AbstractString)
    m = match(r"^\s*options_\.occbin\.smoother\.plot\s*=\s*(true|false|1|0)\s*;?\s*$", statement)
    m === nothing &&
        error("options_.occbin.smoother.plot: expected `options_.occbin.smoother.plot = true|false|1|0;`, got: $statement")
    context.work.occbin.smoother.plot = m.captures[1] in ("true", "1")
    return nothing
end
