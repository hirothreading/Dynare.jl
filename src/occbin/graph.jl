# The occbin_graph command: the paths of the last occbin_solver run, piecewise linear and linear.
# Ported from Dynare 7.2's matlab/+occbin/graph.m, with matlab/pltorg.m, varlist_indices.m,
# dyn_figure.m and dyn_saveas.m (Dynare Team, GPL-3+).
#
# Not ported because occbin_graph doesn't use them: +occbin/plot_regimes.m (called by no 7.2
# code), +occbin/plot_irfs.m (the IRFs of occbin.irf), +occbin/make_chart.m (an older chart
# helper, called by no 7.2 code). graph.m reads only oo_.occbin.simul: the regimes of the OccBin
# smoother are not drawn.

"""
    occbin_pltorg(number) -> (nbplt, nr, nc, lr, lc, nstar)

Ported from matlab/pltorg.m (Dynare 7.2): the number of figures, the subplot grid `nr` × `nc` of
the figures, the grid `lr` × `lc` of the last one (`lr = 0`: the same grid), and the number of
panels per figure, 9. Unlike `pltorg` of `src/graphics.jl`, it keeps MATLAB's values for fewer
than 10 panels (`nstar = 9`, `lr = lc = 0`, a grid that fits the panels).
"""
function occbin_pltorg(number::Integer)
    nrstar, ncstar = 3, 3
    nstar = nrstar * ncstar
    small = ((1, 1), (2, 1), (3, 1), (2, 2), (3, 2), (3, 2), (3, 3), (3, 3), (3, 3))
    if 1 <= number <= 9
        nr, nc = small[number]
        return (1, nr, nc, 0, 0, nstar)
    elseif number % nstar == 0
        return (number ÷ nstar, nrstar, ncstar, nrstar, ncstar, nstar)
    else
        nbplt = cld(number, nstar)
        lr, lc = small[number - (nbplt - 1) * nstar]
        return (nbplt, nrstar, ncstar, lr, lc, nstar)
    end
end

# MATLAB's max/min ignore NaN (NaN only if every value is NaN)
nanmax_matlab(v) = (w = filter(!isnan, v); isempty(w) ? NaN : maximum(w))
nanmin_matlab(v) = (w = filter(!isnan, v); isempty(w) ? NaN : minimum(w))

# the axis limits of graph.m: 1% beyond the extreme values, one unit high if the path is flat
function occbin_graph_ylims(values)
    max_y = nanmax_matlab(values)
    min_y = nanmin_matlab(values)
    y_bottom = min_y - 0.01 * abs(min_y)
    y_top = max_y + 0.01 * abs(max_y)
    y_bottom == y_top && (y_top = y_bottom + 1)
    return (y_bottom, y_top)
end

"""
    occbin_graph_data(context; var_list = String[], steady_state = true) -> Vector{OccbinGraphFigure}

The figures of `occbin_graph` (matlab/+occbin/graph.m, Dynare 7.2) from the results of the last
`occbin_solver` (`results.model_results[1].occbin.simul`), without drawing them.

- `var_list`: endogenous variables and shocks. Empty: every endogenous variable of the model
  (auxiliary variables excluded), in declaration order. The endogenous variables come first, then
  the shocks, each group in the order of the list; a name given twice is kept once, with a
  warning, as MATLAB's varlist_indices.m.
- `steady_state = false` (the `noconstant` option): the endogenous paths minus the steady state.
  Shocks are never shifted.

A shock is drawn as the surprise-shock sequence of `occbin_setup`, padded with zeros to the
simulation length, without a linear path; as in MATLAB its axis limits include zero (graph.m
leaves zeros, not NaN, in the linear column of the shocks). A shock that has no surprise shocks
is an error, as in MATLAB.

Differences from MATLAB Dynare 7.2 (PORTING_STATUS.md, Known discrepancies):
- a name that is neither an endogenous nor an exogenous variable is dropped, as in MATLAB, but
  with a warning (MATLAB says nothing);
- several shocks in the list are drawn (MATLAB fails with "Index in position 2 is invalid":
  graph.m builds its index vector with `NaN(n)`, an n × n matrix);
- a figure whose first panel is a shock gets a legend with "Piecewise Linear" only (MATLAB fails
  on the undefined linear line `h2`, or takes the previous figure's);
- the error for a shock without surprise shocks names that shock (MATLAB names the entry of the
  list at the shock's index in `M_.exo_names`, or fails).
"""
function occbin_graph_data(context::Context; var_list::AbstractVector = String[], steady_state::Bool = true)
    occbin = context.results.model_results[1].occbin
    simul = occbin.simul
    simul === nothing &&
        error("occbin_graph: there are no OccBin simulation results; run occbin_solver first (MATLAB: oo_.occbin.simul does not exist)")
    symboltable = context.symboltable
    model = context.models[1]
    endogenous_names = get_endogenous(symboltable)
    exogenous_names = get_exogenous(symboltable)
    names = isempty(var_list) ? endogenous_names[1:model.original_endogenous_nbr] : String.(var_list)
    # varlist_indices.m with nocheck: endogenous variables, then shocks, first occurrences only
    # a name that is neither is dropped (MATLAB, silently; here with a warning)
    unknown = [v for v in names if !(v in endogenous_names) && !(v in exogenous_names)]
    isempty(unknown) ||
        @warn "occbin_graph: the following symbols are neither endogenous nor exogenous variables and are not drawn: " *
              join(unique(unknown), " ")
    names = [v for v in names if !(v in unknown)]
    twice = unique([v for (k, v) in enumerate(names) if v in names[1:k-1]])
    isempty(twice) ||
        @warn "occbin_graph: the following symbols are specified twice in the variable list and are considered only once: " *
              join(twice, " ")
    list = unique(names)
    i_var = [findfirst(==(v), endogenous_names) for v in list if v in endogenous_names]
    i_exo = [findfirst(==(v), exogenous_names) for v in list if v in exogenous_names]

    nperiods = size(simul.piecewise, 1)
    panels = OccbinGraphPanel[]
    for i in i_var
        piecewise = simul.piecewise[:, i]
        linear = simul.linear[:, i]
        if !steady_state
            piecewise = piecewise .- simul.ys[i]
            linear = linear .- simul.ys[i]
        end
        push!(panels, OccbinGraphPanel(endogenous_names[i], :endogenous, i, piecewise, linear,
                                       (1.0, Float64(nperiods)), occbin_graph_ylims(vcat(piecewise, linear))))
    end
    for j in i_exo
        k = findfirst(==(j), simul.exo_pos)
        k === nothing && error("occbin_graph: $(exogenous_names[j]) was not part of the shocks for OccBin.")
        shocks = simul.shocks_sequence[:, k]
        length(shocks) <= nperiods ||
            error("occbin_graph: the surprise shocks of $(exogenous_names[j]) last longer than the $nperiods simulated periods")
        path = vcat(shocks, zeros(nperiods - length(shocks)))
        # MATLAB's second page of the data holds zeros for the shocks: they enter the axis limits
        push!(panels, OccbinGraphPanel(exogenous_names[j], :exogenous, j, path, nothing,
                                       (1.0, Float64(nperiods)), occbin_graph_ylims(vcat(path, zeros(nperiods)))))
    end

    fname = basename(context.modfileinfo.modfilepath)
    filebase = joinpath(context.modfileinfo.modfilepath, "graphs", fname * "_occbin_")
    (nbplt, nr, nc, lr, lc, nstar) = occbin_pltorg(length(panels))
    figures = OccbinGraphFigure[]
    for fig in 1:nbplt
        rows, cols = (fig == nbplt && lr != 0) ? (lr, lc) : (nr, nc)
        figpanels = panels[(fig - 1) * nstar + 1:min(fig * nstar, length(panels))]
        legend = figpanels[1].linear === nothing ? ["Piecewise Linear"] : ["Piecewise Linear", "Linear"]
        push!(figures, OccbinGraphFigure("OccBin simulated paths, figure $fig", rows, cols, figpanels, legend,
                                         filebase * string(fig)))
    end
    return figures
end

# MATLAB's graph_format (eps, pdf, fig, none): Dynare.jl saves eps and fig as PNG
function occbin_graph_extensions(formats)
    for f in formats
        f in ("eps", "pdf", "fig", "none") ||
            error("occbin_graph: graph_format $f is not supported (MATLAB's formats are eps, pdf, fig and none)")
    end
    return unique([f in ("eps", "fig") ? "png" : f for f in formats if f != "none"])
end

"""
    plot_occbin_graph(figures; formats = ["eps"], nodisplay = false) -> Vector{String}

Draws the figures of `occbin_graph_data` as matlab/+occbin/graph.m does (a dashed zero line, the
piecewise-linear path in solid blue, the linear path in dashed red, the legend in the first
panel) and saves each one as `<model>/graphs/<model>_occbin_<k>.<ext>` (MATLAB's names; eps and
fig are saved as PNG, pdf as PDF, none saves nothing, as `graph_format` elsewhere in Dynare.jl).
Returns the files written.
"""
function plot_occbin_graph(figures::Vector{OccbinGraphFigure}; formats = ["eps"], nodisplay::Bool = false)
    exts = occbin_graph_extensions(formats)
    files = String[]
    isempty(figures) && return files
    mkpath(dirname(first(figures).filename))
    for f in figures
        sp = [Plots.plot(showaxis = false, ticks = false, grid = false) for _ in 1:(f.nrows * f.ncols)]
        for (j, p) in enumerate(f.panels)
            n = length(p.piecewise)
            first_panel = j == 1
            pl = Plots.plot([1, n], [0.0, 0.0]; color = :black, linestyle = :dash, linewidth = 0.5, label = "")
            Plots.plot!(pl, 1:n, p.piecewise; color = :blue, linewidth = 2,
                        label = first_panel ? f.legend[1] : "")
            p.linear === nothing ||
                Plots.plot!(pl, 1:n, p.linear; color = :red, linestyle = :dash, linewidth = 2,
                            label = first_panel && length(f.legend) > 1 ? f.legend[2] : "")
            Plots.plot!(pl; title = p.name, xlims = p.xlims, legend = first_panel ? :best : false)
            all(isfinite, p.ylims) && Plots.plot!(pl; ylims = p.ylims)
            sp[j] = pl
        end
        pl = Plots.plot(sp..., layout = (f.nrows, f.ncols), size = (900, 900), plot_title = f.name)
        nodisplay || graph_display(pl)
        for ext in exts
            file = f.filename * "." * ext
            Plots.savefig(pl, file)
            push!(files, file)
        end
    end
    return files
end

"""
    occbin_graph!(context; var_list = String[], noconstant = false, nograph = false,
                  nodisplay = !GRAPH_DISPLAY[], graph_format = ["eps"]) -> OccbinGraphResults

The `occbin_graph` command (matlab/+occbin/graph.m, Dynare 7.2): the figures of
`occbin_graph_data`, drawn and saved by `plot_occbin_graph`, and stored in
`context.results.model_results[1].occbin.graphs` (one entry per call; MATLAB stores nothing).
`noconstant`: paths in deviations from the steady state. `nograph = true` computes the figures
without drawing or saving them: a keyword of the Julia function only, since MATLAB's graph.m
ignores `options_.nograph` (the `.mod` command always draws, as MATLAB).
"""
function occbin_graph!(context::Context; var_list::AbstractVector = String[], noconstant::Bool = false,
                       nograph::Bool = false, nodisplay::Bool = !GRAPH_DISPLAY[], graph_format = ["eps"])
    occbin_graph_extensions(graph_format)
    figures = occbin_graph_data(context; var_list = var_list, steady_state = !noconstant)
    files = nograph ? String[] : plot_occbin_graph(figures; formats = graph_format, nodisplay = nodisplay)
    gr = OccbinGraphResults(!noconstant, figures, files)
    push!(context.results.model_results[1].occbin.graphs, gr)
    return gr
end

"""
    occbin_graph!(context, field)

Handles the `occbin_graph` statement. The preprocessor (the pinned build and the 7.2 binary
alike) writes the variable list as `symbol_list` and `noconstant` as the option
`graph.steady_state = false`; the option holds for this command only (graph.m works on a copy of
`options_`). As MATLAB, the files are saved whatever `nograph`; Dynare.jl saves PNG files (MATLAB's
default format is eps) and shows them unless an earlier `nodisplay` holds.
"""
function occbin_graph!(context::Context, field::Dict{String, Any})
    steady_state = true
    for (k, v) in get(field, "options", Dict{String, Any}())
        if k == "graph.steady_state"
            steady_state = v == true
        else
            error("occbin_graph: option $(replace(k, "graph." => "")) is not supported")
        end
    end
    var_list = String.(get(field, "symbol_list", String[]))
    occbin_graph!(context; var_list = var_list, noconstant = !steady_state)
    return nothing
end
