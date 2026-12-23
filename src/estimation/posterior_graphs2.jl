# The graphs of the posterior IRFs (bayesian_irf), of the smoother and forecasts after an MCMC (pm3.m),
# of the forecasts (the forecast command and the forecast option of estimation) and of calib_smoother,
# and the numbers behind each curve.
#
# Ported from Dynare 7.2 (Dynare Team, GPL-3+): matlab/estimation/PosteriorIRF.m (the graph part),
# estimation/PosteriorIRF_core2.m, estimation/pm3.m (which quantities are drawn) and estimation/pm3_core.m,
# estimation/prior_posterior_statistics.m (the pm3 calls: titles, names, variables),
# estimation/prior_posterior_statistics_core.m (the smoothed constant and trend), +forecasts/graph.m and
# +forecasts/run.m, kalman/evaluate_smoother.m (its call of plot_classical_smoother_results.m), dyn_figure.m,
# dyn_saveas.m.
#
# Each graph is first described by a `GraphFigure` (MATLAB's figure name, the subplot grid, for each panel its
# position, title, lines and areas with their data, the axis limits MATLAB sets), which is then drawn with
# Plots.jl and saved. Files: `<model>/graphs/<Name>.<ext>` (see each function for MATLAB's names); MATLAB's
# graph formats eps and fig are saved as PNG, pdf as PDF, none saves nothing.

"""
    GraphSeries

A curve of a graph, as MATLAB draws it: `kind` `:line` (MATLAB's `plot`) or `:area` (MATLAB's `area`, filled
down to `base`, its `BaseValue`; `NaN` for a line), `color` (RGB in [0, 1]; the face colour of an area),
`linestyle` (MATLAB's: `"-"`, `"--"`), `width` (MATLAB's line width), `x`, `y` (MATLAB's `XData`, `YData`).
"""
struct GraphSeries
    kind::Symbol
    color::NTuple{3, Float64}
    linestyle::String
    width::Float64
    base::Float64
    x::Vector{Float64}
    y::Vector{Float64}
end

GraphSeries(x, y; color = (0.0, 0.0, 0.0), linestyle = "-", width = 0.5) =
    GraphSeries(:line, color, linestyle, Float64(width), NaN, collect(Float64, x), collect(Float64, y))
graph_area(x, y, base; color) = GraphSeries(:area, color, "-", 0.5, Float64(base), collect(Float64, x), collect(Float64, y))

"""
    GraphPanel

A panel (MATLAB's subplot) of a graph: its `position` in the figure's grid (MATLAB's `subplot(nr, nc,
position)`), `title`, the curves `series` in the order they are drawn, and the axis limits that MATLAB sets
(`xlim`, `ylim`; `nothing` where MATLAB leaves the limits automatic).
"""
struct GraphPanel
    position::Int
    title::String
    series::Vector{GraphSeries}
    xlim::Union{Nothing, NTuple{2, Float64}}
    ylim::Union{Nothing, NTuple{2, Float64}}
end

"""
    GraphFigure

A figure: MATLAB's figure `name`, the file `name` Dynare.jl saves it under (`file`, in `<model>/graphs`, without
extension) and the one MATLAB uses (`matlab_file`: folder and name, without extension), the subplot grid `nr` ×
`nc`, the `panels`, and the `files` written (none with `nograph` or `graph_format = none`).
"""
mutable struct GraphFigure
    name::String
    file::String
    matlab_file::String
    nr::Int
    nc::Int
    panels::Vector{GraphPanel}
    files::Vector{String}
end

const MATLAB_BLACK = (0.0, 0.0, 0.0)
const MATLAB_GREEN = (0.0, 1.0, 0.0)
const MATLAB_BLUE = (0.0, 0.0, 1.0)

# draws one GraphFigure with Plots.jl, saves it in `path` for each format; returns the files
function draw_graph_figure!(fig::GraphFigure, path::AbstractString, formats; display::Bool = GRAPH_DISPLAY[])
    sp = [blank_panel() for _ in 1:(fig.nr * fig.nc)]
    for panel in fig.panels
        p = Plots.plot(legend = false, title = panel.title, titlefontsize = 9)
        for s in panel.series
            c = Plots.RGB(s.color...)
            ls = s.linestyle == "--" ? :dash : s.linestyle == ":" ? :dot : :solid
            if s.kind == :area
                Plots.plot!(p, s.x, s.y, fillrange = s.base, fillcolor = c, linecolor = :black, linewidth = s.width)
            else
                Plots.plot!(p, s.x, s.y, color = c, linestyle = ls, linewidth = s.width)
            end
        end
        panel.xlim === nothing || panel.xlim[1] < panel.xlim[2] && Plots.plot!(p, xlims = panel.xlim)
        panel.ylim === nothing || panel.ylim[1] < panel.ylim[2] && Plots.plot!(p, ylims = panel.ylim)
        sp[panel.position] = p
    end
    pl = Plots.plot(sp..., layout = (fig.nr, fig.nc), size = (900, 900), plot_title = fig.name, plot_titlefontsize = 10)
    files = String[]
    for ext in graph_file_extensions(formats)
        file = joinpath(path, "$(fig.file).$(ext)")
        Plots.savefig(pl, file)
        push!(files, file)
    end
    display && graph_display(pl)
    fig.files = files
    return files
end

function draw_graph_figures!(figs::Vector{GraphFigure}, context::Context, formats; display::Bool = GRAPH_DISPLAY[])
    isempty(figs) && return figs
    path = estimation_graph_path(context)
    for fig in figs
        draw_graph_figure!(fig, path, formats; display = display)
    end
    return figs
end

#
# MATLAB's graph options, which persist from command to command (options_.nograph, options_.nodisplay,
# options_.graph_format)
#

"""
    persistent_graph_options(context) -> (nograph, nodisplay, graph_format, plot_priors)

MATLAB's `options_.nograph`, `options_.nodisplay`, `options_.graph_format` and `options_.plot_priors` as the
commands before have left them: each is set by a command that has the option (`stoch_simul`, `estimation`,
`forecast`) and stays for the commands after it (the preprocessor writes them into MATLAB's global
`options_`); defaults `false`, `false`, `["eps"]`, `true`. `calib_smoother`, which has none of these options, and `forecast` use them.
"""
persistent_graph_options(context::Context) =
    get(context.workspaces, :persistent_graph_options,
        (nograph = false, nodisplay = false, graph_format = ["eps"], plot_priors = true))

"""
    record_graph_options!(context, options)

Records the options `nograph`, `nodisplay` and `graph_format` of a command (the preprocessor's JSON options)
in [`persistent_graph_options`](@ref), as MATLAB's `options_` keeps them.
"""
function record_graph_options!(context::Context, options::AbstractDict)
    p = persistent_graph_options(context)
    nograph = p.nograph || (get(options, "nograph", false) in (true, 1))
    nodisplay = p.nodisplay || (get(options, "nodisplay", false) in (true, 1))
    graph_format = p.graph_format
    if haskey(options, "graph_format")
        v = options["graph_format"]
        graph_format = String.(v isa AbstractDict ? v["symbol_list"] : v isa AbstractVector ? v : [v])
    end
    context.workspaces[:persistent_graph_options] = (nograph = nograph, nodisplay = nodisplay, graph_format = graph_format,
                                                     plot_priors = p.plot_priors)
    return nothing
end

# the estimation command's options (EstimationOptions) into the persistent graph options: nograph and
# nodisplay when set, graph_format when it is not the default
function record_graph_options!(context::Context, options::EstimationOptions)
    p = persistent_graph_options(context)
    context.workspaces[:persistent_graph_options] =
        (nograph = p.nograph || options.nograph, nodisplay = p.nodisplay || options.nodisplay,
         graph_format = options.graph_format == ["eps"] ? p.graph_format : copy(options.graph_format),
         plot_priors = p.plot_priors && options.plot_priors)
    return nothing
end

#
# Posterior IRFs (PosteriorIRF.m, PosteriorIRF_core2.m)
#

"""
    posterior_irf_figures(r, exogenous_names; threshold = 1e-10, relative_irf = false) -> Vector{GraphFigure}

The figures of the posterior IRFs `r` ([`PosteriorIRFResults`](@ref)) as MATLAB draws them (ported from
matlab/estimation/PosteriorIRF_core2.m, Dynare 7.2, without the DSGE-VAR IRFs): for each shock of the model
(`exogenous_names`, in declaration order: the shocks not in `irf_shocks` have zero responses, which MATLAB
skips by the threshold, unless `threshold <= 0`) the variables whose posterior mean response reaches
`threshold` in absolute value somewhere (`irf_plot_threshold`), nine panels a figure on a 3 × 3 grid: the HPD
band (two areas from `min(HPDinf)`: HPDsup in grey, HPDinf in white; none when the HPD bounds are `NaN`), then
the mean in black (width 3); x from 1 to the horizon, y tight (MATLAB's `axis tight`). Figure names
"Orthogonalized shock to <shock>" ("Relative response to orthogonalized shock to <shock>" with
`relative_irf`); files `Bayesian_IRF_<shock>_<k>` (MATLAB: `<model>/Output/<model>_Bayesian_IRF_<shock>_<k>`).
"""
function posterior_irf_figures(r::PosteriorIRFResults, exogenous_names::Vector{String};
                               threshold::Real = 1e-10, relative_irf::Bool = false)
    horizon = size(r.irf.mean, 1)
    nvar = length(r.variables)
    x = collect(1.0:horizon)
    figs = GraphFigure[]
    for shock in exogenous_names
        k = findfirst(==(shock), r.shocks)
        # MATLAB's MeanIRF and HPDIRF are zeros for the shocks it didn't compute
        mean_irf(j) = k === nothing ? zeros(horizon) : r.irf.mean[:, j, k]
        hpd(j) = k === nothing ? (zeros(horizon), zeros(horizon)) : (r.irf.hpd_inf[:, j, k], r.irf.hpd_sup[:, j, k])
        selected = [j for j in 1:nvar if maximum(abs, mean_irf(j)) >= threshold]
        name = (relative_irf ? "Relative response to orthogonalized shock to " : "Orthogonalized shock to ") * shock
        for (figunumber, chunk) in enumerate(Iterators.partition(selected, 9))
            panels = GraphPanel[]
            for (position, j) in enumerate(chunk)
                m = mean_irf(j)
                lo, hi = hpd(j)
                series = GraphSeries[]
                ylo, yhi = minimum(m), maximum(m)
                if !isnan(minimum(lo))
                    base = minimum(lo)
                    push!(series, graph_area(x, hi, base; color = (0.9, 0.9, 0.9)))
                    push!(series, graph_area(x, lo, base; color = (1.0, 1.0, 1.0)))
                    ylo = min(ylo, base, minimum(hi))
                    yhi = max(yhi, base, maximum(hi), maximum(lo))
                end
                push!(series, GraphSeries(x, m; color = MATLAB_BLACK, width = 3))
                push!(panels, GraphPanel(position, r.variables[j], series, (1.0, Float64(horizon)), (ylo, yhi)))
            end
            push!(figs, GraphFigure(name, "Bayesian_IRF_$(shock)_$(figunumber)",
                                    "Output/<model>_Bayesian_IRF_$(shock)_$(figunumber)", 3, 3, panels, String[]))
        end
    end
    return figs
end

"""
    posterior_irf_graph_results(context = context)

The figures of the posterior IRFs of the last estimation command (a vector of [`GraphFigure`](@ref), empty
when none were drawn), `nothing` without `bayesian_irf`.
"""
posterior_irf_graph_results(context::Context = context) = get(context.workspaces, :posterior_irf_graphs, nothing)

"""
    plot_posterior_irf!(context, r, options)

The graphs of `estimation(bayesian_irf)` (MATLAB's PosteriorIRF.m: unless `nograph` or `posterior_nograph`),
see [`posterior_irf_figures`](@ref); `options` an [`EstimationOptions`](@ref) (`irf_plot_threshold`,
`relative_irf`, `graph_format`). Stores the figures ([`posterior_irf_graph_results`](@ref)).
"""
function plot_posterior_irf!(context::Context, r::PosteriorIRFResults, options)
    figs = GraphFigure[]
    if !options.nograph && !options.posterior_nograph
        figs = posterior_irf_figures(r, String.(get_exogenous(context.symboltable)); threshold = options.irf_plot_threshold,
                                     relative_irf = options.relative_irf)
        draw_graph_figures!(figs, context, options.graph_format)
    end
    context.workspaces[:posterior_irf_graphs] = figs
    return figs
end

#
# The smoother and forecasts after an MCMC (pm3.m, pm3_core.m)
#

"""
    pm3_figures(mean, deciles, titles, tit1, name3, suffixes; per_figure = 9, nn = 3) -> Vector{GraphFigure}

The figures of matlab/estimation/pm3_core.m (Dynare 7.2) for one quantity: `mean` (periods × variables),
`deciles` (9 × periods × variables), the panel `titles`, MATLAB's `tit1` (the first figure's name, with " 1")
and `name3` (the later figures' names, with their number, and the files `<name3>_<suffix of the figure's last
variable>`; MATLAB: `<model>/graphs/<model>_<name3>_<suffix>`). A variable whose mean is `NaN` everywhere has
no panel; a figure is saved when it holds `per_figure` panels or at the last variable (even empty, as MATLAB).
Each panel: the nine deciles in green (width 0.5), the mean in black (width 1), x from 1 to the number of
periods.
"""
function pm3_figures(mean::AbstractMatrix, deciles::AbstractArray{<:Real, 3}, titles::Vector{String}, tit1::String,
                     name3::String, suffixes::Vector{String}; per_figure::Integer = 9, nn::Integer = 3)
    n2, nvar = size(mean)
    x = collect(1.0:n2)
    figs = GraphFigure[]
    name = "$tit1 1"
    panels = GraphPanel[]
    subplotnum = 0
    figunumber = 0
    for i in 1:nvar
        if !all(isnan, view(mean, :, i))
            subplotnum += 1
            series = [GraphSeries(x, deciles[k, :, i]; color = MATLAB_GREEN, width = 0.5) for k in 1:9]
            push!(series, GraphSeries(x, mean[:, i]; color = MATLAB_BLACK, width = 1))
            push!(panels, GraphPanel(subplotnum, titles[i], series, (1.0, Float64(n2)), nothing))
        end
        if subplotnum == per_figure || i == nvar
            push!(figs, GraphFigure(name, "$(name3)_$(suffixes[i])", "graphs/<model>_$(name3)_$(suffixes[i])", nn, nn,
                                    panels, String[]))
            panels = GraphPanel[]
            subplotnum = 0
            figunumber += 1
            name = "$name3 $(figunumber + 1)"
        end
    end
    return figs
end

"""
    posterior_smoother_figures(ps, variables, varobs) -> Vector{GraphFigure}

The figures of the smoother and forecasts after an MCMC, as matlab/estimation/prior_posterior_statistics.m
calls pm3.m (Dynare 7.2), in its order: with the smoother, the smoothed variables (`SmoothedVariables`), the
smoothed shocks (all shocks, `SmoothedShocks`), the smoothed constant (`Constant`: the steady state of each
draw), the smoothed trend (`Trend`: zero for the observed variables of `variables`, which alone have panels),
the updated variables (`UpdatedVariables`), the smoothed measurement errors (`SmoothedMeasurementErrors`,
panels `SE_EOBS_<variable>`, with estimated measurement errors), the OccBin regimes (`Occbin_Regime`,
`Occbin_Realtime_Regime`: duration and start, two panels on a 2 × 2 grid); with `filter_step_ahead`
(`filtered_vars`), the one-step-ahead filtered variables (`FilteredVariables`); with `forecast`, the mean and
point forecasts (`MeanForecast`, `PointForecast`) and, with measurement errors, the point forecasts with them
(`PointForecastME`, the observed variables of `variables` in alphabetical order, as MATLAB's `intersect`).
`variables` are MATLAB's `options_.varlist` (the estimation's variable list); quantities that are `NaN`
everywhere (the updated variables of the inversion filter) have no figure, as MATLAB. The trend coefficients,
initial state and state uncertainty have none either.
"""
function posterior_smoother_figures(ps::PosteriorSmootherResults, variables::Vector{String}, varobs::Vector{String};
                                    smoother::Bool = true)
    figs = GraphFigure[]
    endo, exo = ps.endogenous_names, ps.exogenous_names
    function add!(pm, names, cols, titles, tit1, name3; per_figure = 9, nn = 3)
        pm === nothing && return
        mean = pm.mean[:, cols]
        all(isnan, mean) && return
        append!(figs, pm3_figures(mean, pm.deciles[:, :, cols], titles, tit1, name3, titles;
                                  per_figure = per_figure, nn = nn))
    end
    vcols = [let k = findfirst(==(v), endo); k === nothing ? error("estimation: $v is not an endogenous variable") : k end
             for v in variables]
    if smoother
        add!(ps.smoothed_variables, endo, vcols, variables, "Smoothed variables", "SmoothedVariables")
        add!(ps.smoothed_shocks, exo, collect(1:length(exo)), copy(exo), "Smoothed shocks", "SmoothedShocks")
        add!(ps.constant, endo, vcols, variables, "Smoothed constant", "Constant")
        add!(ps.trend, endo, vcols, variables, "Smoothed trend", "Trend")
        add!(ps.updated_variables, endo, vcols, variables, "Updated Variables", "UpdatedVariables")
        if ps.smoothed_measurement_errors !== nothing
            names = ["SE_EOBS_$v" for v in ps.observed_names]
            add!(ps.smoothed_measurement_errors, names, collect(1:length(names)), names, "Smoothed measurement errors",
                 "SmoothedMeasurementErrors")
        end
        if ps.occbin_regime !== nothing
            for (pm, tit1, name3) in ((ps.occbin_regime, "OccBin regime", "Occbin_Regime"),
                                      (ps.occbin_realtime_regime, "OccBin realtime regime", "Occbin_Realtime_Regime"))
                all(isnan, pm.mean) && continue
                append!(figs, pm3_figures(pm.mean, pm.deciles, ["duration", "start"], tit1, name3, ["", ""];
                                          per_figure = 2, nn = 2))
            end
        end
    end
    if ps.filtered_variables !== nothing
        add!(ps.filtered_variables, endo, vcols, variables, "One step ahead forecast (filtered variables)",
             "FilteredVariables")
    end
    if ps.mean_forecast !== nothing
        add!(ps.mean_forecast, endo, vcols, variables, "Forecasted variables (mean)", "MeanForecast")
        add!(ps.point_forecast, endo, vcols, variables, "Forecasted variables (point)", "PointForecast")
        if ps.point_forecast_me !== nothing
            me_vars = sort(intersect(varobs, variables))
            if !isempty(me_vars)
                cols = [findfirst(==(v), ps.observed_names) for v in me_vars]
                add!(ps.point_forecast_me, ps.observed_names, cols, me_vars, "Forecasted variables (point) with ME",
                     "PointForecastME")
            end
        end
    end
    return figs
end

"""
    posterior_smoother_graph_results(context = context)

The figures of the smoother and forecasts after the MCMC of the last estimation command (a vector of
[`GraphFigure`](@ref), empty when none were drawn), `nothing` when that smoother didn't run.
"""
posterior_smoother_graph_results(context::Context = context) = get(context.workspaces, :posterior_smoother_graphs, nothing)

"""
    plot_posterior_smoother!(context, ps, variables, options)

The graphs of the smoother and forecasts after an MCMC (MATLAB's pm3.m: unless `nograph` or
`posterior_nograph`), see [`posterior_smoother_figures`](@ref). Stores the figures
([`posterior_smoother_graph_results`](@ref)).
"""
function plot_posterior_smoother!(context::Context, ps::PosteriorSmootherResults, variables::Vector{String}, options)
    figs = GraphFigure[]
    if !options.nograph && !options.posterior_nograph
        figs = posterior_smoother_figures(ps, variables, String.(context.work.observed_variables);
                                          smoother = options.smoother)
        draw_graph_figures!(figs, context, options.graph_format)
    end
    context.workspaces[:posterior_smoother_graphs] = figs
    return figs
end

#
# Forecasts (+forecasts/graph.m)
#

"""
    forecast_figures(fr) -> Vector{GraphFigure}

The figures of matlab/+forecasts/graph.m (Dynare 7.2) for the forecasts `fr` ([`ForecastResults`](@ref)):
twelve panels a figure on a 3 × 4 grid, one per variable of the list (`fr.variables`), each with the mean
forecast and the lower and upper bounds of the band, all three blue lines, periods 1 to the horizon (no
history); figure names "Forecasts (I)", "Forecasts (2)", ..., files `forcst_<k>` (MATLAB:
`<model>/graphs/forcst<k>`). With measurement errors, the same for the observed variables of the list with the
bands including them: "Forecasts including ME (I)", files `forcst_ME_<k>` (MATLAB: `forcst_ME<k>`).
"""
function forecast_figures(fr::ForecastResults)
    figs = GraphFigure[]
    x = collect(1.0:fr.horizon)
    function figures!(vars, lower, upper, title, file)
        isempty(vars) && return
        for (k, chunk) in enumerate(Iterators.partition(vars, 12))
            panels = GraphPanel[]
            for (position, v) in enumerate(chunk)
                series = [GraphSeries(x, fr.Mean[v]; color = MATLAB_BLUE), GraphSeries(x, lower[v]; color = MATLAB_BLUE),
                          GraphSeries(x, upper[v]; color = MATLAB_BLUE)]
                push!(panels, GraphPanel(position, v, series, (1.0, Float64(length(upper[v]))), nothing))
            end
            name = k == 1 ? "$title (I)" : "$title ($k)"
            push!(figs, GraphFigure(name, "$(file)_$(k)", "graphs/$(file)$(k)", 3, 4, panels, String[]))
        end
    end
    figures!(fr.variables, fr.HPDinf, fr.HPDsup, "Forecasts", "forcst")
    # +forecasts/run.m stores HPDinf_ME for the observed variables of the list, in the list's order
    figures!([v for v in fr.variables if haskey(fr.HPDinf_ME, v)], fr.HPDinf_ME, fr.HPDsup_ME,
             "Forecasts including ME", "forcst_ME")
    return figs
end

"""
    forecast_graph_results(context = context)

The figures of the last forecasts (`forecast` command or the `forecast` option of `estimation` without MCMC;
a vector of [`GraphFigure`](@ref), empty with `nograph`), `nothing` if there are none.
"""
forecast_graph_results(context::Context = context) = get(context.workspaces, :forecast_graphs, nothing)

#
# calib_smoother (evaluate_smoother.m calls plot_classical_smoother_results.m)
#

"""
    plot_calib_smoother_results!(context, observations; smoother = true)

The graphs of `calib_smoother` (MATLAB: matlab/kalman/evaluate_smoother.m, Dynare 7.2): first, with estimated
parameters that have priors, the prior densities ([`plot_priors`](@ref), as estimation/dynare_estimation_init.m
draws them, unless `plot_priors = 0` in an earlier estimation command); then plot_classical_smoother_results.m
after the smoother, unless the OccBin smoother failed: the smoothed shocks,
the smoothed measurement errors (with estimated standard deviations of measurement errors) and the observed
variables with their smoothed values, as the estimation command draws them
([`plot_classical_smoother_results!`](@ref), results in [`smoother_graph_results`](@ref)). `calib_smoother`
has no graph option: MATLAB's `options_.nograph`, `options_.nodisplay` and `options_.graph_format` as earlier
commands left them ([`persistent_graph_options`](@ref)).
"""
function plot_calib_smoother_results!(context::Context, observations; smoother::Bool = true)
    p = persistent_graph_options(context)
    display = GRAPH_DISPLAY[]
    p.nodisplay && (GRAPH_DISPLAY[] = false)
    try
        ep = context.work.estimated_parameters
        !p.nograph && p.plot_priors && length(ep) > 0 && length(ep.prior) == length(ep) &&
            plot_priors(context = context, formats = p.graph_format)
        smoother && plot_classical_smoother_results!(context, observations, nothing,
                                                     (nograph = p.nograph, graph_format = p.graph_format))
    finally
        GRAPH_DISPLAY[] = display
    end
    return nothing
end
