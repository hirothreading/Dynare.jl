# The figures of the command sensitivity made of distribution functions and paths: their data, and their drawing with Plots.jl.

"A line of a [`SensitivityPanel`](@ref): `kind` `:path` (`y` at `x`) or `:cdf` (the empirical distribution function of `x`), `:points` (`y` against `x`)."
Base.@kwdef struct SensitivityLine
    kind::Symbol = :cdf
    x::Vector{Float64}
    y::Vector{Float64} = Float64[]
    color::Any = :black
    width::Float64 = 2.0
    style::Symbol = :solid
    label::String = ""
end

"A panel of a figure: its `title`, `lines`, a shaded `band` (`x`, lower and upper bound; two `x` for a range of the axis), a vertical line at `mark` and the limits `xlims` of the axis."
Base.@kwdef struct SensitivityPanel
    title::String
    lines::Vector{SensitivityLine} = SensitivityLine[]
    band::Union{Nothing, NTuple{3, Vector{Float64}}} = nothing
    mark::Union{Nothing, Float64} = nothing
    xlims::Union{Nothing, NTuple{2, Float64}} = nothing
end

"""
    SensitivityFigure(name, file, panels)

A figure of `sensitivity`: its `name`, the `file` below the folder `<model>/gsa` without extension (MATLAB's name), its `panels` and the `files` written.
"""
struct SensitivityFigure
    name::String
    file::String
    panels::Vector{SensitivityPanel}
    files::Vector{String}
end
SensitivityFigure(name, file, panels) = SensitivityFigure(name, file, panels, String[])

function draw_sensitivity_panel(panel::SensitivityPanel)
    pl = Plots.plot(; title = panel.title, titlefontsize = 8, legend = any(l -> !isempty(l.label), panel.lines) ? :best : false, legendfontsize = 5)
    finite(x) = filter(isfinite, x)
    if panel.band !== nothing
        x, lo, hi = panel.band
        ys = vcat((finite(l.kind == :cdf ? [0.0, 1.0] : l.y) for l in panel.lines)..., finite(lo), finite(hi))
        low, high = isempty(ys) ? (0.0, 1.0) : extrema(ys)
        Plots.plot!(pl, x, clamp.(lo, low, high); fillrange = clamp.(hi, low, high), fillcolor = Plots.RGB(0.7, 0.8, 1), linewidth = 0, label = "")
    end
    for l in panel.lines
        style = (color = l.color, linewidth = l.width, linestyle = l.style, label = l.label)
        if l.kind == :cdf
            x = sort(finite(l.x))
            isempty(x) || Plots.plot!(pl, x, (1:length(x)) ./ length(x); seriestype = :steppost, style...)
        elseif l.kind == :points
            Plots.scatter!(pl, l.x, l.y; color = l.color, markersize = 1.5, markerstrokewidth = 0, label = l.label)
        else
            Plots.plot!(pl, l.x, [isfinite(y) ? y : NaN for y in l.y]; style...)
        end
    end
    panel.mark === nothing || Plots.vline!(pl, [panel.mark]; color = :gray, label = "")
    panel.xlims === nothing || panel.xlims[1] >= panel.xlims[2] || !all(isfinite, panel.xlims) || Plots.xlims!(pl, panel.xlims)
    return pl
end

"Draws the figures that have a panel and saves them below `<model>/gsa`, unless the options say no."
function draw_sensitivity_figures!(context::Context, figures::Vector{SensitivityFigure}, o::SensitivityOptions)
    extensions = graph_file_extensions(o.graph_format)
    show_figure = !o.nodisplay && GRAPH_DISPLAY[]
    (o.nograph || (isempty(extensions) && !show_figure)) && return figures
    for f in figures
        isempty(f.panels) && continue
        rows = ceil(Int, sqrt(length(f.panels)))
        columns = cld(length(f.panels), rows)
        pl = Plots.plot(draw_sensitivity_panel.(f.panels)...; layout = Plots.grid(rows, columns), size = (max(500, 320*columns), max(400, 260*rows)), plot_title = f.name,
                        plot_titlefontsize = 9)
        path = joinpath(context.modfileinfo.modfilepath, "gsa", f.file)
        mkpath(dirname(path))
        for e in extensions
            Plots.savefig(pl, "$path.$e")
            push!(f.files, "$path.$e")
        end
        show_figure && graph_display(pl)
    end
    return figures
end

# the files of an earlier run whose name starts with one of `prefixes` in the folder <model>/gsa, as MATLAB: only figures
function delete_sensitivity_figures(context::Context, prefixes::Vector{String})
    folder = joinpath(context.modfileinfo.modfilepath, "gsa")
    isdir(folder) || return nothing
    for file in readdir(folder)
        splitext(file)[2] in (".png", ".pdf", ".eps", ".svg") && any(p -> startswith(file, "$(latex_fname(context))_$p"), prefixes) && rm(joinpath(folder, file))
    end
    return nothing
end
