# The figures of identification: their data, and their drawing. Ported from MATLAB Dynare 7.2 (Dynare Team, GPL-3): matlab/+identification/plot.m, and for the
# figures and tables of the advanced analysis of a sample matlab/+gsa/monte_carlo_filtering_analysis.m, stability_mapping_univariate.m, smirnov_test.m,
# stability_mapping_bivariate.m and scatter_mcf.m.

"""
    IdentificationPanel

A panel of an [`IdentificationFigure`](@ref): `kind` `:bar` (`values`: a row for each parameter, a column for each group of bars), `:image` (`values[i, j]`, between 0
and 1), `:histogram` (`values`: the numbers it counts) or `:scatter` (the draws `values` and `others`, a column for each parameter); `names` of the parameters along
the axis; `legend` of the columns; `lines`: what is drawn over the bars, each a matrix whose rows are x and y; `ring`: which of them are markers for infinite values
(`:red`, minus infinity, or `:white`), `:dot` for the points on the bars and `:band` for the bounds of a 90 % interval.
"""
Base.@kwdef struct IdentificationPanel
    kind::Symbol = :bar
    title::String = ""
    names::Vector{String} = String[]
    legend::Vector{String} = String[]
    values::Matrix{Float64} = zeros(0, 0)
    others::Matrix{Float64} = zeros(0, 0)
    lines::Vector{Matrix{Float64}} = Matrix{Float64}[]
    ring::Vector{Symbol} = Symbol[]
end

"""
    IdentificationFigure

A figure of `identification`: its `name` (MATLAB's title of the window), the `file` without folder and extension (MATLAB's, after the name of the model), its `panels`
([`IdentificationPanel`](@ref)), from top to bottom, and the `files` written (none with `nograph` or `graph_format = none`).
"""
struct IdentificationFigure
    name::String
    file::String
    panels::Vector{IdentificationPanel}
    files::Vector{String}
end
IdentificationFigure(name, file, panels) = IdentificationFigure(name, file, panels, String[])

# MATLAB's sort: increasing, NaN at the end, equal values in their order
increasing(x) = sortperm(vec(x) .+ 0.0)
relative_to_max(x) = x ./ maximum(filter(!isnan, x); init = -Inf)
log_bars(x...) = log.(hcat(x...)[:, :])

# the bars of a measure relative to the value of the parameter and to the standard deviation of its prior; `unknown`: the infinite values without marker
function strength_panel(title, names, value, prior, is, marked)
    n = length(is)
    columns = all(isnan, prior) ? log_bars(value[is]) : log_bars(value[is], prior[is])
    lines = [[((1:n) .- 0.15)'; log.(value[is])'], [((1:n) .+ 0.15)'; log.(prior[is])']]
    ring = [:dot, :dot]
    for (x, shift) in ((value, -0.15), (prior, 0.15)), (positions, color) in marked(x)
        at = findall(in(positions), is)
        isempty(at) && continue
        push!(lines, [(at .+ shift)'; zeros(length(at))'])
        push!(ring, color)
    end
    return IdentificationPanel(title = title, names = names[is], values = columns, lines = lines, ring = ring,
                               legend = all(isnan, prior) ? ["relative to param value"] : ["relative to param value", "relative to prior std"])
end

"""
    identification_figures(r::IdentificationResults; advanced, title) -> Vector{IdentificationFigure}

The figures of the analysis at one point (matlab/+identification/plot.m, Dynare 7.2, one draw): the identification strength and the sensitivity component; with `advanced` also
the norms of the columns of the Jacobians, the collinearity patterns and the singular vectors of the information matrix.
"""
function identification_figures(r; advanced::Bool = r.options.advanced, title::String = r.parameters)
    h, names, n = r.ide_hess, r.names, length(r.names)
    haskey(h, :ide_strength_dMOMENTS) || return IdentificationFigure[]
    suffix = replace(title, " " => "_", "." => "")
    kind = h.flag_score ? "asymptotic" : "moments"
    is = increasing(h.ide_strength_dMOMENTS)
    known = h.identified_parameter_indices
    infinite(x) = any(k -> isinf(log(x[k])), known) ? [(filter(k -> log(x[k]) == -Inf, known), :red), (filter(k -> log(x[k]) == Inf, known), :white)] : []
    unexpected(x) = any(isinf, log.(x)) ? [(setdiff(findall(isinf, log.(x)), h.sensitivity_zero_pos), :white)] : []
    figures = [IdentificationFigure("$title - Identification using info from observables", "ident_strength_$suffix",
        [strength_panel("Identification strength with $kind Information matrix (log-scale)", names, h.ide_strength_dMOMENTS, h.ide_strength_dMOMENTS_prior, is, infinite),
         strength_panel("Sensitivity component with $kind Information matrix (log-scale)", names, h.deltaM, h.deltaM_prior, is, unexpected)])]
    advanced || return figures
    norms = (r.ide_moments.si_dMOMENTSnorm, r.ide_reducedform.si_dREDUCEDFORMnorm, r.ide_dynamic.si_dDYNAMICnorm)
    if !all(x -> all(isnan, x), norms)
        push!(figures, IdentificationFigure("$title - Sensitivity plot", "sensitivity_$suffix",
            [IdentificationPanel(title = "Sensitivity bars using derivatives (log-scale)", names = names[is], legend = ["Moments", "Model", "LRE model"],
                                 values = log.(100 .* sensitivity_columns(n, norms...)[is, :]))]))
    end
    for k in axes(r.ide_moments.cosndMOMENTS, 2)
        pattern = fill(NaN, n, n)
        for i in 1:n, j in r.ide_moments.pars[i, k]
            isnan(j) || (pattern[i, Int(j)] = r.ide_moments.cosndMOMENTS[i, k])
        end
        push!(figures, IdentificationFigure("$title - Collinearity patterns with $k parameter(s)", "ident_collinearity_$(suffix)_$k",
                                            [IdentificationPanel(kind = :image, names = names, values = pattern)]))
    end
    F = svd(h.AHess)
    which(j) = j < 5 ? n - j + 1 : j - 4
    panels = [IdentificationPanel(title = "Singular value $(matlab_num2str(F.S[which(j)]))", names = names, values = abs.(F.V[:, which(j):which(j)])) for j in 1:min(n, 8)]
    append!(figures, pattern_figures("$title - Identification patterns ($(h.flag_score ? "" : "moments ")Information matrix)", "ident_pattern_$suffix", panels, 4, n < 5, ""))
    return figures
end

# the columns of a sensitivity graph, each relative to its largest value: moments, reduced form, dynamic model (which doesn't have the parameters of the shocks)
function sensitivity_columns(n::Int, moments, reducedform, dynamic)
    column(x) = isempty(x) ? fill(NaN, n) : [fill(NaN, n - length(x)); relative_to_max(x)]
    return [column(moments) column(reducedform) column(dynamic)]
end

# the panels of the smallest and of the largest singular values, in one figure for each
function pattern_figures(name, file, panels, first_figure::Int, one::Bool, only_title)
    one && return [IdentificationFigure(name * only_title, "$(file)_1", panels)]
    return [IdentificationFigure("$name: SMALLEST SV", "$(file)_1", panels[1:first_figure]), IdentificationFigure("$name: HIGHEST SV", "$(file)_2", panels[first_figure+1:end])]
end

"""
    identification_figures(s::IdentificationSample, names, strength; advanced, filtering) -> Vector{IdentificationFigure}

The figures of the sample of parameters `s` (plot.m, several draws): the means of the norms of the columns of the Jacobians, in the order of the identification `strength` at the point;
with `advanced` also the condition numbers, the scatter plots of the parameters behind the large ones (`filtering`: [`condition_number_filtering`](@ref)) and the singular
vectors of the Jacobian of the moments.
"""
function identification_figures(s, names::Vector{String}, strength::AbstractVector; advanced::Bool, filtering = [])
    n = length(names)
    is = increasing(strength)
    average(x) = isempty(x) ? Float64[] : vec(mean(x; dims = 1))
    columns = sensitivity_columns(n, average(s.IDE_MOMENTS.si_dMOMENTSnorm), average(s.IDE_REDUCEDFORM.si_dREDUCEDFORMnorm), average(s.IDE_DYNAMIC.si_dDYNAMICnorm))
    figures = [IdentificationFigure("MC sensitivities", "MC_sensitivity",
        [IdentificationPanel(title = "MC mean of sensitivity measures", names = names[is], values = columns[is, advanced ? (1:3) : (1:1)],
                             legend = advanced ? ["Moments", "Model", "LRE model"] : String[])])]
    advanced || return figures
    conditions(x, what) = IdentificationPanel(kind = :histogram, title = "log10 of Condition number in the $what", values = reshape(log10.(x.cond), :, 1))
    push!(figures, IdentificationFigure("MC Condition Number", "ident_COND",
                                        [conditions(s.IDE_REDUCEDFORM, "model"), conditions(s.IDE_MOMENTS, "moments"), conditions(s.IDE_DYNAMIC, "LRE model")]))
    for f in filtering
        isempty(f.selected) && continue
        push!(figures, IdentificationFigure(f.title, f.name, [IdentificationPanel(kind = :scatter, names = names[f.selected], legend = ["LOW condition nbr", "HIGH condition nbr"],
                                                                                  values = s.pdraws[f.low, f.selected], others = s.pdraws[f.high, f.selected])]))
    end
    nplots = min(n, 8)
    half = cld(nplots, 2)
    S, V = s.IDE_MOMENTS.S, s.IDE_MOMENTS.V
    panels = map(1:nplots) do j
        k = n < 5 || j <= half ? size(V, 3) - j + 1 : j - half
        m = [mh_posterior_moments(abs.(V[:, i, k]), 0.9) for i in 1:n]
        IdentificationPanel(title = "MEAN Singular value $(matlab_num2str(mean(S[:, k])))", names = names, values = reshape([x.median for x in m], :, 1),
                            lines = [[(1:n)'; [Float64(x.hpd_interval[b]) for x in m]'] for b in 1:2], ring = [:band, :band])
    end
    return append!(figures, pattern_figures("MC sample  - MC Identification patterns (moments)", "MC_ident_pattern", panels, half, n < 5, ": HIGHEST SV"))
end

#############################################################################################
# Which parameters are behind large condition numbers
#############################################################################################

"""
    smirnov_test(x1, x2) -> p-value, statistic

The two-sample Kolmogorov-Smirnov test, with the asymptotic distribution. Ported from matlab/+gsa/smirnov_test.m (Dynare 7.2).
"""
function smirnov_test(x1::AbstractVector{Float64}, x2::AbstractVector{Float64})
    a, b = sort(x1), sort(x2)
    d = maximum(x -> abs(searchsortedlast(a, x)/length(a) - searchsortedlast(b, x)/length(b)), [a; b])
    n = length(a)*length(b)/(length(a) + length(b))
    λ = (sqrt(n) + 0.12 + 0.11/sqrt(n))*d
    return clamp(2*sum((-1)^(j - 1)*exp(-2*λ^2*j^2) for j in 1:101), 0.0, 1.0), d
end

# the correlations of the columns of x with a p-value (of the t statistic) below `level`: stability_mapping_bivariate.m
function significant_correlations(x::AbstractMatrix{Float64}, level::Float64)
    n = size(x, 1)
    C = cor(x)
    pvalue(r) = 2*ccdf(TDist(n - 2), abs(r)*sqrt((n - 2)/(1 - r^2)))
    return [(j, i, C[i, j]) for j in axes(x, 2) for i in j+1:size(x, 2) if abs(C[i, j]) > 0 && pvalue(C[i, j]) < level]
end

"""
    condition_number_filtering(io, s::IdentificationSample, names) -> Vector of named tuples

For the dynamic model, the reduced form and the moments: which parameters have another distribution where the condition number of the Jacobian is among the largest tenth
of the sample (Smirnov test, `pvalue` and `statistic`), and which pairs are correlated in one of the two groups of draws (`low`, `high`, from 11 draws in each).
`selected`: the parameters found. Prints the tables. Ported from plot.m and matlab/+gsa/monte_carlo_filtering_analysis.m (Dynare 7.2).
"""
function condition_number_filtering(io::IO, s, names::Vector{String})
    draws = size(s.pdraws, 1)
    cut = 9*draws ÷ 10
    return map((("LRE", "LRE Model", s.IDE_DYNAMIC), ("Model", "Model Solution", s.IDE_REDUCEDFORM), ("Moments", "Model Moments", s.IDE_MOMENTS))) do (name, what, ide)
        title = "MC Highest Condition Number $what"
        order = increasing(ide.cond)
        low, high = order[1:cut], order[cut+1:end]
        tests = [smirnov_test(s.pdraws[low, j], s.pdraws[high, j]) for j in eachindex(names)]
        pvalue, statistic = first.(tests), last.(tests)
        selected = filter(j -> pvalue[j] < 0.1, eachindex(names))
        selected = selected[sortperm(pvalue[selected])]
        isempty(selected) || print(io, "\n", dyntable_text("Smirnov statistics in driving $title", ["Parameter", "d-stat", "p-value"], names[selected],
                                                     [statistic[selected] pvalue[selected]], 3, 16, 3))
        if length(low) > 10 && length(high) > 10
            pairs = map(((low, "LOW condition nbr"), (high, "HIGH condition nbr"))) do (rows, group)
                found = significant_correlations(s.pdraws[rows, :], 0.001)
                print(io, isempty(found) ? "\nNo correlation term with pvalue <0.001 and |corr. coef.| >0 found for $group\n" :
                      "\n" * dyntable_text("Correlation analysis for $group", ["Parameters", "corrcoef"], ["[$(names[j]),$(names[i])]" for (j, i, _) in found],
                                    reshape([c for (_, _, c) in found], :, 1), 0, 7, 3))
                Int[k for (j, i, _) in found for k in (j, i)]
            end
            append!(selected, setdiff(sort!(unique(vcat(pairs...))), selected))
        end
        isempty(selected) || println(io)
        (name = "MC_HighestCondNumber$name", title = title, pvalue = pvalue, statistic = statistic, selected = selected, low = low, high = high)
    end
end

#############################################################################################
# Drawing
#############################################################################################

function draw_identification_panel(panel::IdentificationPanel)
    ticks = (1:length(panel.names), panel.names)
    if panel.kind == :image
        pl = Plots.heatmap(panel.values; clims = (0, 1), yflip = true, color = :jet, background_color_inside = Plots.RGB(0.9, 0.9, 0.9), xticks = ticks, yticks = ticks,
                           xrotation = 90)
    elseif panel.kind == :histogram
        x = filter(isfinite, vec(panel.values))
        pl = isempty(x) ? blank_panel() : Plots.histogram(x; legend = false)
    else
        finite(x) = isfinite(x) ? x : NaN
        m, n = size(panel.values)
        width = 0.8/n
        pl = Plots.plot(; xticks = ticks, xrotation = 90, xlims = (0, m + 1), legend = isempty(panel.legend) ? false : :best)
        for k in 1:n
            Plots.bar!(pl, (1:m) .+ (k - (n + 1)/2)*width, finite.(panel.values[:, k]); bar_width = width, linewidth = 0, label = isempty(panel.legend) ? "" : panel.legend[k])
        end
        for (line, ring) in zip(panel.lines, panel.ring)
            isempty(line) && continue
            x, y = line[1, :], finite.(line[2, :])
            ring == :band ? Plots.plot!(pl, x, y; color = :red, linestyle = :dash, marker = :star, label = "") :
                            Plots.scatter!(pl, x, y; markersize = 3, color = ring == :dot ? :black : ring, markerstrokecolor = :black, label = "")
        end
    end
    return Plots.plot!(pl; title = panel.title, titlefontsize = 9)
end

# the distribution functions on the diagonal, the pairs of parameters elsewhere: LOW in blue, HIGH in red
function draw_scatter_matrix(panel::IdentificationPanel)
    p = length(panel.names)
    plots = map([(j, i) for j in 1:p for i in 1:p]) do (j, i)
        pl = Plots.plot(; legend = false, ticks = i == j == 1 && p == 1, title = j == 1 ? panel.names[i] : "", ylabel = i == 1 ? panel.names[j] : "", titlefontsize = 7, guidefontsize = 7)
        for (x, color) in ((panel.values, :blue), (panel.others, :red))
            i == j ? Plots.plot!(pl, sort(x[:, j]), (1:size(x, 1)) ./ size(x, 1); seriestype = :steppost, color = color) :
                     Plots.scatter!(pl, x[:, i], x[:, j]; markersize = 1.5, markerstrokewidth = 0, color = color)
        end
        pl
    end
    return Plots.plot(plots...; layout = (p, p))
end

"""
    draw_identification_figures!(context, figures, formats; display) -> figures

Draws the figures with Plots.jl and saves them as `<model>/identification/<model>_<file>`, in each of MATLAB's formats `formats` ([`graph_file_extensions`](@ref): eps and fig as PNG).
"""
function draw_identification_figures!(context::Context, figures::Vector{IdentificationFigure}, formats; display::Bool)
    extensions = graph_file_extensions(formats)
    isempty(extensions) && !display && return figures
    path = mkpath(joinpath(context.modfileinfo.modfilepath, "identification"))
    for f in figures
        pl = if f.panels[1].kind == :scatter
            Plots.plot(draw_scatter_matrix(f.panels[1]); size = (900, 900), plot_title = f.name, plot_titlefontsize = 10)
        else
            Plots.plot(draw_identification_panel.(f.panels)...; layout = (length(f.panels), 1), size = (900, max(500, 300*length(f.panels))), plot_title = f.name,
                       plot_titlefontsize = 10)
        end
        for e in extensions
            file = joinpath(path, "$(latex_fname(context))_$(f.file).$e")
            Plots.savefig(pl, file)
            push!(f.files, file)
        end
        display && graph_display(pl)
    end
    return figures
end
