# The mapping of the coefficients of the reduced form (the decision rule) by Monte Carlo filtering. Ported from MATLAB Dynare 7.2 (Dynare Team and European Commission, GPL-3):
# matlab/+gsa/reduced_form_mapping.m, the part with the option threshold_redform.

"""
    ReducedFormMapping

The coefficient of the variable `endogenous` on `variable` (a shock, or with `lagged` the value of an endogenous variable in the period before) in the decision rule: its `values` at the draws
with a solution; which of them are `inside` and `outside` the range `threshold_redform`; `filter`, the [`SensitivityFilter`](@ref) of the two groups, `nothing` if one is empty; and for the case where
one of them has 10 draws at most `extreme`: the parameters whose distribution differs most between the first and the last tenth of the values, with the p-values `extreme_pvalue`.
"""
struct ReducedFormMapping
    endogenous::String
    variable::String
    lagged::Bool
    values::Vector{Float64}
    inside::Vector{Int}
    outside::Vector{Int}
    filter::Union{Nothing, SensitivityFilter}
    extreme::Vector{Int}
    extreme_pvalue::Vector{Float64}
    figures::Vector{SensitivityFigure}
end

# MATLAB's num2str of a vector
function matlab_num2str(x::AbstractVector{<:Real})
    largest = maximum(abs, x)
    digits = largest == 0 || !isfinite(largest) ? 0 : floor(Int, log10(largest))
    format = all(isinteger, x) ? "%$(max(digits + 1, 1) + 2).0f" : (p = clamp(digits + 5, 5, 16); "%$(p + 7).$(p)g")
    return String(strip(join(Printf.format(Printf.Format(format), Float64(v)) for v in x)))
end

function map_reduced_form(io::IO, context::Context, o::SensitivityOptions, X::Matrix{Float64}, names::Vector{String}, y::Vector{Float64}, endogenous::String, variable::String, lagged::Bool)
    type = o.pprior ? "prior" : "mc"
    lo, hi = o.threshold_redform
    range_text = "[$(matlab_num2str([lo, hi]))]"
    inside = findall(v -> lo < v < hi, y)
    outside = findall(v -> v <= lo || v >= hi, y)
    what = "$endogenous vs $variable"
    base = "$(type)_$(endogenous)_vs_$variable"
    folder = joinpath("redform_$type", "$(endogenous)_vs_$(variable)_threshold")
    title = "Reduced Form Mapping (Monte Carlo Filtering): $endogenous vs $(lagged ? "lagged " : "")$variable"
    inner = clamp.([lo, hi], extrema(y)...)
    figures = [SensitivityFigure(title, joinpath(folder, "$(latex_fname(context))_$base"),
                                 [SensitivityPanel(title = "$endogenous vs $(lagged ? "lagged " : "")$variable - threshold [$(matlab_num2str(lo)) $(matlab_num2str(hi))]",
                                                   lines = [SensitivityLine(x = y)], band = (inner, zeros(2), ones(2)))])]
    found = nothing
    if !isempty(inside) && !isempty(outside)
        println(io, @sprintf("%4.1f%%", length(inside)/length(y)*100), " of the $type support matches Reduced Form Mapping (Monte Carlo Filtering) for $what")
        titles = ("inside threshold", "outside threshold")
        found = monte_carlo_filtering(io, X, names, inside, outside, o; name = "$(base)_threshold",
                                      title = "$type Reduced Form Mapping (Monte Carlo Filtering): Parameter(s) driving $what", driving = "Reduced Form Mapping (Monte Carlo Filtering) for $what",
                                      titles = titles, print_correlations = true, pvalue_ks = o.ksstat_redform, pvalue_corr = o.alpha2_redform, alpha2 = o.alpha2_redform)
        draw_sensitivity_filter!(context, found, X, titles, Float64[], o; folder = folder)
    end
    extreme, extreme_pvalue = Int[], Float64[]
    if found === nothing || min(length(inside), length(outside)) <= 10 || isempty(found.selected)
        if isempty(inside)
            println(io, "There are NO MC samples in the desired range $(range_text)!")
        elseif length(inside) <= 10
            println(io, "There are TOO FEW (<=10) MC samples  in the desired range $(range_text)!")
        elseif isempty(outside)
            println(io, "ALL MC samples are in the desired range $(range_text)!")
        elseif length(outside) <= 10
            println(io, "Almost ALL MC samples are in the desired range $(range_text)!\nThere are TOO FEW (<=10) MC samples OUTSIDE the desired range!")
        end
        # redform_mcf: the tenths of the values
        cuts = [-Inf; mh_posterior_moments(y, 0.9).deciles; Inf]
        tenths = [findall(v -> cuts[k] < v <= cuts[k+1], y) for k in 1:10]
        extreme_pvalue = [group_test(X[tenths[1], j], X[tenths[10], j])[1] for j in axes(X, 2)]
        extreme = findall(<(o.ksstat_redform), extreme_pvalue)
        isempty(extreme) && (extreme = [argmin(extreme_pvalue)])
        extreme = extreme[sortperm(extreme_pvalue[extreme])]
        colors = Plots.palette(:jet, 10)
        push!(figures, SensitivityFigure("$type Reduced Form Mapping (Monte Carlo Filtering): Parameter(s) driving $what\nMonte Carlo Filtering for $what",
            joinpath(folder, "$(latex_fname(context))_$(base)_threshold"),
            [SensitivityPanel(title = names[j], lines = [SensitivityLine(x = X[tenths[k], j], color = colors[k], label = i == 1 ? "$k-dec" : "") for k in 1:10]) for (i, j) in enumerate(extreme)]))
    end
    draw_sensitivity_figures!(context, figures, o)
    return ReducedFormMapping(endogenous, variable, lagged, y, inside, outside, found, extreme, extreme_pvalue, figures)
end

"""
    reduced_form_mapping(io, context, o, r::SensitivityResults) -> Vector{ReducedFormMapping}

Which parameters drive the coefficients of the decision rule of the variables `namendo` on the shocks `namexo` and on the lagged variables `namlagendo` into the range
`threshold_redform`. A coefficient that is the same at all the draws is only reported. Ported from matlab/+gsa/reduced_form_mapping.m (Dynare 7.2).

Not available: the mapping without `threshold_redform`, an analysis of variance (also of the logarithms, `logtrans_redform`), which MATLAB Dynare leaves to a separate toolbox
(SS-ANOVA-R of the Joint Research Centre of the European Commission).
"""
function reduced_form_mapping(io::IO, context::Context, o::SensitivityOptions, r)
    table = context.symboltable
    model = context.models[1]
    order = r.order_var
    states = order[model.n_static .+ (1:size(r.T, 2)-model.exogenous_nbr)]
    all_endogenous = String.(get_endogenous(table))[1:model.original_endogenous_nbr]
    everything(list, all) = ":" in list ? all : list
    X = r.lpmat[r.istable, :]
    names = r.names[r.shocks+1:end]
    results = ReducedFormMapping[]
    for endogenous in everything(o.namendo, all_endogenous)
        row = findfirst(==(table[endogenous].orderintype), order)
        for (list, lagged) in ((everything(o.namexo, String.(get_exogenous(table))), false), (everything(o.namlagendo, all_endogenous), true)), variable in list
            println(io, "\n[$endogenous vs $(lagged ? "lagged " : "")$variable]")
            k = table[variable].orderintype
            column = lagged ? findfirst(==(k), states) : length(states) + k
            # not a state variable: as MATLAB, no more than the title
            column === nothing && continue
            y = r.T[row, column, :]
            if maximum(y) - minimum(y) > 1e-10
                push!(results, map_reduced_form(io, context, o, X, names, y, endogenous, variable, lagged))
            else
                println(io, "This entry in the $(lagged ? "transition" : "shock") matrix is CONSTANT = ", Printf.format(Printf.Format("%.3g"), mean(y)))
            end
        end
    end
    return results
end
