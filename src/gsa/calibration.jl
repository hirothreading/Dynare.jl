# The mapping of the restrictions of irf_calibration and moment_calibration: which parameters drive the draws that violate them. Ported from MATLAB Dynare 7.2 (Dynare Team and
# European Commission, GPL-3): matlab/+gsa/map_calibration.m.

"""
    CalibrationMapping

The results of the restrictions on impulse responses and moments, what MATLAB Dynare 7.2 saves in `<model>/gsa/<model>_prior_restrictions.mat`: `mat_irf` and `mat_moment`, for each
restriction the values (draws with a solution x periods or lags, these in increasing order); `indx_irf` and `indx_moment`, whether each of these draws violates each restriction; `filters`,
the [`SensitivityFilter`](@ref)s of the restrictions, then of the pairs of variables with several; `figures`.
"""
struct CalibrationMapping
    restrictions::EndogenousPriorRestrictions
    mat_irf::Vector{Matrix{Float64}}
    mat_moment::Vector{Matrix{Float64}}
    indx_irf::BitMatrix
    indx_moment::BitMatrix
    filters::Vector{SensitivityFilter}
    figures::Vector{SensitivityFigure}
end

# one kind of restriction: IRFs or moments
function map_restrictions!(io::IO, context::Context, o::SensitivityOptions, filters, figures; kind::String, short::String, titles, sample::Matrix{Float64}, names, pair_names,
                           pairs::Vector{NTuple{2, String}}, times::Vector{Vector{Int}}, bounds, values::Vector{Matrix{Float64}}, violated::BitMatrix)
    type = o.pprior ? "prior" : "mc"
    n = size(sample, 1)
    # MATLAB's order of the pairs: that of the names in columns of equal width
    width = maximum(p -> length(p[1]), pairs)
    key(p) = rpad(p[1], width)*p[2]
    couples = sort(unique(pairs); by = key)
    couple = [findfirst(==(p), couples) for p in pairs]
    percent(k) = @sprintf("%4.1f%%", count(k)/n*100)
    function filter!(ok, label, name)
        behaviour, others = findall(ok), findall(!, ok)
        (isempty(behaviour) || isempty(others)) && return nothing
        f = monte_carlo_filtering(io, sample, names, behaviour, others, o; name = "$(type)_$(short)_calib_$name", title = "$type $kind Calib: Parameter(s) driving $label", driving = label,
                                  titles = titles, pair_names = pair_names, print_correlations = true)
        push!(filters, draw_sensitivity_filter!(context, f, sample, titles, Float64[], o))
        return nothing
    end
    span(t, dash) = length(t) == 1 ? string(t[1]) : string(t[1], dash, t[end])
    for (j, (a, b)) in enumerate(pairs)
        label = "$a vs $b($(span(times[j], ":")))"
        ok = .!violated[:, j]
        println(io, percent(ok), " of the $type support matches $kind $label inside [", @sprintf("%4.1f, %4.1f", bounds[j]...), "]")
        filter!(ok, label, "$(a)_vs_$(b)_$(span(times[j], short == "irf" ? "-" : "_"))")
    end
    panels = SensitivityPanel[]
    for (c, (a, b)) in enumerate(couples)
        mine = findall(==(c), couple)
        all_times = vcat(times[mine]...)
        X = reduce(hcat, values[mine])
        if length(all_times) == 1
            j = only(mine)
            lo, hi = max.(min.(bounds[j], maximum(filter(isfinite, X); init = -Inf)), minimum(filter(isfinite, X); init = Inf))
            push!(panels, SensitivityPanel(title = "$a vs $b($(all_times[1]))", lines = [SensitivityLine(x = X[:, 1])], band = ([lo, hi], zeros(2), ones(2))))
            continue
        end
        limits = reduce(vcat, [repeat([bounds[j][1] bounds[j][2]], length(times[j])) for j in mine])
        order = sortperm(all_times)
        t = Float64.(all_times[order])
        moments = [mh_posterior_moments(X[:, k], 0.9) for k in order]
        path(y; more...) = SensitivityLine(; kind = :path, x = t, y = y, more...)
        push!(panels, SensitivityPanel(title = "$a vs $b", band = (t, limits[order, 1], limits[order, 2]),
            lines = [path([maximum(X[:, k]) for k in order]; style = :dash); path([minimum(X[:, k]) for k in order]; style = :dash); path([m.median for m in moments]);
                     [path([m.deciles[d] for m in moments]; width = 0.5) for d in 1:9]; path(zeros(length(t)); color = :red, width = 1.0)]))
        # all the restrictions of the pair together, if one of them is about one period only
        any(j -> length(times[j]) == 1, mine) || continue
        label = "$a vs $b($(short == "irf" ? all_times[1] : minimum(all_times))...$(short == "irf" ? all_times[end] : maximum(all_times)))"
        ok = .!vec(any(violated[:, mine]; dims = 2))
        println(io, percent(ok), " of the $type support matches $kind restrictions $label")
        filter!(ok, label, "$(a)_vs_$(b)_ALL")
    end
    push!(figures, SensitivityFigure("$type evaluation of $(short == "irf" ? "irf" : "moment") restrictions", "$(latex_fname(context))_$(type)_$(short)_restrictions", panels))
    return nothing
end

"""
    calibration_mapping(io, context, o, r::SensitivityResults, restrictions) -> CalibrationMapping

For each restriction of the blocks `irf_calibration` and `moment_calibration`, the share of the draws with a solution that satisfy it, and which parameters drive the violations
([`monte_carlo_filtering`](@ref)); then the same for all the restrictions on a pair of variables together, where one of them is about a single period. The responses and moments were
computed with the solutions of the stability mapping. Ported from matlab/+gsa/map_calibration.m (Dynare 7.2).
"""
function calibration_mapping(io::IO, context::Context, o::SensitivityOptions, r, restrictions::EndogenousPriorRestrictions)
    println(io, "\nSensitivity analysis for calibration criteria\n")
    type = o.pprior ? "prior" : "mc"
    gather(k, q) = [reduce(vcat, [permutedims(v[k][j]) for v in r.restricted]) for j in eachindex(q)]
    violations(M, q) = reduce(hcat, [BitVector([!satisfied(x, q[j].bounds) for x in eachrow(M[j])]) for j in eachindex(q)]; init = falses(length(r.istable), 0))
    mat_irf, mat_moment = gather(1, restrictions.irf), gather(2, restrictions.moment)
    indx_irf, indx_moment = violations(mat_irf, restrictions.irf), violations(mat_moment, restrictions.moment)
    filters, figures = SensitivityFilter[], SensitivityFigure[]
    delete_sensitivity_figures(context, ["$(type)_irf_calib", "$(type)_irf_restrictions", "$(type)_moment_calib", "$(type)_moment_restrictions"])
    parameters = r.names[r.shocks+1:end]
    if !isempty(restrictions.irf)
        println(io, "\nDeleting old IRF calibration plots ...\ndone !\n")
        q = restrictions.irf
        map_restrictions!(io, context, o, filters, figures; kind = "IRF", short = "irf", titles = ("IRF restriction", "NO IRF restriction"), sample = r.lpmat[r.istable, :],
                          names = parameters, pair_names = parameters, pairs = [(x.endogenous, x.exogenous) for x in q], times = [x.periods for x in q], bounds = [x.bounds for x in q],
                          values = mat_irf, violated = indx_irf)
        println(io)
    end
    if !isempty(restrictions.moment)
        println(io, "\nDeleting old MOMENT calibration plots ...\ndone !\n")
        q = restrictions.moment
        # MATLAB's names in the table of the tests: those of the estimation
        ep = context.work.estimated_parameters
        names = matlab_parameter_name.(get_parameter_names(ep))[matlab_parameter_order(ep)]
        map_restrictions!(io, context, o, filters, figures; kind = "MOMENT", short = "moment", titles = ("moment restriction", "NO moment restriction"),
                          sample = [r.lpmat0[r.istable, :] r.lpmat[r.istable, :]], names = names, pair_names = r.names, pairs = [(x.endogenous1, x.endogenous2) for x in q],
                          times = [sort(x.lags) for x in q], bounds = [x.bounds for x in q], values = mat_moment, violated = indx_moment)
        println(io)
    end
    draw_sensitivity_figures!(context, figures, o)
    return CalibrationMapping(restrictions, mat_irf, mat_moment, indx_irf, indx_moment, filters, figures)
end
