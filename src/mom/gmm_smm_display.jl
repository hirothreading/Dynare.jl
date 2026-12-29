# What method_of_moments(mom_method = GMM | SMM) prints and draws. Ported from matlab/+mom/print_info_on_estimation_settings.m,
# display_comparison_moments_irfs.m and matlab/estimation/mode_check.m (Dynare 7.2).

function print_moments_settings(options::MomOptions, npar::Int, nmoments::Int, penalized::Bool)
    println("---------------------------------------------------")
    println(options.method == "GMM" ? "General method of moments with" : "Simulated method of moments with")
    println("  - $(options.prefilter ? "centered moments (prefilter=1)" : "uncentered moments (prefilter=0)")")
    options.hp_filter > 0 && @printf("  - HP filter with lambda=%4.1f\n", options.hp_filter)
    options.one_sided_hp_filter > 0 && @printf("  - One-sided HP filter with lambda=%4.1f\n", options.one_sided_hp_filter)
    options.bandpass_filter && @printf("  - Bandpass filter with passband [%4.1f,%4.1f]\n", options.bandpass_passband...)
    penalized && println("  - penalized estimation using deviation from prior mean and weighted with prior precision")
    print_mom_optimizers(options)
    println("  - standard errors: $(options.analytic_standard_errors ? "analytic" : "numerical") derivatives")
    println("  - number of matched moments: $nmoments")
    println("  - number of parameters: $npar\n")
    return nothing
end

"""
    moments_comparison_table(results::MomentsResults) -> String

The table of the moments of the data and of the model, as MATLAB prints it (matlab/+mom/display_comparison_moments_irfs.m, Dynare 7.2).
"""
moments_comparison_table(results::MomentsResults) =
    dyntable_text("Comparison of matched data moments and model moments ($(results.method))", ["Moment", "Data", "Model"], results.data.labels,
                  hcat(results.data.data, results.model_moments), maximum(length, results.data.labels) + 2, 10, 7)

"""
    moments_mode_check(problem, results, ep, options) -> NamedTuple

The option `mode_check` (matlab/estimation/mode_check.m, Dynare 7.2, as run.m calls it): the objective on a grid around the estimates for each parameter in turn
(`objective`, `NaN` where it can't be computed), and the same less the change of the penalty (`distance`; equal to it without `penalized_estimator`).

Difference from MATLAB: mode_check.m adds the change of the penalty instead of taking it out.
"""
function moments_mode_check(problem::IRFMatchingProblem, results::MomentsResults, ep::EstimatedParameters, options::MomOptions)
    mode = results.mode
    value(x) = (v = problem.values[1](x[problem.perm]).fval; isfinite(v) ? v : NaN)
    @printf("\nMINIMUM CHECK\n\nFval obtained by the optimization routine: %f\n", value(mode))
    lb, ub = problem.lb[problem.iperm], problem.ub[problem.iperm]
    penalty0 = moments_penalty(results.penalty, mode)
    grids, objective, distance = Vector{Float64}[], Vector{Float64}[], Vector{Float64}[]
    for k in eachindex(mode)
        p2 = results.penalty === nothing ? declared_prior_moments(ep, k)[2] : results.penalty.std[k]
        z = mode_check_grid(mode[k], lb[k], ub[k], p2, options.mode_check_neighbourhood_size, options.mode_check_symmetric_plots,
                            options.mode_check_number_of_points)
        xx = copy(mode)
        y, d = similar(z), similar(z)
        for (i, zi) in enumerate(z)
            xx[k] = zi
            y[i] = value(xx)
            d[i] = y[i] - (moments_penalty(results.penalty, xx) - penalty0)
        end
        push!(grids, z)
        push!(objective, y)
        push!(distance, d)
    end
    return (names = results.names, mode = copy(mode), grid = grids, objective = objective, distance = distance)
end

function plot_moments_mode_check(context::Context, results::MomentsResults, options::MomOptions)
    mc = results.mode_check
    path = estimation_graph_path(context)
    nbplt, nr, nc, _, _, nstar = pltorg(length(mc.names))
    files = String[]
    for fig in 1:nbplt
        sp = [blank_panel() for _ in 1:(nr * nc)]
        for (j, k) in enumerate(((fig - 1) * nstar + 1):min(fig * nstar, length(mc.names)))
            z, y = mc.grid[k], mc.objective[k]
            p = Plots.plot(z, y, label = "objective", title = mc.names[k], legend = (j == 1))
            results.penalty === nothing || Plots.plot!(p, z, mc.distance[k], label = "distance of the moments")
            Plots.vline!(p, [mc.mode[k]], label = "", color = :cyan)
            bad = isnan.(y)
            any(bad) && any(!, bad) && Plots.scatter!(p, z[bad], fill(minimum(filter(!isnan, y)), count(bad)), color = :red, label = "")
            sp[j] = p
        end
        pl = Plots.plot(sp..., layout = (nr, nc), size = (900, 900), plot_title = "Minimum check plots")
        append!(files, save_estimation_graph(pl, joinpath(path, "CheckPlots_$fig"), options.graph_format))
    end
    return files
end
