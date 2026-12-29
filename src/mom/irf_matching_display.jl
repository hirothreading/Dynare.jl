# What method_of_moments(mom_method = irf_matching) prints and draws. Ported from matlab/+mom/print_info_on_estimation_settings.m,
# display_comparison_moments_irfs.m, graph_comparison_irfs.m (Dynare 7.2).

function print_irf_matching_settings(options::MomOptions, npar::Int, nmoments::Int, bayesian::Bool)
    println("---------------------------------------------------")
    println("$(bayesian ? "Bayesian" : "Frequentist") Impulse Response Function Matching with")
    print_mom_optimizers(options)
    println("  - number of matched IRFs: $nmoments")
    println("  - number of parameters: $npar\n")
    return nothing
end

# the optimizers and the order of the solution
function print_mom_optimizers(options::MomOptions)
    for (k, a) in enumerate(options.optimizers)
        println("  $(k == 1 ? "- optimizer (mode_compute" : "            (additional_optimizer_steps")=$a): $(MOM_OPTIMIZER_NAMES[a])" *
                (options.silent_optimizer ? " (silent)" : "") * (uses_analytic_jacobian(options, a) ? " (using analytical Jacobian)" : ""))
    end
    o = options.solution
    println("  - stochastic simulations with perturbation order: $(o.order)" * (o.order > 1 && o.pruning ? " (with pruning)" : ""))
    return nothing
end

"""
    display_comparison_irfs(results::IRFMatchingResults)

The table of the matched IRFs, data and model (matlab/+mom/display_comparison_moments_irfs.m, Dynare 7.2).

Difference from MATLAB: each row has the name of its own IRF. MATLAB writes the names in the order of the `matched_irfs` block beside values in
the order of the shocks, the observed variables and the periods, so that they don't match when the two orders differ.
"""
function display_comparison_irfs(results::IRFMatchingResults)
    d = results.data
    table = Matrix{Any}(undef, length(d.data) + 1, 3)
    table[1, :] = ["IRF", "Data", "Model"]
    for (i, (v, s, p)) in enumerate(d.labels)
        table[i + 1, :] = ["$v $s ($p)", d.data[i], results.model_moments[i]]
    end
    println()
    dynare_table(table, "COMPARISON OF MATCHED DATA IRFS AND MODEL IRFS")
    return nothing
end

"""
    graph_comparison_irfs(context, results, options) -> files

For each shock of the `matched_irfs` block, the figures of the matched IRFs (points) and of the model's IRFs (line) of its variables, nine per figure
at most, saved in `<model>/graphs/<model>_matched_irf_<shock><figure>` (matlab/+mom/graph_comparison_irfs.m, Dynare 7.2; shocks and variables in
alphabetical order, as there).
"""
function graph_comparison_irfs(context::Context, results::IRFMatchingResults, options::MomOptions)
    d = results.data
    varobs = context.work.observed_variables
    shocks = String.(get_exogenous(context.symboltable))
    path = estimation_graph_path(context)
    fname = results_fname(context)
    files = String[]
    for shock in sort(unique(l[2] for l in d.labels))
        variables = sort(unique(l[1] for l in d.labels if l[2] == shock))
        nbplt, nr, nc, lr, lc, nstar = matlab_pltorg(length(variables))
        for fig in 1:nbplt
            last_figure = nbplt > 1 && fig == nbplt
            rows, cols = last_figure ? (lr, lc) : (nr, nc)
            sp = [blank_panel() for _ in 1:(rows * cols)]
            for (k, v) in enumerate(variables[((fig - 1) * nstar + 1):min(fig * nstar, end)])
                at = findall(l -> l[1] == v && l[2] == shock, d.labels)
                model = results.irf_model_varobs[:, findfirst(==(v), varobs), findfirst(==(shock), shocks)]
                p = Plots.plot(1:d.horizon, model, color = :black, linewidth = 2, label = "Model", title = v, titlefontsize = 9,
                               legend = k == 1 ? :best : false)
                Plots.scatter!(p, [d.labels[i][3] for i in at], d.data[at], markershape = :hexagon, markersize = 4, color = "#4D4D4D", label = "Data")
                Plots.hline!(p, [0.0], color = :red, linewidth = 1, label = "")
                sp[k] = p
            end
            pl = Plots.plot(sp..., layout = (rows, cols), size = (900, 900), plot_title = "IRF matching shock to $shock figure $fig")
            append!(files, save_estimation_graph(pl, joinpath(path, "$(fname)_matched_irf_$(shock)$(fig)"), options.graph_format))
        end
    end
    return files
end

"""
    irf_matching_mode_check(problem, results, ep, options) -> ModeCheckResults

The option `mode_check` (matlab/estimation/mode_check.m, Dynare 7.2, as run.m calls it): minus the objective, and the same less the log prior, on a
grid around the mode for each parameter in turn.
"""
function irf_matching_mode_check(problem::IRFMatchingProblem, results::IRFMatchingResults, ep::EstimatedParameters, options::MomOptions)
    mode = results.mode
    value(x) = (v = problem.values[1](x[problem.perm]).fval; isfinite(v) ? v : NaN)
    fval = value(mode)
    @printf("\nMODE CHECK\n\nFval obtained by the optimization routine: %f\n", fval)
    lb, ub = problem.lb[problem.iperm], problem.ub[problem.iperm]
    dy = logpriordensity(mode, ep)
    grids, logpost, loglik = Vector{Float64}[], Vector{Float64}[], Vector{Float64}[]
    for k in eachindex(mode)
        z = mode_check_grid(mode[k], lb[k], ub[k], declared_prior_moments(ep, k)[2], options.mode_check_neighbourhood_size,
                            options.mode_check_symmetric_plots, options.mode_check_number_of_points)
        xx = copy(mode)
        y1, y2 = similar(z), similar(z)
        for (i, zi) in enumerate(z)
            xx[k] = zi
            y1[i] = value(xx)
            y2[i] = y1[i] + logpriordensity(xx, ep) - dy
        end
        push!(grids, z)
        push!(logpost, -y1)
        push!(loglik, -y2)
    end
    return ModeCheckResults(results.names, copy(mode), grids, logpost, loglik, options.mode_check_neighbourhood_size,
                            options.mode_check_symmetric_plots && !isinf(options.mode_check_neighbourhood_size), options.mode_check_number_of_points)
end

function display_irf_matching_mcmc(results::IRFMatchingResults, ep::EstimatedParameters, options::MomOptions)
    s = results.statistics
    for (b, a) in enumerate(s.acceptance_ratio)
        println("Acceptance ratio chain $b: $(round(a, digits = 4))")
    end
    println("\nESTIMATION RESULTS\n")
    @printf("Log data density (Modified Harmonic Mean) is %f.\n", s.log_marginal_density_mhm)
    table = Matrix{Any}(undef, length(results.names) + 1, 5)
    table[1, :] .= ["Parameter", "Prior mean", "Post. mean", "$(round(Int, 100 * options.mcmc_conf_sig))% HPD interval", "Prior stdev"]
    for (i, n) in enumerate(results.names)
        p1, p2 = declared_prior_moments(ep, i)
        table[i + 1, :] .= [n, p1, s.mean[i], ClosedInterval(s.hpd_lb[i], s.hpd_ub[i]), p2]
    end
    dynare_table(table, "Posterior statistics")
    return nothing
end

# PlotPosteriorDistributions.m: the prior and posterior densities and the mode
function plot_irf_matching_posterior(context::Context, results::IRFMatchingResults, options::MomOptions)
    ep = context.work.estimated_parameters
    draws, first_kept = results.chains.draws, mh_first_draw(size(results.chains.draws, 1), options.mcmc_drop)
    names = [matlab_plot_name(ep, k) for k in 1:length(ep)]
    posterior = [posterior_kernel_density(vec(draws[first_kept:end, k, :]))[1] for k in 1:length(ep)]
    prior = [hcat(draw_prior_density(ep, k)...) for k in 1:length(ep)]
    return plot_posterior_distributions(context, names, posterior, prior, results.mode, options.graph_format)
end
