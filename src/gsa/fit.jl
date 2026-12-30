# The mapping of the fit: which parameters drive the errors of the one-step ahead forecasts of each observed variable. Ported from MATLAB Dynare 7.2 (Dynare Team and European
# Commission, GPL-3): matlab/+gsa/monte_carlo_filtering.m, scatter_analysis.m and, for the draws, matlab/estimation/prior_posterior_statistics_core.m.

"""
    FitMapping

The fit of the observed variables `variables` at the draws with a solution, what MATLAB Dynare 7.2 saves in `<model>/gsa/<model>_prior.mat` with `rmse = 1`: the log posterior kernel `logpo2`,
the log prior density `lnprior` and the log `likelihood` of each draw; `rmse_MC` and `r2_MC` (draws x variables), the root mean squared errors of the one-step ahead forecasts and the shares
of the variance that these explain, about the steady state; `rmse_mode` and `r2_mode` at the `mode_file` (empty without one); `best`: how many draws are the best ones (`pfilt_rmse`);
`ixx`: for each variable the draws from the best to the worst; `PP`: the p-values of the Smirnov tests between the best draws and the others (parameters x variables); `PPV`: between the best draws for
two variables, for the parameters that matter for both (variables x variables x parameters); `invariant`: the variables whose fit is the same at all the draws, left out of the rest;
`no_effect`, `one_effect`, `trade_off`: the parameters that matter for the fit of none, one or several variables; `filters`: a [`SensitivityFilter`](@ref) for each variable
or, with `lik_only`, for the posterior kernel and the likelihood; `figures`.
"""
struct FitMapping
    variables::Vector{String}
    logpo2::Vector{Float64}
    lnprior::Vector{Float64}
    likelihood::Vector{Float64}
    rmse_MC::Matrix{Float64}
    r2_MC::Matrix{Float64}
    rmse_mode::Vector{Float64}
    r2_mode::Vector{Float64}
    best::Int
    ixx::Matrix{Int}
    PP::Matrix{Float64}
    PPV::Array{Float64, 3}
    invariant::Vector{String}
    no_effect::Vector{String}
    one_effect::Vector{String}
    trade_off::Vector{String}
    filters::Vector{SensitivityFilter}
    figures::Vector{SensitivityFigure}
end

# the data and the settings of the likelihood of the options of the command, in `context`: the observations, and the constant of the observed variables with prefilter = 1
function sensitivity_data!(context::Context, o::SensitivityOptions)
    opt = translate_estimation_options(o.estimation)
    opt["datafile"] = o.datafile
    estimation_m_datafile!(context, opt)
    options = EstimationOptions(; NamedTuple{Tuple(Symbol.(keys(opt)))}(values(opt))...)
    likelihood = context.work.likelihood
    context.work.likelihood = check_likelihood_options(
        LikelihoodOptions(presample = options.presample, lik_init = options.lik_init, prefilter = options.prefilter, kalman_algo = options.kalman_algo,
                          diffuse_filter = options.diffuse_filter, kalman_tol = options.kalman_tol, diffuse_kalman_tol = options.diffuse_kalman_tol,
                          use_univariate_filters_if_singularity_is_detected = options.use_univariate_filters_if_singularity_is_detected, riccati_tol = likelihood.riccati_tol))
    diffuse = context.work.likelihood.lik_init == 3
    diffuse && options.prefilter == 1 && error("sensitivity: prefilter = 1 with the diffuse filter is not supported by Dynare.jl yet")
    trends = context.modfileinfo.has_trends || !isempty(get(context.workspaces, :observation_trends, []))
    trends && !diffuse && error("sensitivity: the analysis of the fit of a model with trends is not supported by Dynare.jl yet (except with the diffuse filter)")
    observations = get_transposed_data!(context, options.datafile, options.data, context.work.observed_variables, options.first_obs, options.last_obs, options.nobs)
    options.presample < size(observations, 2) || error("sensitivity: presample = $(options.presample) leaves no observation for the likelihood")
    return observations, options.prefilter == 1 ? demean_observations!(observations) : nothing
end

# what one task needs to evaluate the fit
struct FitWorker{P}
    context::Context
    problem::P
end
fit_worker(context::Context, observations) = FitWorker(context, DSGELogPosteriorDensity(context, observations, context.work.observed_variables))

# the log posterior kernel at the parameters x (Dynare.jl's order), the RMSE and R2 of the variables (positions) from the period `first_period` on
function fit_at!(w::FitWorker, x::Vector{Float64}, observations, data_mean, variables::Vector{Int}, first_period::Int, start::Vector{Float64}; smoother::Bool)
    context = w.context
    reset_steady_state_start!(context, start)
    logpo = w.problem(x)
    nothing_found = fill(NaN, length(variables))
    (smoother && isfinite(logpo)) || return logpo, nothing_found, nothing_found
    s = context.work.likelihood.lik_init == 3 ? first(diffuse_estimation_smoother(context, observations; first_obs = likelihood_first_period(context))) :
        dsge_smoother(context, observations, context.work.observed_variables; observed_constant = data_mean)
    ys = context.results.model_results[1].trends.endogenous_steady_state
    T = size(observations, 2)
    rmse, r2 = similar(nothing_found), similar(nothing_found)
    for (k, v) in enumerate(variables)
        errors = squares = 0.0
        for t in first_period:T
            updated = s.updated_variables[t, v] - ys[v]
            # the forecast of period t is in the row of period t - 1
            errors += (updated - (s.filtered_variables[t-1, v] - ys[v]))^2
            squares += updated^2
        end
        rmse[k] = sqrt(errors/(T - first_period + 1))
        r2[k] = 1 - errors/squares
    end
    return logpo, rmse, r2
end

# dyntable with a line over the headers
function table_with_line(title, line, headers, labels, values, width, digits)
    text = dyntable_text(title, headers, labels, values, 0, width, digits)
    label_width = maximum(length, [headers[1]; labels]) + 2
    finite = abs.(filter(isfinite, values))
    values_length = (isempty(finite) ? 4 : Int(max(ceil(maximum(log10, finite)), 1)) + digits + 1) + any(<(0), values)
    column = max(max(maximum(length, headers[2:end]), values_length) + 2, width)
    return replace(text, title * "\n" => title * "\n" * rpad(line[1], label_width) * join(lpad.(line[2:end], column)) * "\n"; count = 1)
end

"""
    fit_mapping(io, context, o, r::SensitivityResults, observations, data_mean; ntasks) -> FitMapping

The likelihood and the fit of each observed variable (`var_rmse`) at each draw with a solution, and which parameters separate the best `pfilt_rmse` of the draws for each variable from the others.
With `lik_only`, the same for the posterior kernel and the likelihood in the place of the variables. Ported from matlab/+gsa/monte_carlo_filtering.m (Dynare 7.2), whose tables it prints. As
there, the tables of the parameters behind the fit of each variable are printed only when the figures are drawn; they are always in the results.

What MATLAB does wrong here, not reproduced (pydynare's DYNARE_BUGS.md): #122, `lik_only` always stops with an error; #123, a variable whose fit doesn't vary shifts the columns of the
others in the tables; #124, the RMSE and the R2 at the `mode_file` mix up the variables and the periods.
"""
function fit_mapping(io::IO, context::Context, o::SensitivityOptions, r, observations, data_mean; ntasks::Int = mode_search_default_ntasks())
    ep = context.work.estimated_parameters
    perm = matlab_parameter_order(ep)
    iperm = invperm(perm)
    table = context.symboltable
    variables = isempty(o.var_rmse) || ":" in o.var_rmse ? String.(context.work.observed_variables) : o.var_rmse
    positions = [table[v].orderintype for v in variables]
    first_period = max(2, something(o.istart_rmse, context.work.likelihood.presample + 1))
    first_period <= size(observations, 2) || error("sensitivity: istart_rmse = $first_period is after the last observation")
    x = [r.lpmat0[r.istable, :] r.lpmat[r.istable, :]]
    n, np = size(x)
    m = length(variables)
    type, Type = o.pprior ? ("prior", "Prior") : ("mc", "MC")
    RMSE = o.pprior ? "RMSE prior" : "RMSE MC"
    println(io, "\nStarting sensitivity analysis\nfor the fit of EACH observed series ...\n")
    if !o.nograph
        println(io, "Deleting old SA figures...\ndone !")
        delete_sensitivity_figures(context, ["rmse_$type", "r2_$type"])
    end
    # MATLAB's message for its next step
    o.lik_only || println(io, "\nComputing RMSE's...")
    params0 = copy(context.work.params)
    start = mode_search_steady_state_start(context)
    rmse_mode, r2_mode, point = Float64[], Float64[], Float64[]
    if o.mode_file !== nothing
        names = matlab_parameter_name.(get_parameter_names(ep))[perm]
        point, _ = check_mode_file(fill(NaN, np), names, read_mode_file(resolve_mode_file(o.mode_file, dirname(context.modfileinfo.modfilepath))), 1; display = false)
        any(isnan, point) && error("sensitivity: the mode_file has no value of $(join(names[isnan.(point)], ", "))")
        if !o.lik_only
            _, rmse_mode, r2_mode = fit_at!(fit_worker(deepcopy(context), observations), point[iperm], observations, data_mean, positions, first_period, start; smoother = true)
        end
    end
    logpo2, lnprior = zeros(n), zeros(n)
    rmse_MC, r2_MC = zeros(n, m), zeros(n, m)
    workers = FDWorkers([fit_worker(i == 1 ? context : deepcopy(context), copy(observations)) for i in 1:clamp(ntasks, 1, n)])
    fd_run!(n, workers) do k, w
        θ = x[k, iperm]
        copyto!(w.context.work.params, params0)
        logpo2[k], rmse_MC[k, :], r2_MC[k, :] = fit_at!(w, θ, observations, data_mean, positions, first_period, start; smoother = !o.lik_only)
        lnprior[k] = logpriordensity(θ, w.context.work.estimated_parameters)
        # the restrictions of irf_calibration and moment_calibration are part of the prior
        r.infox[r.istable[k]] == 49 && (logpo2[k] = -Inf)
    end
    likelihood = logpo2 .- lnprior
    println(io, "... done!")
    best = floor(Int, o.pfilt_rmse*n)
    0 < best < n || error("sensitivity: pfilt_rmse = $(o.pfilt_rmse) leaves no draw in one of the groups ($n draws with a solution)")
    filters, figures = SensitivityFilter[], SensitivityFigure[]
    filter!(order, name, title, driving, titles, out) =
        push!(filters, draw_sensitivity_filter!(context, monte_carlo_filtering(out, x, r.names, order[1:best], order[best+1:end], o; name = name, title = title, driving = driving,
            titles = titles, print_correlations = true, pvalue_ks = o.alpha_rmse, pvalue_corr = o.alpha2_rmse, alpha2 = 0.0), x, titles, point, o))
    if o.lik_only
        filter!(sortperm(-logpo2), "rmse_$(type)_post", "$RMSE: Log Posterior Kernel", "$RMSE: Log Posterior Kernel", ("better posterior kernel", "worse posterior kernel"), io)
        filter!(sortperm(-likelihood), "rmse_$(type)_lik", "$RMSE: Log Likelihood Kernel", "$RMSE: Log Likelihood Kernel", ("better likelihood", "worse likelihood"), io)
        return FitMapping(variables, logpo2, lnprior, likelihood, zeros(n, 0), zeros(n, 0), rmse_mode, r2_mode, best, zeros(Int, n, 0), zeros(np, 0), zeros(0, 0, np), String[],
                          String[], String[], String[], filters, figures)
    end
    o.nograph || println(io)
    push!(figures, SensitivityFigure("R2 Scatter plot: $Type", "$(latex_fname(context))_r2_$type", [i == j ? SensitivityPanel(title = variables[i], lines = [SensitivityLine(x = r2_MC[:, i])]) :
        SensitivityPanel(title = "$(variables[j]) vs $(variables[i])", lines = [SensitivityLine(kind = :points, x = r2_MC[:, i], y = r2_MC[:, j], color = :blue)]) for j in 1:m for i in 1:m]))
    # the variables whose fit varies
    varies = [std(v)/mean(v) > 0.0001 for v in eachcol(rmse_MC)]
    kept = findall(varies)
    ixx = reduce(hcat, [sortperm(v) for v in eachcol(rmse_MC)])
    top(i) = view(ixx, 1:best, i)
    rest(i) = view(ixx, best+1:n, i)
    PP = [smirnov_test(x[rest(i), j], x[top(i), j])[1] for j in 1:np, i in 1:m]
    PPV = ones(m, m, np)
    for j in 1:np, i in 1:m, l in 1:m
        if i == l
            PPV[i, l, j] = PP[j, i]
        elseif PP[j, i] < o.alpha_rmse && PP[j, l] < o.alpha_rmse
            PPV[i, l, j] = smirnov_test(x[top(i), j], x[top(l), j])[1]
        end
    end
    # the tables
    column(M) = [vec(minimum(M; dims = 1)) vec(maximum(M; dims = 1))]
    share = matlab_num2str(o.pfilt_rmse*100)
    line = o.pprior ? ["", "", "best $share% filtered", "", "remaining 90%"] : ["", "", "best  filtered", "", "remaining"]
    ranges(M, at_mode) = reduce(vcat, [[minimum(M[top(j), j]) maximum(M[top(j), j]) minimum(M[rest(j), j]) maximum(M[rest(j), j]) (isempty(at_mode) ? NaN : at_mode[j])]
                                       for j in kept]; init = zeros(0, 5))
    headers = ["Variable", "min", "max", "min", "max", o.pprior ? "posterior mode" : "posterior mean"]
    print(io, "\n", dyntable_text("RMSE over the MC sample:", ["Variable", "min yr RMSE", "max yr RMSE"], variables, column(rmse_MC), 0, 15, 5))
    if !all(varies)
        println(io, "\nRMSE is not varying significantly over the MC sample for the following variables:\n", join(variables[.!varies], "\n"),
                "\nThese variables are excluded from SA\n[Unless you treat these series as exogenous, there is something wrong in your estimation !]")
    end
    println(io, "\nSample filtered the $share% best RMSE's for each observed series ...\n")
    isempty(kept) || print(io, table_with_line("RMSE ranges after filtering:", line, headers, variables[kept], ranges(rmse_MC, rmse_mode), 15, 5))
    print(io, "\n", dyntable_text("R2 over the MC sample:", ["Variable", "min yr R2", "max yr R2"], variables, column(r2_MC), 0, 15, 5))
    println(io, "\nSample filtered the $share% best R2's for each observed series ...\n\nR2 ranges after filtering:")
    isempty(kept) || print(io, table_with_line("R2 ranges after filtering:", line, headers, variables[kept], ranges(r2_MC, r2_mode), 15, 5))
    affected = vec(sum(PP[:, kept] .< o.alpha_rmse; dims = 2))
    groups = (r.names[affected .== 0], r.names[affected .== 1], r.names[affected .> 1])
    for (title, group) in zip(("These parameters do not affect significantly the fit of ANY observed series:", "These parameters affect ONE single observed series:",
                               "These parameters affect MORE THAN ONE observed series: trade off exists!"), groups)
        println(io, "\n", title)
        foreach(p -> println(io, p), group)
    end
    # the filtering of each variable: MATLAB prints it with the figures only
    for i in kept
        name = variables[i]
        filter!(ixx[:, i], "rmse_$(type)_$(name)_map", "RMSE $Type Map: $name", "the fit of $name", ("better fit of $name", "worse fit of $name"),
                o.nograph ? devnull : io)
    end
    fit_figures!(figures, context, type, Type, x, r.names, variables[kept], (lnprior, likelihood, logpo2), ixx[:, kept], best, PP[:, kept], PPV[kept, kept, :], point, o)
    draw_sensitivity_figures!(context, figures, o)
    return FitMapping(variables, logpo2, lnprior, likelihood, rmse_MC, r2_MC, rmse_mode, r2_mode, best, ixx, PP, PPV, variables[.!varies], groups..., filters, figures)
end

# the figures of monte_carlo_filtering.m: the densities at the best draws (blue), at the others (red) and at all (black), and the parameters behind the trade-offs
function fit_figures!(figures, context::Context, type, Type, x, parameters, variables, densities, ixx, best, PP, PPV, point, o::SensitivityOptions)
    q, n = length(variables), size(x, 1)
    q == 0 && return figures
    prefix = "$(latex_fname(context))_rmse_$type"
    for (name, short, values) in zip(("Log Prior", "Log Likelihood", "Log Posterior"), ("lnprior", "lnlik", "lnpost"), densities), (k, group) in enumerate(Iterators.partition(1:q, 9))
        panels = map(group) do i
            good = values[ixx[1:best, i]]
            SensitivityPanel(title = variables[i], xlims = short == "lnprior" ? nothing : extrema(good),
                             lines = [SensitivityLine(x = good, color = :blue), SensitivityLine(x = values, width = 1.0), SensitivityLine(x = values[ixx[best+1:n, i]], color = :red)])
        end
        push!(figures, SensitivityFigure("RMSE $Type: $name $k (blue: better fit, red: worse)", "$(prefix)_$short$k", panels))
    end
    colors = q == 1 ? [:blue] : Plots.palette(:jet, q)
    function trade_off_panel(j, shown, labels)
        lines = [SensitivityLine(x = x[:, j], width = 1.0, label = labels ? "base" : "")]
        foreach(i -> push!(lines, SensitivityLine(x = x[ixx[1:best, i], j], color = colors[i], label = labels ? variables[i] : "")), shown)
        return SensitivityPanel(title = parameters[j], lines = lines, mark = isempty(point) ? nothing : point[j])
    end
    for i in 1:q
        concerned = findall(j -> any(<(o.alpha_rmse), view(PPV, i, :, j)), axes(x, 2))
        for (k, group) in enumerate(Iterators.partition(concerned, 5))
            push!(figures, SensitivityFigure("RMSE $Type Tradeoffs: observed variable $(variables[i])", "$(prefix)_$(variables[i])_$k",
                [trade_off_panel(j, [l for l in 1:q if l == i || PPV[i, l, j] < o.alpha_rmse], true) for j in group]))
        end
    end
    several = findall(j -> count(<(o.alpha_rmse), view(PP, j, :)) > 1, axes(x, 2))
    for (k, group) in enumerate(Iterators.partition(several, 5))
        push!(figures, SensitivityFigure("RMSE $Type Tradeoffs: estimated params and shocks $k", "$(prefix)_params_$k", [trade_off_panel(j, findall(<(o.alpha_rmse), PP[j, :]), true) for j in group]))
    end
    return figures
end
