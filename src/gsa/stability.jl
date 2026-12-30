# The stability mapping of the command sensitivity: which draws of the parameters give a unique stable solution, and which parameters drive the others. Ported from MATLAB
# Dynare 7.2 (Dynare Team and European Commission, GPL-3; written by Marco Ratto): matlab/+gsa/stability_mapping.m, monte_carlo_filtering_analysis.m,
# stability_mapping_univariate.m, stability_mapping_bivariate.m, smirnov_test.m and scatter_mcf.m (the tests and the scatter plots: src/identification/graphs.jl).

# what one task needs to solve the model: its own copy of the context
struct SensitivityWorker
    context::Context
    ws::DynamicWs
    css_ws::ComputeStochSimulWs
end
SensitivityWorker(context::Context) = SensitivityWorker(context, StochSimulWs(context, 1).dynamicws, ComputeStochSimulWs(context))

# whether MATLAB's rank condition fails (error 5 of dyn_first_order_solver.m: the reciprocal condition number of the block Z22 of the Schur vectors is below 1e-9), which the
# solver of LinearRationalExpectations doesn't test: with the right number of explosive roots in the wrong place it returns a meaningless solution. As the inverse of Z22 has the norm
# sqrt(1 + |gx|^2), with gx the decision rule of the forward-looking variables, that needs a huge solution: only then is the decomposition computed again, for the exact test
function rank_condition_fails(context::Context, qz_criterium::Float64)
    model = context.models[1]
    forward = model.n_fwrd + model.n_both
    g = norm(context.results.model_results[1].linearrationalexpectations.g1_1)
    (forward == 0 || forward*sqrt(1 + g^2) < 1e8) && return false
    return blanchard_kahn_rcond(context; qz_criterium = qz_criterium) < 1e-9
end

# the solution of the model for the estimated parameters x (Dynare.jl's order), from the calibration params0 and the steady state `start`: MATLAB's error code, 0 if there is one
function sensitivity_solution!(w::SensitivityWorker, x::Vector{Float64}, options::StochSimulOptions, params0::Vector{Float64}, start::Vector{Float64}, loglinear::Bool)
    context = w.context
    copyto!(context.work.params, params0)
    set_estimated_parameters!(context, x)
    trends = context.results.model_results[1].trends
    reset_steady_state_start!(context, start)
    qz_criterium = options.LRE_options.generalized_schur.criterium
    context.modfileinfo.has_endval && (trends.endogenous_terminal_steady_state = copy(start))
    try
        compute_stoch_simul!(context, w.ws, w.css_ws, context.work.params, options; variance_decomposition = false)
    catch e
        e isa LinearAlgebra.SingularException && blanchard_kahn_rcond(context; qz_criterium = qz_criterium) < 1e-9 && return 5
        info = osr_failure(e, context, options)
        info === nothing && rethrow()
        return info[1]
    end
    # resol.m
    loglinear && any(<(1e-16), view(trends.endogenous_steady_state, 1:context.models[1].original_endogenous_nbr)) && return 26
    return rank_condition_fails(context, qz_criterium) ? 5 : 0
end

"""
    stability_of_draws(context, X, options; loglinear, ntasks) -> (infox, egg, yys)

Solves the model at each row of `X` (the estimated parameters in Dynare.jl's order): MATLAB's error code, the generalized eigenvalues by modulus (`NaN` without any) and the steady
state (`NaN` where it could not be computed), a column for each draw. The draws are independent: `ntasks` tasks share them, each with its own copy of the context; the results
don't depend on their number.
"""
function stability_of_draws(context::Context, X::Matrix{Float64}, options::StochSimulOptions; loglinear::Bool = false, ntasks::Int = mode_search_default_ntasks())
    N = size(X, 1)
    model = context.models[1]
    params0 = copy(context.work.params)
    start = mode_search_steady_state_start(context)
    infox = zeros(Int, N)
    yys = fill(NaN, model.endogenous_nbr, N)
    eigenvalues = Vector{Vector{ComplexF64}}(undef, N)
    workers = FDWorkers([SensitivityWorker(i == 1 ? context : deepcopy(context)) for i in 1:clamp(ntasks, 1, N)])
    fd_run!(N, workers) do k, w
        code = infox[k] = sensitivity_solution!(w, X[k, :], options, params0, start, loglinear)
        results = w.context.results.model_results[1]
        # as in resol.m, eigenvalues exist when the model has been solved or only the Blanchard-Kahn conditions fail
        eigenvalues[k] = code in (0, 3, 4, 5) ? sort(results.linearrationalexpectations.eigenvalues; by = abs) : ComplexF64[]
        (code <= 8 || code == 26) && (yys[:, k] = results.trends.endogenous_steady_state)
    end
    copyto!(context.work.params, params0)
    reset_steady_state_start!(context, start)
    egg = fill(complex(NaN, 0.0), maximum(length, eigenvalues; init = 0), N)
    for (k, e) in enumerate(eigenvalues)
        egg[1:length(e), k] = e
    end
    return infox, egg, yys
end

"""
    classify_draws(infox, egg, model, qz_criterium) -> named tuple of index vectors

The draws with a unique stable solution (`istable`) and the others (`iunstable`): with indeterminacy (`iindeterm`: the eigenvalue after the states is not above the criterion),
without any solution found (`iwrong`), and the rest, explosive (`ixun`; also where the rank condition fails, as in MATLAB).
"""
function classify_draws(infox::Vector{Int}, egg::Matrix{ComplexF64}, model::Model, qz_criterium::Float64)
    nspred = model.n_bkwrd + model.n_both
    forward = model.n_fwrd + model.n_both > 0
    istable, iunstable, ixun, iindeterm, iwrong = (Int[] for _ in 1:5)
    for (k, code) in enumerate(infox)
        code == 0 && (push!(istable, k); continue)
        push!(iunstable, k)
        if !(code in (3, 4, 5)) || any(isnan, view(egg, 1:nspred, k))
            push!(iwrong, k)
        elseif forward && abs(egg[nspred+1, k]) <= qz_criterium
            push!(iindeterm, k)
        else
            push!(ixun, k)
        end
    end
    return (; istable, iunstable, ixun, iindeterm, iwrong)
end

"""
    monte_carlo_filtering(io, X, names, behaviour, nonbehaviour, o; name, title, driving, titles) -> SensitivityFilter

Which columns of the sample `X` have another distribution in the draws `nonbehaviour` than in the draws `behaviour` (Smirnov test, p-value below `pvalue_ks`), and which pairs are
correlated in one of the two groups (p-value below `pvalue_corr` and correlation above `alpha2_stab` in absolute value; from 11 draws in each group). Prints the table of the tests
("in driving `driving`") and says for which group (`titles`) there is no such pair. Ported from matlab/+gsa/monte_carlo_filtering_analysis.m (Dynare 7.2), which doesn't print the
correlations here either (`stability_mapping.m` sets `noprint`): they are in the results.
"""
function monte_carlo_filtering(io::IO, X::AbstractMatrix{Float64}, names::Vector{String}, behaviour::Vector{Int}, nonbehaviour::Vector{Int}, o::SensitivityOptions;
                               name::String, title::String, driving::String, titles::NTuple{2, String})
    n = size(X, 2)
    # without draws in one of the groups MATLAB's test gives the p-value 1
    tests = isempty(behaviour) || isempty(nonbehaviour) ? fill((1.0, NaN), n) : [smirnov_test(X[behaviour, j], X[nonbehaviour, j]) for j in 1:n]
    pvalue, statistic = first.(tests), last.(tests)
    selected = findall(<(o.pvalue_ks), pvalue)
    selected = selected[sortperm(pvalue[selected])]
    isempty(selected) || print(io, "\n", dyntable_text("Smirnov statistics in driving $driving", ["Parameter", "d-stat", "p-value"], names[selected],
                                                 [statistic[selected] pvalue[selected]], 3, 16, 3))
    correlations = (Tuple{Int, Int, Float64}[], Tuple{Int, Int, Float64}[])
    if length(behaviour) > 10 && length(nonbehaviour) > 10
        for (found, rows, group) in zip(correlations, (behaviour, nonbehaviour), titles)
            append!(found, filter(c -> abs(c[3]) > o.alpha2_stab, significant_correlations(X[rows, :], o.pvalue_corr)))
            isempty(found) && println(io, "\nNo correlation term with pvalue <$(matlab_num2str(o.pvalue_corr)) and |corr. coef.| >$(matlab_num2str(o.alpha2_stab)) found for $group")
        end
        append!(selected, setdiff(sort!(unique(k for found in correlations for c in found for k in c[1:2])), selected))
    end
    isempty(selected) || o.nograph || println(io)
    return SensitivityFilter(name, title, names, behaviour, nonbehaviour, pvalue, statistic, selected, correlations, String[])
end

# scatter_mcf.m: the selected parameters, their distribution functions and pairs in the two groups of draws; `point`: the centre of the sample
function draw_sensitivity_filter!(context::Context, f::SensitivityFilter, X::AbstractMatrix{Float64}, titles::NTuple{2, String}, point::Vector{Float64}, o::SensitivityOptions)
    extensions = graph_file_extensions(o.graph_format)
    show_figure = !o.nodisplay && GRAPH_DISPLAY[]
    (isempty(f.selected) || o.nograph || (isempty(extensions) && !show_figure)) && return f
    s = f.selected
    p = length(s)
    pl = draw_scatter_matrix(IdentificationPanel(kind = :scatter, names = f.names[s], legend = collect(titles), values = X[f.behaviour, s], others = X[f.nonbehaviour, s]))
    if !isempty(point)
        for j in 1:p, i in 1:p
            q = pl[(j-1)*p+i]
            i == j ? Plots.plot!(q, point[s[[j, j]]], [0, 1]; color = :black, linestyle = :dash) :
                     Plots.scatter!(q, [point[s[i]]], [point[s[j]]]; color = :green, marker = :square, markersize = 3)
        end
    end
    pl = Plots.plot(pl; size = (900, 900), plot_title = "$(f.title)\nblue: $(titles[1]), red: $(titles[2])", plot_titlefontsize = 9)
    path = mkpath(joinpath(context.modfileinfo.modfilepath, "gsa"))
    for e in extensions
        file = joinpath(path, "$(latex_fname(context))_$(f.name).$e")
        Plots.savefig(pl, file)
        push!(f.files, file)
    end
    show_figure && graph_display(pl)
    return f
end

# the messages of stability_mapping.m for the error codes of the draws without a solution
const STABILITY_MESSAGES = [1 => "The model doesn't determine the current variables uniquely.", 2 => "MJDGGES returned an error code.",
    6 => "The Jacobian evaluated at the deterministic steady state is complex.", 19 => "The steadystate routine has thrown an exception (inconsistent deep parameters).",
    20 => "Cannot find the steady state.", 21 => "The steady state is complex.", 22 => "The steady has NaNs.",
    23 => "M_.params has been updated in the steadystate routine and has complex valued scalars.",
    24 => "M_.params has been updated in the steadystate routine and has some NaNs.", 30 => "Ergodic variance can't be computed."]

function report_stability(io::IO, c, infox::Vector{Int})
    N = length(infox)
    percent(n) = @sprintf("%4.1f%%", n/N*100)
    println(io, "\nSensitivity Analysis: Stability mapping:")
    if isempty(c.iunstable)
        println(io, "All parameter values in the specified ranges give unique saddle-path solution,\nand match prior IRF/moment restriction(s) if any!")
        return nothing
    end
    println(io, percent(length(c.istable)), " of the prior support gives unique saddle-path solution.")
    println(io, percent(length(c.ixun)), " of the prior support gives explosive dynamics.")
    isempty(c.iindeterm) || println(io, percent(length(c.iindeterm)), " of the prior support gives indeterminacy.")
    if !isempty(c.iwrong)
        println(io, "\n\nFor ", percent(length(c.iwrong)), " of the prior support Dynare could not find a solution.\n")
        for (code, message) in STABILITY_MESSAGES
            code in infox && println(io, "    For ", percent(count(==(code), infox)), " ", message)
        end
    end
    println(io)
    return nothing
end

"""
    stability_mapping(io, context, o, draws; ...) -> SensitivityResults

The sample of parameters ([`sensitivity_sample`](@ref)), the solution of the model for each draw, and which parameters drive the draws that don't have a unique stable solution, that are
indeterminate, explosive, or without solution. Ported from matlab/+gsa/stability_mapping.m (Dynare 7.2), without the restrictions on moments and IRFs. `context` is changed.
"""
function stability_mapping(io::IO, context::Context, o::SensitivityOptions, draws::SensitivityDraws; prior_trunc::Float64, qz_criterium::Float64, bayesian::Bool,
                           ntasks::Int = mode_search_default_ntasks())
    ep = context.work.estimated_parameters
    perm = matlab_parameter_order(ep)
    names = [check_prior_bounds_name(ep.parametertype[k], ep.name[k]) for k in perm]
    shocks = count(!=(EstParameter), ep.parametertype)
    lb, ub = sensitivity_bounds(ep, perm, prior_trunc, bayesian)
    lpmat0, lpmat, point = sensitivity_sample(context, o, perm, shocks, (lb, ub), bayesian, draws)
    N = size(lpmat, 1)
    options = StochSimulOptions(Dict{String, Any}("order" => 1, "qz_criterium" => qz_criterium))
    infox, egg, yys = stability_of_draws(context, [lpmat0 lpmat][:, invperm(perm)], options; loglinear = context.work.likelihood.loglinear, ntasks = ntasks)
    c = classify_draws(infox, egg, context.models[1], qz_criterium)

    kind, around = o.pprior ? ("prior", "Prior") : ("mc", "MC (around posterior mode)")
    # the figures of an earlier run, as MATLAB
    for name in ("stable", "calib", "indeterm", "unstable", "wrong"), e in graph_file_extensions(["png", "pdf", o.graph_format...])
        rm(joinpath(context.modfileinfo.modfilepath, "gsa", "$(latex_fname(context))_$(kind)_$name.$e"); force = true)
    end
    report_stability(io, c, infox)
    filters = SensitivityFilter[]
    x0 = Float64[]
    midpoint = 0.5 .* (ub[1:shocks] .- lb[1:shocks]) .+ lb[1:shocks]
    if isempty(c.iunstable)
        x0 = [midpoint; lpmat[1, :]]
    elseif isempty(c.istable)
        println(io, "All parameter values in the specified ranges are not acceptable!")
    else
        everything = collect(1:N)
        solved = setdiff(everything, c.iwrong)
        function map_parameters!(name, title, driving, behaviour, nonbehaviour, titles)
            f = monte_carlo_filtering(io, lpmat, names[shocks+1:end], behaviour, nonbehaviour, o; name = "$(kind)_$name", title = "$around StabMap: $title", driving = driving,
                                      titles = titles)
            push!(filters, draw_sensitivity_filter!(context, f, lpmat, titles, point[isempty(point) ? (1:0) : (shocks+1:end)], o))
        end
        map_parameters!("stable", "Parameter driving non-existence of unique stable solution (Unacceptable)", "unique solution", c.istable, c.iunstable,
                        ("unique Stable Saddle-Path", "NO unique Stable Saddle-Path"))
        isempty(c.iindeterm) || map_parameters!("indeterm", "Indeterminacy", "indeterminacy", setdiff(solved, c.iindeterm), c.iindeterm, ("NO indeterminacy", "indeterminacy"))
        isempty(c.ixun) || map_parameters!("unstable", "explosiveness of solution", "instability", setdiff(solved, c.ixun), c.ixun, ("NO explosive solution", "explosive solution"))
        isempty(c.iwrong) || map_parameters!("wrong", "inability to find solution", "inability to find a solution", solved, c.iwrong,
                                             ("NO inability to find a solution", "inability to find a solution"))
        # the first draw that satisfies the (absent) restrictions
        x0 = [lpmat0[c.istable[1], :]; lpmat[c.istable[1], :]]
    end
    println(io)
    return SensitivityResults(; options = o, names = names, shocks = shocks, lpmat0 = lpmat0, lpmat = lpmat, c..., infox = infox, egg = egg, yys = yys, x0 = x0, filters = filters)
end
