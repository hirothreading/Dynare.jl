# conditional_forecast_paths, conditional_forecast and plot_conditional_forecast (MATLAB Dynare 7.2).
#
# Ported from MATLAB Dynare 7.2 (Dynare Team, GPL-3): matlab/+conditional_forecasts/run.m,
# matlab/+conditional_forecasts/get_shock_paths.m, matlab/+conditional_forecasts/plot.m, and the
# code the preprocessor writes for the conditional_forecast_paths block (constrained_vars_,
# constrained_paths_). Parity test: test/parity/conditional_forecast.

"""
    ConditionalForecastPaths

The `conditional_forecast_paths` block: `variables` (names) and `indices` (declaration order;
MATLAB's `constrained_vars_`), and `paths` (one row per variable, one column per period up to
the last constrained period; `NaN` where a variable is not constrained, as MATLAB's
`constrained_paths_`), in levels.
"""
struct ConditionalForecastPaths
    variables::Vector{String}
    indices::Vector{Int}
    paths::Matrix{Float64}
end

"""
    ConditionalForecastResults

MATLAB's `oo_.conditional_forecast`: `cond_mean[v]`, `uncond_mean[v]` (`periods + 1` values, the
first the starting point), `cond_ci[v]`, `uncond_ci[v]` (2 x (periods + 1): lower and upper bound),
for every endogenous variable (auxiliary ones included); `controlled_exo_mean[e]`,
`controlled_exo_ci[e]` for the controlled shocks (the constrained periods); `instruments` (the
controlled shocks), `controlled_variables` (positions in decision-rule order, as MATLAB),
`graph_title` and `fname`.
"""
Base.@kwdef mutable struct ConditionalForecastResults
    cond_mean::Dict{String, Vector{Float64}} = Dict{String, Vector{Float64}}()
    cond_ci::Dict{String, Matrix{Float64}} = Dict{String, Matrix{Float64}}()
    uncond_mean::Dict{String, Vector{Float64}} = Dict{String, Vector{Float64}}()
    uncond_ci::Dict{String, Matrix{Float64}} = Dict{String, Matrix{Float64}}()
    controlled_exo_mean::Dict{String, Vector{Float64}} = Dict{String, Vector{Float64}}()
    controlled_exo_ci::Dict{String, Matrix{Float64}} = Dict{String, Matrix{Float64}}()
    instruments::Vector{String} = String[]
    controlled_variables::Vector{Int} = Int[]
    graph_title::String = ""
    fname::String = ""
end

"""
    conditional_forecast_results(context = context) -> ConditionalForecastResults

The results of the last `conditional_forecast` (MATLAB's `oo_.conditional_forecast`), or `nothing`.
"""
conditional_forecast_results(context::Context = context) = get(context.workspaces, :conditional_forecast, nothing)

"""
    conditional_forecast_paths!(context, field)

The `conditional_forecast_paths` block: for each variable, `periods` and `values` (one value per
period range, expressions allowed). Stored in `context.workspaces[:conditional_forecast_paths]`
([`ConditionalForecastPaths`](@ref)).
"""
function conditional_forecast_paths!(context::Context, field::Dict{String,Any})
    endo = get_endogenous(context.symboltable)
    vars = String[]
    indices = Int[]
    blocks = Vector{Vector{Tuple{Int, Int, Float64}}}()
    for p in field["paths"]
        v = String(p["var"])
        k = findfirst(==(v), endo)
        k === nothing && error("conditional_forecast_paths: $v is not an endogenous variable")
        push!(vars, v)
        push!(indices, k)
        b = Tuple{Int, Int, Float64}[]
        for r in p["values"]
            value = r["value"]
            x = value isa Number ? Float64(value) : Float64(dynare_parse_eval(String(value), context))
            push!(b, (Int(r["period1"]), Int(get(r, "period2", r["period1"])), x))
        end
        push!(blocks, b)
    end
    cL = maximum((maximum(r[2] for r in b; init = 0) for b in blocks); init = 0)
    paths = fill(NaN, length(vars), cL)
    for (i, b) in enumerate(blocks), (p1, p2, x) in b
        paths[i, p1:p2] .= x
    end
    context.workspaces[:conditional_forecast_paths] = ConditionalForecastPaths(vars, indices, paths)
end

const CONDITIONAL_FORECAST_OPTIONS = ("parameter_set", "controlled_varexo", "periods", "replic",
                                      "conditional_forecast.conf_sig")

"""
    conditional_forecast!(context, field)

The `conditional_forecast` command (ported from matlab/+conditional_forecasts/run.m and
get_shock_paths.m, Dynare 7.2), after `conditional_forecast_paths`: forecasts in which the
constrained variables follow their paths, obtained by setting the controlled shocks
(`controlled_varexo`, as many as constrained variables), the other shocks random; and the same
without constraints (the controlled shocks set to 0). First-order decision rule. Options:
`parameter_set` (`calibration`: the current parameters, starting at the steady state or the
`histval` values, 0 in levels for the variables histval doesn't set; `posterior_mode`,
`posterior_mean`, `posterior_median` (after an estimation), `prior_mode`, `prior_mean`: those
parameters, starting at the last smoothed state of the estimation's data; `mle_mode` raises an
error), `controlled_varexo`, `periods` (40), `replic` (5000), `conf_sig` (0.8: MATLAB's code; the
bands are order statistics of the replications). Results: [`conditional_forecast_results`](@ref).

As in MATLAB (`set_parameters_locally` in run.m, which returns the forecasts only), the
parameters of `parameter_set` are used by this command only: afterwards the parameters, the shock
and measurement-error covariances, the steady state and the first-order solution in `context` are
those of before the command (PYDYNARE_TRIAGE.md #82; test/parity/estimation_side_effects).
"""
function conditional_forecast!(context::Context, field::Dict{String,Any}; draws = nothing, rng = Random.default_rng())
    work = context.work
    model = context.models[1]
    saved_params = copy(work.params)
    saved_Sigma_e = copy(model.Sigma_e)
    saved_Sigma_m = copy(work.Sigma_m)
    parameters_changed = Ref(false)
    try
        return conditional_forecast_at!(context, field, parameters_changed; draws = draws, rng = rng)
    finally
        if parameters_changed[]
            work.params .= saved_params
            model.Sigma_e .= saved_Sigma_e
            work.Sigma_m .= saved_Sigma_m
            smoother_solve!(context)
        end
    end
end

# conditional_forecast! at the parameters of `parameter_set`, which it sets in `context`
# (`parameters_changed[] = true` then)
function conditional_forecast_at!(context::Context, field::Dict{String,Any}, parameters_changed::Ref{Bool};
                                  draws = nothing, rng = Random.default_rng())
    options = get(field, "options", Dict{String,Any}())
    # +conditional_forecasts/run.m: MATLAB's error with prefilter; with loglinear MATLAB works in
    # logs (not ported)
    context.work.likelihood.prefilter == 1 &&
        error("conditional_forecast: Conditional forecasting does not support the prefiltering option")
    context.work.likelihood.loglinear &&
        error("conditional_forecast: after an estimation with loglinear is not supported yet")
    for k in keys(options)
        k in CONDITIONAL_FORECAST_OPTIONS || error("conditional_forecast: option $k is not supported")
    end
    haskey(context.workspaces, :conditional_forecast_paths) ||
        error("conditional_forecast: no conditional_forecast_paths block")
    cfp = context.workspaces[:conditional_forecast_paths]::ConditionalForecastPaths
    model = context.models[1]
    results = context.results.model_results[1]
    endo = get_endogenous(context.symboltable)
    exo = get_exogenous(context.symboltable)
    periods = Int(get(options, "periods", 40))
    replic = Int(get(options, "replic", 5000))
    conf_sig = Float64(get(options, "conditional_forecast.conf_sig", 0.8))
    controlled = haskey(options, "controlled_varexo") ? String.(options["controlled_varexo"]["symbol_list"]) : String[]
    parameter_set = get(options, "parameter_set", "")
    if isempty(parameter_set)
        if !isempty(results.estimation.posterior_mode)
            parameter_set = "posterior_mode"
        else
            error("No valid parameter set found")
        end
    end
    ep = context.work.estimated_parameters
    if parameter_set == "calibration"
        graph_title = "Calibration"
        isempty(results.linearrationalexpectations.g1) &&
            error("You need to call stoch_simul before conditional_forecast")
        dr = current_first_order_dr(context)
        ys = dr.ys
        y0 = context.modfileinfo.has_histval && !isempty(context.work.histval) ? endo_histval(context)[:, end] : copy(ys)
        InitState = y0[dr.order_var] .- ys[dr.order_var]
    else
        θ, graph_title = if parameter_set == "posterior_mode"
            (collect(Float64, results.estimation.posterior_mode), "Posterior Mode")
        elseif parameter_set == "posterior_mean"
            (collect(Float64, ep.posterior_mean), "Posterior Mean")
        elseif parameter_set == "posterior_median"
            (collect(Float64, ep.posterior_median), "Posterior Median")
        elseif parameter_set == "prior_mode"
            ([Distributions.mode(p) for p in ep.prior], "Prior Mode")
        elseif parameter_set == "prior_mean"
            ([Distributions.mean(p) for p in ep.prior], "Prior Mean")
        elseif parameter_set == "mle_mode"
            error("conditional_forecast: parameter_set = mle_mode is not supported yet (no maximum-likelihood estimation in Dynare.jl's estimation command)")
        else
            error("conditional_forecast: Wrong argument type! (parameter_set = $parameter_set)")
        end
        length(θ) == length(ep) ||
            error("conditional_forecast: parameter_set = $parameter_set: no such values (run the estimation first)")
        !isempty(context.work.occbin.constraints) &&
            error("conditional_forecast: models with OccBin constraints are not supported")
        varobs = context.work.observed_variables
        data = context.work.data
        observations = Matrix{Union{Float64, Missing}}(undef, length(varobs), size(data, 1))
        for (i, v) in enumerate(varobs)
            c = findfirst(==(Symbol(v)), column_labels(data))
            c === nothing && error("conditional_forecast: no data for $v (run the estimation first)")
            for t in 1:size(data, 1)
                observations[i, t] = data[t, c]
            end
        end
        problem = DSGELogPosteriorDensity(context, observations, varobs)
        parameters_changed[] = true
        isfinite(problem(θ)) || error("conditional_forecast: the model can't be solved at the parameters of $parameter_set")
        s = dsge_smoother(context, observations, varobs)
        dr = current_first_order_dr(context)
        ys = dr.ys
        atT = zeros(model.endogenous_nbr)
        for (i, v) in enumerate(endo)
            atT[i] = s.smoothed_variables[end, findfirst(==(v), s.endogenous_names)] - ys[i]
        end
        InitState = atT[dr.order_var]
    end
    trend = repeat(ys[dr.order_var], 1, periods + 1)
    # state space in decision-rule order (dynare_resolve.m: T = [0 ghx 0], R = ghu)
    n = model.endogenous_nbr
    T = zeros(n, n)
    T[:, dr.nstatic .+ (1:dr.nspred)] .= dr.ghx
    R = Matrix{Float64}(dr.ghu)
    Σe = Matrix{Float64}(model.Sigma_e)
    if isdiag(Σe)
        sQ = Diagonal(sqrt.(diag(Σe)))
    else
        @warn "The innovations are correlated (the covariance matrix has non zero off diagonal elements), the results of the conditional forecasts will depend on the ordering of the innovations (as declared after varexo) because a Cholesky decomposition is used to factorize the covariance matrix."
        sQ = cholesky(Symmetric(Σe)).L
    end
    n1 = length(cfp.indices)
    n2 = length(controlled)
    constrained_vars = dr.inv_order_var[cfp.indices]
    n1 == n2 || error("conditional_forecast: The number of constrained variables doesn't match the number of controlled shocks")
    controlled_varexo = Int[]
    for e in controlled
        k = findfirst(==(e), exo)
        k === nothing && error("conditional_forecast: Declared controlled shock $e is not a shock in the model.")
        push!(controlled_varexo, k)
    end
    cr = conditional_forecast_core(T, R, Matrix(sQ), InitState, trend, constrained_vars, controlled_varexo,
                                   cfp.paths, periods, replic, conf_sig; draws = draws, rng = rng)
    fr = ConditionalForecastResults(instruments = controlled, controlled_variables = constrained_vars,
                                    graph_title = graph_title, fname = basename(context.modfileinfo.modfilepath))
    for i in 1:n
        v = endo[dr.order_var[i]]
        fr.cond_mean[v] = cr.cond_mean[i, :]
        fr.cond_ci[v] = cr.cond_ci[i]
        fr.uncond_mean[v] = cr.uncond_mean[i, :]
        fr.uncond_ci[v] = cr.uncond_ci[i]
    end
    for (i, e) in enumerate(controlled)
        fr.controlled_exo_mean[e] = cr.shocks_mean[i, :]
        fr.controlled_exo_ci[e] = cr.shocks_ci[i]
    end
    context.workspaces[:conditional_forecast] = fr
    return fr
end

# the order-statistic bounds of MATLAB's run.m for each row of `X` (rows x periods x replic)
function cf_order_statistics(X::Array{Float64, 3}, t1::Int, t2::Int)
    out = Vector{Matrix{Float64}}(undef, size(X, 1))
    for i in axes(X, 1)
        ci = zeros(2, size(X, 2))
        for t in axes(X, 2)
            s = sort(X[i, t, :])
            ci[1, t] = s[t1]
            ci[2, t] = s[t2]
        end
        out[i] = ci
    end
    return out
end

"""
    conditional_forecast_core(T, R, sQ, InitState, trend, constrained_vars, controlled_varexo, paths,
                              periods, replic, conf_sig; draws = nothing, rng)

The simulations of matlab/+conditional_forecasts/run.m in decision-rule order (`T`, `R` the
first-order state space, `trend` the steady state per period): `replic` conditional
replications, then `replic` unconditional ones (`cL = 0`), each with shocks `sQ * z`, `z` the
standard normal draws (`draws.cond[b]`, `draws.uncond[b]`, `exo_nbr x periods` matrices, or drawn
from `rng` in MATLAB's order), the controlled shocks zeroed; get_shock_paths.m sets the controlled
shocks so that the constrained variables follow `paths` (levels; `NaN` = not constrained).
"""
function conditional_forecast_core(T, R, sQ, InitState, trend, constrained_vars, controlled_varexo, paths,
                                   periods, replic, conf_sig; draws = nothing, rng = Random.default_rng())
    n = size(T, 1)
    nx = size(R, 2)
    n1 = length(constrained_vars)
    cL = size(paths, 2)
    cL <= periods || error("conditional_forecast: the constrained paths ($cL periods) are longer than periods = $periods")
    mv = zeros(n1, n)
    mu = zeros(nx, n1)
    for i in 1:n1
        mv[i, constrained_vars[i]] = 1
        mu[controlled_varexo[i], i] = 1
    end
    cpaths = paths .- trend[constrained_vars, 2:(1 + cL)]
    FORCS1 = zeros(n, periods + 1, replic)
    FORCS1_shocks = zeros(n1, cL, replic)
    for b in 1:replic
        z = draws === nothing ? randn(rng, nx, periods) : draws.cond[b]
        shocks = sQ*z
        shocks[controlled_varexo, :] .= 0
        forcs = zeros(n, periods + 1)
        forcs[:, 1] .= InitState
        e = cf_get_shock_paths!(forcs, cL, periods, cpaths, shocks, T, R, mv, mu)
        FORCS1[:, :, b] .= forcs .+ trend
        FORCS1_shocks[:, :, b] .= e
    end
    gap = 0.0
    for b in 1:replic, (i, k) in enumerate(constrained_vars), t in 1:cL
        isfinite(paths[i, t]) && (gap = max(gap, abs(FORCS1[k, 1 + t, b] - paths[i, t])))
    end
    if gap > 1e-4
        println("\nconditional_forecasts: controlling of variables was not successful.")
        println("This can be due to numerical imprecision (e.g. explosive simulations)")
        println("or because the instrument(s) do not allow controlling the variable(s).")
    end
    tt = (1 - conf_sig)/2
    t1 = max(1, round(Int, replic*tt, RoundNearestTiesAway))
    t2 = min(replic, round(Int, replic*(1 - tt), RoundNearestTiesAway))
    cond_mean = dropdims(sum(FORCS1, dims = 3), dims = 3) ./ replic
    cond_ci = cf_order_statistics(FORCS1, t1, t2)
    shocks_mean = dropdims(sum(FORCS1_shocks, dims = 3), dims = 3) ./ replic
    shocks_ci = cf_order_statistics(FORCS1_shocks, t1, t2)
    FORCS2 = zeros(n, periods + 1, replic)
    for b in 1:replic
        z = draws === nothing ? randn(rng, nx, periods) : draws.uncond[b]
        shocks = sQ*z
        shocks[controlled_varexo, :] .= 0
        forcs = zeros(n, periods + 1)
        forcs[:, 1] .= InitState
        cf_get_shock_paths!(forcs, 0, periods, cpaths, shocks, T, R, mv, mu)
        FORCS2[:, :, b] .= forcs .+ trend
    end
    uncond_mean = dropdims(sum(FORCS2, dims = 3), dims = 3) ./ replic
    uncond_ci = cf_order_statistics(FORCS2, t1, t2)
    return (cond_mean = cond_mean, cond_ci = cond_ci, uncond_mean = uncond_mean, uncond_ci = uncond_ci,
            shocks_mean = shocks_mean, shocks_ci = shocks_ci, max_path_gap = gap)
end

# matlab/+conditional_forecasts/get_shock_paths.m: fills forcs (states x periods + 1, the first
# column the initial state); returns the controlled shocks (n1 x cL)
function cf_get_shock_paths!(forcs, cL, H, mcValue, shocks, T, R, mv, mu)
    e = zeros(size(mcValue, 1), cL)
    for t in 1:cL
        k = findall(isfinite, view(mcValue, :, t))
        if !isempty(k)
            A = mv[k, :]*R*mu[:, k]
            e[k, t] = inv(A)*(mcValue[k, t] - mv[k, :]*T*forcs[:, t] - mv[k, :]*R*shocks[:, t])
        end
        forcs[:, t + 1] = T*forcs[:, t] + R*(mu[:, k]*e[k, t] + shocks[:, t])
    end
    for t in (cL + 1):H
        forcs[:, t + 1] = T*forcs[:, t] + R*shocks[:, t]
    end
    return e
end

"""
    plot_conditional_forecast!(context, field)

`plot_conditional_forecast [(periods = INTEGER)] VARIABLE_NAME...;` (ported from
matlab/+conditional_forecasts/plot.m, Dynare 7.2): per variable, the conditional forecast (mean
and band) and the unconditional one, over `periods` periods after the starting point (all by
default; more than the forecast horizon prints MATLAB's message and plots all), saved in
`<model>/graphs/Conditional_forecast_<title>_<variable>.png`. Stores nothing.
"""
function plot_conditional_forecast!(context::Context, field::Dict{String,Any}; nodisplay = false)
    fr = conditional_forecast_results(context)
    fr === nothing && error("Can't find conditional forecasts")
    vars = String.(get(field, "symbol_list", String[]))
    isempty(vars) && error("plot_conditional_forecast: no variable given")
    nper = length(fr.cond_mean[vars[1]])
    periods = haskey(field, "periods") ? Int(field["periods"]) + 1 : nper
    if periods > nper
        println("\nconditional_forecasts.plot:: Number of periods for plotting exceeds forecast horizon. Setting periods to $(nper - 1).")
        periods = nper
    end
    path = joinpath(context.modfileinfo.modfilepath, "graphs")
    mkpath(path)
    for v in vars
        haskey(fr.cond_mean, v) || error("plot_conditional_forecast: $v is not an endogenous variable")
        x = 1:periods
        ci1 = fr.cond_ci[v]
        ci2 = fr.uncond_ci[v]
        pl = Plots.plot(x, ci1[2, x], fillrange = ci1[1, x], fillalpha = 0.3, color = :gray, labels = false,
                        title = "Conditional forecast ($(fr.graph_title)): $v")
        Plots.plot!(pl, x, fr.cond_mean[v][x], color = :black, linewidth = 3, labels = false)
        Plots.plot!(pl, x, fr.uncond_mean[v][x], color = :black, linewidth = 3, linestyle = :dash, labels = false)
        Plots.plot!(pl, x, ci2[1, x], color = :black, linestyle = :dash, labels = false)
        Plots.plot!(pl, x, ci2[2, x], color = :black, linestyle = :dash, labels = false)
        nodisplay || graph_display(pl)
        savefig(pl, joinpath(path, "Conditional_forecast_$(replace(strip(fr.graph_title), ' ' => '_'))_$(v).png"))
    end
    return nothing
end
