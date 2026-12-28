# Recursive estimation, estimation(nobs = [n1:n2]), and rolling windows, estimation(first_obs = [f1:f2]).
#
# Ported from MATLAB Dynare 7.2 (Dynare Team, GPL-3+): matlab/estimation/dynare_estimation.m (the loop over the samples, oo_recursive_,
# oo_.RecursiveForecast and its figures).

"""
    RecursiveSample

The estimation of one sample of a recursive estimation (MATLAB: `oo_recursive_{sample}`): `sample` (the value of `nobs`, or of `first_obs`),
`results` (the model's results, as `context.results.model_results[1]` after this estimation), `estimated_parameters` (with the posterior
statistics after an MCMC), `forecast` (`oo_.forecast`, a [`ForecastResults`](@ref); `nothing` without the option `forecast` or after an MCMC),
`optimization_info` ([`estimation_optimization_info`](@ref)).
"""
struct RecursiveSample
    sample::Int
    results::ModelResults
    estimated_parameters::EstimatedParameters
    forecast::Any
    optimization_info::Vector{NamedTuple}
end

"""
    RecursiveForecast

The out-of-sample forecasts of a recursive estimation (MATLAB: `oo_.RecursiveForecast`): for each variable a matrix with a row for each
sample and a column for each period of the forecast. After an MCMC `Mean`, `HPDinf`, `HPDsup` are those of `oo_.MeanForecast`, and
`HPDTotalinf`, `HPDTotalsup` those of `oo_.PointForecast` (empty without an MCMC).
"""
struct RecursiveForecast
    variables::Vector{String}
    Mean::Dict{String, Matrix{Float64}}
    HPDinf::Dict{String, Matrix{Float64}}
    HPDsup::Dict{String, Matrix{Float64}}
    HPDTotalinf::Dict{String, Matrix{Float64}}
    HPDTotalsup::Dict{String, Matrix{Float64}}
end

"""
    RecursiveEstimationResults

The results of `estimation` with several values of `nobs` (`option = "nobs"`) or `first_obs`: `samples`, these values in increasing order,
`oo_recursive` (MATLAB: `oo_recursive_`), the [`RecursiveSample`](@ref) of each, `forecast` (a [`RecursiveForecast`](@ref), with several `nobs` and
the option `forecast`) and its `figures`.
"""
struct RecursiveEstimationResults
    option::String
    samples::Vector{Int}
    oo_recursive::Dict{Int, RecursiveSample}
    forecast::Union{Nothing, RecursiveForecast}
    figures::Vector
end

"""
    recursive_estimation_results(context = context)

The results of the last recursive estimation, `estimation(nobs = [n1:n2])` or `estimation(first_obs = [f1:f2])`
([`RecursiveEstimationResults`](@ref)), `nothing` if there is none.
"""
recursive_estimation_results(context::Context = context) = get(context.workspaces, :recursive_estimation, nothing)

"""
    recursive_estimation!(context, field; cmaes_rng = Random.default_rng())

The `estimation` command with several values of `nobs` (samples from the same first observation: recursive estimation) or `first_obs`
(windows of `nobs` observations): one estimation for each value, in increasing order, whose files are in `<dirname>_<value>` (`dirname`: the
model's name by default). As in matlab/estimation/dynare_estimation.m (Dynare 7.2), the mode searches after the first start from the mode of the first
sample, not from that of the sample before. The results of the last sample stay in `context`; those of every sample, and the forecasts, are given
by [`recursive_estimation_results`](@ref).
"""
function recursive_estimation!(context::Context, field::Dict{String, Any}; cmaes_rng = Random.default_rng())
    options = field["options"]
    several(k) = (v = get(options, k, nothing); v isa AbstractVector && length(v) > 1)
    several("nobs") && several("first_obs") && error("estimation: You cannot simultaneously do rolling window and recursive estimation")
    option = several("nobs") ? "nobs" : "first_obs"
    samples = sort(collect(Int, options[option]))
    samples[1] > 0 || error("estimation: $option must be positive")
    option == "first_obs" && !haskey(options, "nobs") &&
        error("estimation: first_obs = [$(samples[1]):$(samples[end])] (rolling window) needs the option nobs, the length of the window " *
              "(MATLAB Dynare keeps the length of the first window, to the end of the data, and stops at the second)")
    haskey(context.workspaces, :data_command) &&
        error("estimation: $option = [$(samples[1]):$(samples[end])] is not supported after a data command, which gives the sample")
    base = String(get(options, "dirname", ""))
    isempty(base) && (base = get(context.workspaces, :estimation_dirname, ""))
    isempty(base) && (base = basename(context.modfileinfo.modfilepath))
    oo_recursive = Dict{Int, RecursiveSample}()
    start = nothing
    for (k, n) in enumerate(samples)
        delete!(context.workspaces, :forecast)
        delete!(context.workspaces, :optimization_info)
        sample_options = merge(options, Dict{String, Any}(option => n, "dirname" => "$(base)_$n"))
        try
            estimation_run!(context, merge(field, Dict{String, Any}("options" => sample_options)); cmaes_rng = cmaes_rng, start = start)
        finally
            # options_.dirname stays that of the command
            context.workspaces[:estimation_dirname] = base == basename(context.modfileinfo.modfilepath) ? "" : base
        end
        results = context.results.model_results[1]
        if k == 1 && get(options, "mode_compute", 5) != 0 && !isempty(results.estimation.posterior_mode)
            start = collect(Float64, results.estimation.posterior_mode)
        end
        oo_recursive[n] = RecursiveSample(n, deepcopy(results), deepcopy(context.work.estimated_parameters),
                                          deepcopy(get(context.workspaces, :forecast, nothing)), estimation_optimization_info(context))
    end
    horizon = Int(get(options, "forecast", 0))
    forecast, figures = nothing, GraphFigure[]
    if option == "nobs" && horizon > 0
        forecast = recursive_forecast(context, samples, oo_recursive, field, horizon)
        g = get(context.workspaces, :estimation_graph_options, (nograph = false, nodisplay = false, graph_format = ["eps"]))
        if forecast !== nothing && !g.nograph
            figures = recursive_forecast_figures(context, samples, forecast, horizon)
            with_results_folder(context, "$(base)_$(samples[end])") do
                draw_graph_figures!(figures, context, g.graph_format; display = !g.nodisplay && GRAPH_DISPLAY[])
            end
        end
    end
    context.workspaces[:recursive_estimation] = RecursiveEstimationResults(option, samples, oo_recursive, forecast, figures)
    return nothing
end

# oo_.RecursiveForecast (dynare_estimation.m, lines 110-190); nothing where the samples have no forecasts
function recursive_forecast(context::Context, samples, oo_recursive, field, horizon::Int)
    first_sample = oo_recursive[samples[1]]
    p = first_sample.results.estimation.posterior_smoother
    mcmc = p isa PosteriorSmootherResults && p.mean_forecast !== nothing
    mcmc || first_sample.forecast !== nothing || return nothing
    options = EstimationOptions(; NamedTuple(Symbol(k) => v for (k, v) in translate_estimation_options(
        Dict{String, Any}(k => v for (k, v) in field["options"] if k ∉ ("nobs", "first_obs"))))...)
    variables = estimation_variables(context, options, String.(get(field, "symbol_list", String[])))
    isempty(variables) && (variables = String.(get_endogenous(context.symboltable))[1:context.models[1].original_endogenous_nbr])
    collect_rows(row) = Dict{String, Matrix{Float64}}(v => reduce(vcat, [transpose(row(oo_recursive[n], v)) for n in samples]) for v in variables)
    if !mcmc
        none = Dict{String, Matrix{Float64}}()
        return RecursiveForecast(variables, collect_rows((r, v) -> r.forecast.Mean[v]), collect_rows((r, v) -> r.forecast.HPDinf[v]),
                                 collect_rows((r, v) -> r.forecast.HPDsup[v]), none, copy(none))
    end
    moments(r, what, bound, v) = (q = r.results.estimation.posterior_smoother;
                                  getfield(getfield(q, what), bound)[:, findfirst(==(v), q.endogenous_names)])
    return RecursiveForecast(variables, collect_rows((r, v) -> moments(r, :mean_forecast, :mean, v)),
                             collect_rows((r, v) -> moments(r, :mean_forecast, :hpd_inf, v)),
                             collect_rows((r, v) -> moments(r, :mean_forecast, :hpd_sup, v)),
                             collect_rows((r, v) -> moments(r, :point_forecast, :hpd_inf, v)),
                             collect_rows((r, v) -> moments(r, :point_forecast, :hpd_sup, v)))
end

"""
    recursive_forecast_figures(context, samples, f::RecursiveForecast, horizon) -> Vector{GraphFigure}

The figures "Out of sample forecasts (k)" of matlab/estimation/dynare_estimation.m (Dynare 7.2): for each variable, the forecasts of every
sample (blue) with their bands (green, and red for those with future shocks after an MCMC), and for an observed variable the
data, from three periods before the end of the first sample. MATLAB draws them whatever `nograph`; here `nograph` turns them off.
"""
function recursive_forecast_figures(context::Context, samples, f::RecursiveForecast, horizon::Int)
    data = context.work.data      # the last sample
    observed = String.(context.work.observed_variables)
    T = size(data, 1)
    k = min(3, T - 1) + min(samples[end] - samples[1] + horizon, T - samples[1])
    _, nr, nc, _, _, nstar = matlab_pltorg(length(f.variables))
    figures = GraphFigure[]
    red = (1.0, 0.0, 0.0)
    for (i, chunk) in enumerate(Iterators.partition(f.variables, nstar))
        panels = GraphPanel[]
        for (position, v) in enumerate(chunk)
            series = GraphSeries[]
            offset = v in observed ? 3 : 0
            if offset > 0
                y = [ismissing(x) ? NaN : Float64(x) for x in Matrix(data)[T-k+1:T, findfirst(==(Symbol(v)), column_labels(data))]]
                push!(series, GraphSeries((samples[1] - 2):(samples[1] - 3 + k), y; width = 2))
            end
            for (j, n) in enumerate(samples)
                x = n .+ (1:horizon)
                push!(series, GraphSeries(x, f.Mean[v][j, :]; color = MATLAB_BLUE, width = 2))
                for (band, color) in ((f.HPDinf, MATLAB_GREEN), (f.HPDsup, MATLAB_GREEN), (f.HPDTotalinf, red), (f.HPDTotalsup, red))
                    haskey(band, v) && push!(series, GraphSeries(x, band[v][j, :]; color = color, linestyle = "--", width = 1.5))
                end
            end
            push!(panels, GraphPanel(position, v, series, (Float64(samples[1] - offset), Float64(samples[end] + horizon)), nothing))
        end
        push!(figures, GraphFigure("Out of sample forecasts ($i)", "RecursiveForecasts_$i", "graphs/$(results_fname(context))_RecursiveForecasts_$i",
                                   nr, nc, panels, String[]))
    end
    return figures
end
