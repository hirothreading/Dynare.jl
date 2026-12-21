@enum ForecastModes histval calibsmoother estimation

"""
    forecasting!(; periods::Integer,
                   forecast_mode::ForecastModes,
                   context::Context=context,
                   datafile::String="",
                   first_obs::PeriodsSinceEpoch=Undated(typemin(Int)),
                   first_period::PeriodsSinceEpoch=Undated(0),
                   last_obs::PeriodsSinceEpoch=Undated(typemin(Int)),
                   order::Integer=1)
computes an unconditional forecast of the variables of the model

# Keyword arguments
- `periods::Integer`: number of forecasted periods [required]
- `forecast_mode::ForecastModes`: one of `histval` or `calibsmoother` [required]
- `datafile::String`: file with the observations for the smoother
- `first_obs::PeriodsSinceEpoch`: first period used by smoother (default: first observation in the file)  
- `first_period::PeriodsSinceEpoch`: initial_period for the forecast (default when histval: Undated(0),
                                                                     default when calibsmoother: last period of the smoother)
- `last_obs::PeriodsSinceEpoch`: last period used by smoother  (default: last observation in the file)
- `order::Integer`: order of local approximation
"""
function forecasting!(; periods::Integer,
                      forecast_mode::ForecastModes,
                      context::Context=context,
                      data::AxisArrayTable=AxisArrayTable(Matrix{Float64}(undef, 0, 0), PeriodsSinceEpoch[], Symbol[]),
                      datafile::String="",
                      first_obs::PeriodsSinceEpoch=Undated(typemin(Int)),
                      last_obs::PeriodsSinceEpoch=Undated(typemin(Int)),
                      nobs::Int=0,
                      first_period::PeriodsSinceEpoch=Undated(0),
                      order::Integer=1)
    results = context.results.model_results[1]
    Y = forecasting_(periods = periods, 
                    forecast_mode = forecast_mode, 
                    context = context, 
                    data = data, 
                    datafile = datafile, 
                    first_obs=first_obs,
                    last_obs=last_obs,
                    nobs = nobs, 
                    first_period = first_period, 
                    order=order)
    if (forecast_mode == calibsmoother) && first_period == 0
        first_period = size(results.smoother, 1)
    end                     
    results.forecast = [AxisArrayTable(Y, 
                        first_period .+ (0:Undated(periods)), 
                        [Symbol(v) for v in get_endogenous(context.symboltable)])]
    return results.forecast
end

function forecasting_(; periods, 
    forecast_mode::ForecastModes, 
    context=context,
    data = AxisArrayTable(Matrix{Float64}(undef, 0, 0), PeriodsSinceEpoch[], Symbol[]), 
    datafile = "", 
    first_obs::PeriodsSinceEpoch = Undated(typemin(Int)), 
    last_obs::PeriodsSinceEpoch = Undated(typemin(Int)),
    nobs::Int = 0, 
    first_period = 0, 
    order = 1)
    model = context.models[1]
    nendo = model.endogenous_nbr
    nexo = model.exogenous_nbr
    results = context.results.model_results[1]
    Y = Matrix{Float64}(undef, periods + 1, nendo)
    if !isempty(results.trends.endogenous_linear_trend)
        c = results.trends.endogenous_steady_state .+ 
            results.trends.endogenous_linear_trend.*transpose(0:periods)
    else
        c = results.trends.endogenous_steady_state
    end
    A = zeros(model.endogenous_nbr, model.endogenous_nbr)
    B = zeros(model.endogenous_nbr, model.exogenous_nbr)
    let y0
        if forecast_mode == histval
            y0 = copy(results.trends.endogenous_steady_state)
            for (i, v) in enumerate(context.work.histval[end,:])
                !ismissing(v) && (y0[i] = v)
            end
        elseif forecast_mode == calibsmoother
            calibsmoother!(context=context, data = data, datafile=datafile, first_obs=first_obs, last_obs=last_obs, nobs = 0)
            # take only endogenous variables
            @views y0 = Vector(results.smoother[end, 1:nendo])
        end 
        
        make_A_B!(A, B, model, results)
        if order == 1
            forecast_!(Y, y0, c, A, B, periods)
        end
    end 
end

"""
    recursive_forecasting!(; Np::Integer,
                           first_period::PeriodsSinceEpoch=Undated(typemin(Int)), 
                           last_period::PeriodsSinceEpoch=Undated(typemax(Int)), 
                           context::Context=context,
                           datafile::String="", 
                           first_obs::PeriodsSinceEpoch=Undated(typemin(Int)), 
                           last_obs::PeriodsSinceEpoch=Undated(typemax(Int)), 
                           order::Integer=1)
computes an unconditional recursive forecast by adding one period to the
sample used for the smoother before forecasting over `Np` periods.

# Keyword arguments
- `Np::Integer`: number of forecasted periods [required]
- `first_period::PeriodsSinceEpoch`: initial period of first forecast [required]
- `last_period::PeriodsSinceEpoch`: initial period of last forecast [required]
- `datafile::String`: file with the observations for the smoother
- `first_obs::PeriodsSinceEpoch`: first period used by smoother (default: first observation in the file)  
- `last_obs::PeriodsSinceEpoch`: last period used by smoother  (default: last observation in the file)
- `order::Integer`: order of local approximation
"""
function recursive_forecasting!(; Np::Integer,
                                first_period::PeriodsSinceEpoch=Undated(typemin(Int)), 
                                last_period::PeriodsSinceEpoch=Undated(typemin(Int)), 
                                context::Context=context,
                                data::AxisArrayTable = AxisArrayTable(Matrix{Float64}(undef, 0, 0), PeriodsSinceEpoch[], Symbol[]),
                                datafile::String="",
                                variables::Vector{<:Union{Symbol, String}} = Union{Symbol, String}[], 
                                first_obs::PeriodsSinceEpoch=Undated(typemin(Int)), 
                                last_obs::PeriodsSinceEpoch=Undated(typemin(Int)),
                                nobs::Int = 0, 
                                order::Integer=1)
    #@assert last_period <= last_obs
    results = context.results.model_results[1]
    data_ = get_data!(context, datafile, data, variables, first_obs, last_obs, nobs)
    first_period == Undated(typemin(Int)) && (first_period = row_labels(data_)[1]) 
    last_period == Undated(typemin(Int)) && (last_period = row_labels(data_)[end]) 
    T = typeof(first_period).parameters[1]
    empty!(results.forecast)
    for p = first_period:last_period
        Y = forecasting_(context=context, periods=Np, forecast_mode=calibsmoother, first_obs=first_obs, last_obs=p, data = data_, order=order)
        if p == first_period
            results.initial_smoother = copy(results.smoother)
        end
        p1 = p + T(Np)
        push!(results.forecast, AxisArrayTable(Y, 
                                               p:p1, 
                                               [Symbol(v) for v in get_endogenous(context.symboltable)]))
    end
end

function conditional_forecast!
end

function recursive_conditional_forecast!
end
    

function forecast_!(Y::AbstractMatrix, y0::AbstractVector, c::AbstractVecOrMat,
    A::AbstractMatrix, B::AbstractMatrix, periods::Integer)
    x = zeros(periods + 1, size(B, 2))
    simul_first_order!(Y, y0, x, c, A, B, periods)
    return Y
end


#############################################################################################
# The forecast command and the forecast option of estimation (MATLAB Dynare 7.2's oo_.forecast)
#############################################################################################
#
# Ported from MATLAB Dynare 7.2 (Dynare Team, GPL-3): matlab/+forecasts/run.m,
# matlab/+forecasts/stochastic_classical.m, matlab/+forecasts/graph.m,
# matlab/stochastic_solver/simult_.m (through simult_!), matlab/estimation/dynare_estimation_1.m
# (the forecast option of estimation). Parity test: test/parity/forecast.

"""
    ForecastResults

MATLAB's `oo_.forecast` after the `forecast` command or `estimation(forecast = N)`: per variable of
`variables` (the variable list, or all original endogenous variables), `Mean`, `HPDinf`, `HPDsup`
(`horizon` values each, the initial point dropped), `HPDinf_ME` and `HPDsup_ME` (observed
variables of the list, when there are measurement errors), and `Exogenous` (deterministic
exogenous variables). `conf_sig` is the probability of the bands, `order` the order of the
decision rule, `task` `"simul"` (the `forecast` command: from the steady state or `histval`) or
`"smoother"` (`estimation`: from the last smoothed values), `initial_value` the starting point
(endogenous variables, declaration order).
"""
Base.@kwdef mutable struct ForecastResults
    task::String = "simul"
    order::Int = 1
    horizon::Int = 0
    conf_sig::Float64 = 0.9
    variables::Vector{String} = String[]
    initial_value::Vector{Float64} = Float64[]
    Mean::Dict{String, Vector{Float64}} = Dict{String, Vector{Float64}}()
    HPDinf::Dict{String, Vector{Float64}} = Dict{String, Vector{Float64}}()
    HPDsup::Dict{String, Vector{Float64}} = Dict{String, Vector{Float64}}()
    HPDinf_ME::Dict{String, Vector{Float64}} = Dict{String, Vector{Float64}}()
    HPDsup_ME::Dict{String, Vector{Float64}} = Dict{String, Vector{Float64}}()
    Exogenous::Dict{String, Vector{Float64}} = Dict{String, Vector{Float64}}()
end

"""
    forecast_results(context = context) -> ForecastResults

The results of the last `forecast` command or `estimation(forecast = N)` (MATLAB's `oo_.forecast`);
`nothing` if there are none.
"""
forecast_results(context::Context = context) = get(context.workspaces, :forecast, nothing)

# number of replications of the simulated bands at order > 1 (MATLAB: options_.forecast_replic,
# which the .mod file can't set)
const FORECAST_REPLIC = 1000

const FORECAST_OPTIONS = ("periods", "forecasts.conf_sig", "nograph", "nodisplay", "graph_format")

"""
    forecast!(context, field)

The `forecast` command (ported from matlab/+forecasts/run.m, task `'simul'`, and
matlab/+forecasts/stochastic_classical.m, Dynare 7.2): unconditional forecast after `stoch_simul`
from the steady state of the decision rule, or from the `histval` values (variables the block
doesn't set are 0 in levels, as MATLAB); the `initval` values are not used (as MATLAB's code, not
its manual). `Mean` is the path with zero shocks; the bands are analytic at order 1 and simulated
(1000 replications, MATLAB's interpolated quantiles) at order 2 and 3. Options: `periods`
(default 5), `conf_sig` (default 0.9), `nograph`, `nodisplay`, `graph_format`; a variable list.
Results: [`forecast_results`](@ref) (MATLAB's `oo_.forecast`), and the `Mean` path with its
initial point (row 1) in `context.results.model_results[1].forecast` (accessor `forecast`).
"""
function forecast!(context::Context, field::Dict{String,Any})
    options = get(field, "options", Dict{String,Any}())
    # after an estimation with loglinear or prefilter = 1 MATLAB forecasts in logs and adds the mean
    # of the data to the observed variables (+forecasts/run.m): not ported
    (context.work.likelihood.loglinear || context.work.likelihood.prefilter == 1) &&
        error("forecast: after an estimation with loglinear or prefilter = 1 is not supported yet")
    for k in keys(options)
        k in FORECAST_OPTIONS || error("forecast: option $k is not supported")
    end
    var_list = String.(get(field, "symbol_list", String[]))
    horizon = Int(get(options, "periods", 0))
    horizon == 0 && (horizon = 5)
    conf_sig = Float64(get(options, "forecasts.conf_sig", 0.9))
    ss = context.results.model_results[1].stoch_simul
    if ss.dr.order > 0
        dr, order, pruning = ss.dr, ss.order, ss.pruning
    elseif !isempty(context.results.model_results[1].linearrationalexpectations.g1)
        # after an estimation without stoch_simul: MATLAB uses the estimation's oo_.dr (order 1)
        dr, order, pruning = current_first_order_dr(context), 1, false
    else
        error("forecasts.run: the decision rules have not been computed. Did you forget a stoch_simul-command?")
    end
    y0 = context.modfileinfo.has_histval && !isempty(context.work.histval) ?
         endo_histval(context)[:, end] : copy(dr.ys)
    fr = forecast_core(context, dr, y0, horizon, var_list, conf_sig, order, pruning; task = "simul")
    store_forecast!(context, fr)
    if !get(options, "nograph", false)
        formats = haskey(options, "graph_format") ? String.(options["graph_format"]["symbol_list"]) : ["png"]
        plot_forecast_bands(context, fr; nodisplay = get(options, "nodisplay", false), formats = formats)
    end
    return fr
end

function store_forecast!(context::Context, fr::ForecastResults)
    context.workspaces[:forecast] = fr
    # the Mean path with its initial point, for the forecast accessor
    results = context.results.model_results[1]
    endo = get_endogenous(context.symboltable)
    Y = Matrix{Float64}(undef, fr.horizon + 1, length(fr.variables))
    for (j, v) in enumerate(fr.variables)
        Y[1, j] = fr.initial_value[findfirst(==(v), endo)]
        Y[2:end, j] .= fr.Mean[v]
    end
    # rows 1 to horizon + 1, the first one the initial point (the forecast accessor indexes rows by
    # position)
    results.forecast = [AxisArrayTable(Y, Undated(1):Undated(fr.horizon + 1), Symbol.(fr.variables))]
    return fr
end

# MATLAB's quantile (Statistics Toolbox) of the values x at probability p: the sorted values sit at
# probabilities (i - 0.5)/n, linear interpolation in between, the extreme values outside
function matlab_quantile(x::AbstractVector{Float64}, p::Float64)
    s = sort(x)
    n = length(s)
    q = n*p + 0.5
    q <= 1 && return s[1]
    q >= n && return s[n]
    i = floor(Int, q)
    f = q - i
    return s[i] + f*(s[i + 1] - s[i])
end

"""
    forecast_core(context, dr, y0, horizon, var_list, conf_sig, order, pruning;
                  task = "simul", draws = nothing, rng = Random.default_rng()) -> ForecastResults

MATLAB's forecasts.stochastic_classical.m: the zero-shock path of the decision rule `dr` from `y0`
and the bands. At order 1 the variance recursion `Σ(h) = ghx Σ(h-1)[states] ghx' + ghu Σe ghu'`
from no initial uncertainty, half-width `-norminv((1-conf_sig)/2) sqrt(var)`; measurement errors
(observed variables, non-zero `Sigma_m`) add `diag(H)`. At order > 1, `FORECAST_REPLIC`
simulations with shocks `z' * chol(Σe)` over the shocks with non-zero variance, `z` the standard
normal draws (`draws[b]`, an `nxs x horizon` matrix per replication, as MATLAB's
`randn(nxs, horizon)`, or drawn from `rng`), and MATLAB's quantiles; the measurement-error bands
add `randn(nobs, horizon+1)' * chol(H)` draws (from `rng`, after all the shock draws, as MATLAB).
"""
function forecast_core(context::Context, dr::StochSimulDecisionRule, y0::AbstractVector{Float64}, horizon::Int,
                       var_list::Vector{String}, conf_sig::Float64, order::Int, pruning::Bool;
                       task = "simul", draws = nothing, me_draws = nothing, rng = Random.default_rng())
    model = context.models[1]
    model.exogenous_deterministic_nbr > 0 &&
        error("forecast: models with varexo_det are not supported yet")
    endo = get_endogenous(context.symboltable)
    isempty(var_list) && (var_list = endo[1:model.original_endogenous_nbr])
    ivar = Int[]
    for v in var_list
        k = findfirst(==(v), endo)
        k === nothing && error("$v isn't an endogenous variable")
        push!(ivar, k)
    end
    nvar = length(ivar)
    n = model.endogenous_nbr
    nx = model.exogenous_nbr
    Σe = Matrix{Float64}(model.Sigma_e)
    yf_all = zeros(n, horizon + 1)
    simult_!(yf_all, Vector{Float64}(y0), dr, zeros(horizon, nx), order, pruning)
    yf = yf_all[ivar, :]
    fact = norminvcdf((1 - conf_sig)/2)
    varobs = context.work.observed_variables
    H = context.work.Sigma_m
    has_me = !isempty(H) && any(!=(0), H)
    # observed variables of the list: positions in varobs (loc_H) and in the list (loc_varlist)
    loc_H = [i for (i, v) in enumerate(varobs) if v in var_list]
    loc_varlist = [findfirst(==(varobs[i]), var_list) for i in loc_H]
    lo = similar(yf); hi = similar(yf)
    lo_me = similar(yf); hi_me = similar(yf)
    if order == 1
        iov = dr.inv_order_var
        var_pos = unique(vcat(iov[dr.state_var], iov[ivar]))
        state_pos = [findfirst(==(k), var_pos) for k in iov[dr.state_var]]
        var_list_pos = [findfirst(==(k), var_pos) for k in iov[ivar]]
        ghx1 = dr.ghx[var_pos, :]
        ghu1 = dr.ghu[var_pos, :]
        uu = ghu1*Σe*ghu1'
        sigma = zeros(length(var_pos), length(var_pos))
        var_yf = zeros(nvar, horizon + 1)
        for h in 1:horizon
            sigma = ghx1*sigma[state_pos, state_pos]*ghx1' + uu
            for (i, k) in enumerate(var_list_pos)
                var_yf[i, 1 + h] = sigma[k, k]
            end
        end
        hw = -fact .* sqrt.(var_yf)
        lo .= yf .- hw
        hi .= yf .+ hw
        if has_me
            var_me = copy(var_yf)
            for (i, j) in zip(loc_H, loc_varlist)
                var_me[j, :] .+= H[i, i]
            end
            hw = -fact .* sqrt.(var_me)
            lo_me .= yf .- hw
            hi_me .= yf .+ hw
        end
    else
        i_exo = [j for j in 1:nx if Σe[j, j] != 0]
        nxs = length(i_exo)
        U = cholesky(Symmetric(Σe[i_exo, i_exo])).U
        R = FORECAST_REPLIC
        draws === nothing || length(draws) == R ||
            error("forecast: $(length(draws)) replications of draws given, $R needed")
        sims = zeros(n, horizon + 1, R)
        exo = zeros(horizon, nx)
        Y = zeros(n, horizon + 1)
        for b in 1:R
            z = draws === nothing ? randn(rng, nxs, horizon) : draws[b]
            exo[:, i_exo] .= transpose(z) * U
            simult_!(Y, Vector{Float64}(y0), dr, exo, order, pruning)
            sims[:, :, b] .= Y
        end
        p1 = (1 - conf_sig)/2
        p2 = 1 - p1
        for (i, k) in enumerate(ivar), t in 1:(horizon + 1)
            v = sims[k, t, :]
            lo[i, t] = matlab_quantile(v, p1)
            hi[i, t] = matlab_quantile(v, p2)
        end
        if has_me && !isempty(loc_H)
            i_obs = [i for i in 1:length(varobs) if H[i, i] != 0]
            Uh = cholesky(Symmetric(H[i_obs, i_obs])).U
            varobs_id = [findfirst(==(v), endo) for v in varobs]
            for b in 1:R
                e = me_draws === nothing ? randn(rng, length(i_obs), horizon + 1) : me_draws[b]
                noise = transpose(e) * Uh      # (horizon + 1) x length(i_obs)
                for (c, i) in enumerate(i_obs)
                    sims[varobs_id[i], :, b] .+= noise[:, c]
                end
            end
            for (i, k) in enumerate(ivar), t in 1:(horizon + 1)
                v = sims[k, t, :]
                lo_me[i, t] = matlab_quantile(v, p1)
                hi_me[i, t] = matlab_quantile(v, p2)
            end
        end
    end
    fr = ForecastResults(task = task, order = order, horizon = horizon, conf_sig = conf_sig,
                         variables = copy(var_list), initial_value = Vector{Float64}(y0))
    for (i, v) in enumerate(var_list)
        fr.Mean[v] = yf[i, 2:end]
        fr.HPDinf[v] = lo[i, 2:end]
        fr.HPDsup[v] = hi[i, 2:end]
        if has_me && v in varobs
            fr.HPDinf_ME[v] = lo_me[i, 2:end]
            fr.HPDsup_ME[v] = hi_me[i, 2:end]
        end
    end
    return fr
end

# the first-order decision rule at the current parameters (after estimation: the solution the
# smoother used), in MATLAB's layout
function current_first_order_dr(context::Context)
    results = context.results.model_results[1]
    g1 = results.linearrationalexpectations.g1
    isempty(g1) && error("forecast: the model has not been solved")
    return StochSimulDecisionRule(context.models[1], [Matrix{Float64}(g1)], 1,
                                  copy(results.trends.endogenous_steady_state))
end

"""
    estimation_forecast!(context, horizon, conf_sig, var_list)

The forecast of `estimation(forecast = N)` without MCMC (ported from the `'smoother'` task of
matlab/+forecasts/run.m and matlab/estimation/dynare_estimation_1.m, Dynare 7.2): starts from the
last smoothed values of the classical smoother (`results.estimation.smoother`), first-order
decision rule at the estimated parameters, analytic bands with `conf_sig` (the estimation option,
default 0.9). Only for models without trends and without `prefilter`, as the rest of Dynare.jl's
estimation.
"""
function estimation_forecast!(context::Context, horizon::Int, conf_sig::Float64, var_list::Vector{String})
    results = context.results.model_results[1]
    s = results.estimation.smoother
    s isa SmootherResults || error("estimation: the forecast option needs the results of the smoother")
    model = context.models[1]
    endo = get_endogenous(context.symboltable)
    ml = max(model.maximum_lag, 1)
    ml == 1 || error("estimation: forecast with maximum_lag = $ml is not supported yet")
    y0 = zeros(model.endogenous_nbr)
    for (i, v) in enumerate(endo)
        k = findfirst(==(v), s.endogenous_names)
        k === nothing && error("estimation: forecast: no smoothed values for $v")
        y0[i] = s.smoothed_variables[end, k]
    end
    dr = current_first_order_dr(context)
    fr = forecast_core(context, dr, y0, horizon, var_list, conf_sig, 1, false; task = "smoother")
    store_forecast!(context, fr)
    return fr
end

"""
    plot_forecast_bands(context, fr; nodisplay = false, formats = ["png"])

The graphs of matlab/+forecasts/graph.m: per variable the mean forecast and the bands, saved in
`<model>/graphs/<model>_forecast_<k>.<format>` (as `graphs/` of the other Dynare.jl plots).
"""
function plot_forecast_bands(context::Context, fr::ForecastResults; nodisplay = false, formats = ["png"])
    vars = fr.variables
    isempty(vars) && return nothing
    path = joinpath(context.modfileinfo.modfilepath, "graphs")
    mkpath(path)
    exts = unique([f == "eps" ? "png" : f for f in formats])
    (nbplt, nr, nc, lr, lc, nstar) = pltorg(length(vars))
    x = 1:fr.horizon
    for g in 1:nbplt
        idx = ((g - 1)*nstar + 1):min(g*nstar, length(vars))
        sp = [Plots.plot(showaxis = false, ticks = false, grid = false) for i = 1:nr*nc]
        for (j, i) in enumerate(idx)
            v = vars[i]
            p = Plots.plot(x, fr.Mean[v], title = v, labels = false, color = :black)
            Plots.plot!(p, x, fr.HPDinf[v], labels = false, color = :blue, linestyle = :dash)
            Plots.plot!(p, x, fr.HPDsup[v], labels = false, color = :blue, linestyle = :dash)
            sp[j] = p
        end
        pl = Plots.plot(sp..., layout = (nr, nc), size = (900, 900), plot_title = "Forecasts")
        nodisplay || graph_display(pl)
        for ext in exts
            savefig(pl, joinpath(path, "forecast_$(g).$(ext)"))
        end
    end
    return nothing
end
