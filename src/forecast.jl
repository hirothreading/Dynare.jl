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
    model.exogenous_deterministic_nbr == 0 ||
        error("forecasting!: models with varexo_det are not supported (use the forecast command after stoch_simul)")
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
With deterministic exogenous variables (`varexo_det`, orders 1 and 2): their path is built from the
`shocks` blocks as MATLAB's make_ex_.m does (see [`forecast_exo_det_simul`](@ref)) and the
forecast adds their effect through `ghud` (order 1) and `ghud`, `ghxud`, `ghuud`, `ghudud` (order 2;
matlab/stochastic_solver/simult_varexo_det.m); the bands are those of the stochastic shocks
(simulated at order 2, over the whole deterministic path); `Exogenous` holds the path. Order 2 with
`pruning` and order 3 are MATLAB's errors. At order 2 MATLAB's `Mean` with a variable list is that
of the first declared variables (pydynare's DYNARE_BUGS.md #368): Dynare.jl stores each variable's
own path (Known discrepancies of PORTING_STATUS.md).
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
        # after the zero-Hessian fallback of stoch_simul (decision rule of order 1), MATLAB's
        # options_.order is the order of the command again (stoch_simul.m restores it) and
        # stochastic_classical.m simulates at that order with the first-order rule: simult_ stops
        # ("Unrecognized field name 'ghs2'" at order 2, "g_2 is not allocated in dr" at order 3;
        # test/parity/stoch_simul/fixtures_fallback.csv)
        ss.options_order > ss.order &&
            error("forecast: stoch_simul solved the model at order $(ss.order) (the Hessian of the model is zero) " *
                  "but its order option is $(ss.options_order): MATLAB Dynare 7.2 stops here too (simult_ needs the " *
                  "decision rule of order $(ss.options_order)). Run stoch_simul with order = 1 before forecast.")
        dr, order, pruning = ss.dr, ss.order, ss.pruning
    elseif !isempty(context.results.model_results[1].linearrationalexpectations.g1)
        # after an estimation without stoch_simul: MATLAB uses the estimation's oo_.dr (order 1)
        dr, order, pruning = current_first_order_dr(context), 1, false
    else
        error("forecasts.run: the decision rules have not been computed. Did you forget a stoch_simul-command?")
    end
    y0 = context.modfileinfo.has_histval && !isempty(context.work.histval) ?
         endo_histval(context)[:, end] : copy(dr.ys)
    model = context.models[1]
    if model.exogenous_deterministic_nbr > 0
        # forecasts.run.m (Dynare 7.2)
        order > 2 && error("forecasts.run: forecasting with varexo_det does not support order>2.")
        order == 2 && pruning && error("forecasts.run: forecasting with varexo_det does not support pruning.")
        exo_det_simul = forecast_exo_det_simul(context, Int(get(options, "periods", 0)), horizon)
    else
        exo_det_simul = nothing
    end
    fr = forecast_core(context, dr, y0, horizon, var_list, conf_sig, order, pruning; task = "simul",
                       exo_det_simul = exo_det_simul)
    store_forecast!(context, fr)
    # +forecasts/run.m: the graphs unless options_.nograph, which an earlier command may have set (as
    # nodisplay and graph_format: MATLAB's options_ keeps them)
    record_graph_options!(context, options)
    g = persistent_graph_options(context)
    if g.nograph
        context.workspaces[:forecast_graphs] = GraphFigure[]
    else
        plot_forecast_bands(context, fr; nodisplay = g.nodisplay, formats = g.graph_format)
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
                       task = "simul", draws = nothing, me_draws = nothing, rng = Random.default_rng(),
                       exo_det_simul = nothing)
    model = context.models[1]
    nxd = model.exogenous_deterministic_nbr
    if nxd > 0
        exo_det_simul === nothing &&
            error("forecast: with varexo_det, only the forecast command after stoch_simul is supported by Dynare.jl")
        order > 2 && error("forecasts.run: forecasting with varexo_det does not support order>2.")
        order == 2 && pruning && error("forecasts.run: forecasting with varexo_det does not support pruning.")
        isempty(dr.ghud) &&
            error("forecast: the decision rule has no derivatives with respect to the varexo_det variables (ghud)")
        order == 2 && isempty(dr.ghxud) &&
            error("forecast: the decision rule has no second-order derivatives with respect to the varexo_det variables (ghxud)")
    end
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
    # simult_varexo_det.m simulates over the rows of the deterministic path (maximum_lag + periods +
    # maximum_lead rows at least, see forecast_exo_det_simul), which can be longer than the horizon
    Tsim = nxd > 0 ? size(exo_det_simul, 1) - model.maximum_lag : horizon
    if nxd > 0 && order == 1
        yf_all = simult_varexo_det_order1(context, Vector{Float64}(y0), dr, exo_det_simul)[:, 1:(horizon + 1)]
    elseif nxd > 0
        yf_all = simult_varexo_det_order2(context, Vector{Float64}(y0), dr, zeros(Tsim, nx),
                                          exo_det_simul)[:, 1:(horizon + 1)]
    else
        yf_all = zeros(n, horizon + 1)
        simult_!(yf_all, Vector{Float64}(y0), dr, zeros(horizon, nx), order, pruning)
    end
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
        # with varexo_det: simult_varexo_det.m, the draws are nxs x Tsim
        sims = zeros(n, Tsim + 1, R)
        exo = zeros(Tsim, nx)
        Y = zeros(n, Tsim + 1)
        for b in 1:R
            z = draws === nothing ? randn(rng, nxs, Tsim) : draws[b]
            exo[:, i_exo] .= transpose(z) * U
            if nxd > 0
                Y = simult_varexo_det_order2(context, Vector{Float64}(y0), dr, exo, exo_det_simul)
            else
                simult_!(Y, Vector{Float64}(y0), dr, exo, order, pruning)
            end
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
            # simult_varexo_det.m's measurement-error bands at order 2 have no parity test
            nxd > 0 && error("forecast: measurement-error bands with varexo_det at order 2 are not supported by Dynare.jl yet")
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
    if nxd > 0
        ml = model.maximum_lag
        # (not get_exogenousdeterministic, which reads the global context)
        for (v, sym) in context.symboltable
            sym.symboltype == ExogenousDeterministic || continue
            fr.Exogenous[v] = exo_det_simul[ml .+ (1:horizon), sym.orderintype]
        end
    end
    return fr
end

"""
    forecast_exo_det_simul(context, periods, horizon) -> X

The path of the deterministic exogenous variables used by the `forecast` command (MATLAB's
`oo_.exo_det_simul` inside forecasts.run.m; ported from matlab/perfect-foresight-models/make_ex_.m
and matlab/+forecasts/run.m, Dynare 7.2): rows are the periods `1 - maximum_lag` to the end, columns
the deterministic exogenous variables (declaration order). `maximum_lag + periods + maximum_lead`
rows at the steady state (`periods` the forecast option, 0 if not given), then the shocks of the
`shocks` blocks (rows `period + maximum_lag`; a shock after the last row adds rows of **zeros**, not
of the steady state, as MATLAB's assignment does), then, if the horizon is longer, rows at the
steady state up to `maximum_lag + horizon`.
"""
function forecast_exo_det_simul(context::Context, periods::Int, horizon::Int)
    model = context.models[1]
    nxd = model.exogenous_deterministic_nbr
    ml = model.maximum_lag
    xds = context.results.model_results[1].trends.exogenous_det_steady_state
    xds = isempty(xds) ? zeros(nxd) : Vector{Float64}(xds)
    X = repeat(transpose(xds), ml + periods + model.maximum_lead, 1)
    for s in deterministic_shocks(context)
        (s.exo_det && s.learnt_in == 1) || continue
        for p in s.periods
            p isa Integer || error("forecast: deterministic shocks given with dates are not supported with varexo_det")
            k = p + ml
            k == 0 && error("make_ex_: The model does not have lags, so you cannot set values for period 0")
            k > size(X, 1) && (X = vcat(X, zeros(k - size(X, 1), nxd)))
            if s.type == :level
                X[k, s.exo_id] = s.value
            elseif s.type == :multiply_steady_state
                X[k, s.exo_id] = xds[s.exo_id]*s.value
            else
                error("Option relative_to_initval of mshocks block cannot be used with a deterministic exogenous variable")
            end
        end
    end
    exo_det_length = size(X, 1) - ml
    if horizon > exo_det_length
        X = vcat(X, repeat(transpose(xds), horizon - exo_det_length, 1))
    end
    return X
end

"""
    simult_varexo_det_order1(context, y0, dr, exo_det_simul) -> Y

The mean forecast with deterministic exogenous variables at order 1 and zero stochastic shocks
(ported from matlab/stochastic_solver/simult_varexo_det.m, Dynare 7.2): `Y[:, 1] = y0`, then for
`t = 1, ..., size(exo_det_simul, 1) - maximum_lag`,
`y_t = ys + ghx (y_{t-1} - ys)[states] + Σ_j ghud[j] (x_{t+j-1} - xss)`, `j = 1` to
`min(L + 1 - t, L)`, `L = dr.exo_det_length`: the deterministic exogenous variables are
anticipated up to period `L` only. Columns of `Y` are the periods, rows the endogenous variables
(declaration order).
"""
function simult_varexo_det_order1(context::Context, y0::Vector{Float64}, dr::StochSimulDecisionRule,
                                  exo_det_simul::AbstractMatrix{Float64})
    model = context.models[1]
    ml = model.maximum_lag
    ml == 1 || error("forecast: varexo_det with maximum_lag = $ml is not supported by Dynare.jl yet")
    xds = context.results.model_results[1].trends.exogenous_det_steady_state
    xds = isempty(xds) ? zeros(model.exogenous_deterministic_nbr) : Vector{Float64}(xds)
    T = size(exo_det_simul, 1) - ml
    L = dr.exo_det_length
    ov = dr.order_var
    ys = dr.ys[ov]
    states = dr.nstatic .+ (1:dr.nspred)
    Y = zeros(model.endogenous_nbr, T + 1)
    Y[:, 1] .= y0
    for i in (ml + 1):(T + ml)
        y = ys .+ dr.ghx*(Y[ov, i - 1][states] .- ys[states])
        for j in 1:min(ml + L + 1 - i, L)
            y .+= dr.ghud[j]*(exo_det_simul[i + j - 1, :] .- xds)
        end
        Y[ov, i] .= y
    end
    return Y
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
    # +forecasts/run.m: the graphs unless nograph, in the estimation command's graph_format
    g = get(context.workspaces, :estimation_graph_options, (nograph = false, nodisplay = false, graph_format = ["eps"]))
    if g.nograph
        context.workspaces[:forecast_graphs] = GraphFigure[]
    else
        plot_forecast_bands(context, fr; nodisplay = g.nodisplay, formats = g.graph_format)
    end
    return fr
end

"""
    plot_forecast_bands(context, fr; nodisplay = false, formats = ["eps"]) -> Vector{GraphFigure}

The graphs of the forecasts `fr` (ported from matlab/+forecasts/graph.m, Dynare 7.2; see
[`forecast_figures`](@ref)): twelve panels a figure on a 3 × 4 grid, the mean forecast and the bounds of the
band of each variable, saved in `<model>/graphs/forcst_<k>` (with measurement errors also `forcst_ME_<k>`) for
each of MATLAB's `graph_format` values `formats` (eps and fig saved as PNG, none: no file); not displayed with
`nodisplay`. Returns the figures, also stored in `context.workspaces` ([`forecast_graph_results`](@ref)).
Before 2026-12-22: Dynare.jl's own layout, files `forecast_<k>`.
"""
function plot_forecast_bands(context::Context, fr::ForecastResults; nodisplay = false, formats = ["eps"])
    figs = forecast_figures(fr)
    draw_graph_figures!(figs, context, formats; display = !nodisplay && GRAPH_DISPLAY[])
    context.workspaces[:forecast_graphs] = figs
    return figs
end
