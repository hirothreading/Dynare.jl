# The smoother after an MCMC (estimation option `smoother` with `mh_replic > 0`). Ported from
# Dynare 7.2 (Dynare Team, GPL-3+): matlab/estimation/prior_posterior_statistics.m,
# prior_posterior_statistics_core.m (the smoother of each posterior draw: DsgeSmoother.m, or with
# OccBin occbin.DSGE_smoother.m / occbin.IVF_posterior.m), pm3.m and posterior_moments.m (the
# statistics over the draws), set_number_of_subdraws.m and get_posterior_subsample.m (which
# draws), and the post-MCMC part of dynare_estimation_1.m.

"""
Posterior statistics of a smoothed quantity over the draws (MATLAB's pm3.m with
posterior_moments.m): arrays with the quantity's own dimensions (periods × variables, or
variables), `deciles` with a leading dimension of 9. The kernel density estimate (`density`) is
not computed.
"""
struct PosteriorMoments{N, M}
    mean::Array{Float64, N}
    median::Array{Float64, N}
    var::Array{Float64, N}
    hpd_inf::Array{Float64, N}
    hpd_sup::Array{Float64, N}
    deciles::Array{Float64, M}
end

# posterior_moments.m over the last dimension of `draws`
function posterior_moments_array(draws::AbstractArray, conf_sig)
    dims = size(draws)[1:end-1]
    out = [zeros(dims) for _ in 1:5]
    deciles = zeros(9, dims...)
    for I in CartesianIndices(dims)
        m = mh_posterior_moments(vec(draws[I, :]), conf_sig)
        out[1][I], out[2][I], out[3][I] = m.mean, m.median, m.var
        out[4][I], out[5][I] = m.hpd_interval[1], m.hpd_interval[2]
        deciles[:, I] = m.deciles
    end
    return PosteriorMoments(out..., deciles)
end

"""
Results of the smoother after an MCMC (MATLAB: `oo_.SmoothedVariables.Mean.<variable>` etc.):
for each quantity, a [`PosteriorMoments`](@ref) over the successful draws, arrays periods ×
variables (in the order of `endogenous_names`, `exogenous_names`, `observed_names`).

- `draws`: the parameter draws the smoother ran at (draws × estimated parameters, Dynare.jl's
  order), `successful`: whether the smoother succeeded at each (MATLAB drops the others).
- `smoothed_variables`, `updated_variables` (all NaN with the IVF smoother, as MATLAB),
  `smoothed_shocks`, `smoothed_measurement_errors` (with estimated measurement errors only, as
  MATLAB), `initial_state` (`oo_.Smoother.Init_State`; not with the IVF smoother).
- `filtered_variables` (`oo_.FilteredVariables`: the first of `filter_step_ahead`, periods 1..T),
  `filtered_variables_k_step_ahead` (`oo_.FilteredVariablesKStepAhead`: the posterior mean of each
  step, (step, variable, T + max step), zero where there is no forecast) and
  `filtered_variables_steps` (`oo_.Filtered_Variables_<k>_step_ahead`, one `PosteriorMoments` per
  step); empty without `filter_step_ahead`.
- `state_uncertainty`: mean, median and variance over the draws of Var(y_t | all data)
  (variable × variable × period; MATLAB's `quantile`-based HPD and deciles are not computed).
- `occbin_regime`, `occbin_realtime_regime` (OccBin): statistics of the regime `duration`
  (`regimestart[end] - 1`) and `start` (first binding start - 1, 0 if none) in each period
  (periods × 2).
- `per_draw`: the stored results of each successful draw (`smoothed`: T × n × draws, `shocks`,
  `updated`, `regimes`, `mean_forecast` and `point_forecast`: horizon × n × draws), for checks.
- `mean_forecast`, `point_forecast` (the `forecast` option; MATLAB: `oo_.MeanForecast`,
  `oo_.PointForecast`): periods 1..horizon × variables (all endogenous variables), the forecast
  from the last smoothed values of each draw without shocks, and with shocks drawn for each draw;
  `point_forecast_me` (`oo_.PointForecastME`, with measurement errors): observed variables, the
  point forecast plus measurement errors drawn for each draw.
- `constant`, `trend` (MATLAB: `oo_.Constant`, `oo_.Trend`, prior_posterior_statistics_core.m's smoothed
  constant and trend): periods × variables; the constant is the steady state of each draw, the trend zero for
  the observed variables and `NaN` for the others (Dynare.jl's estimation has no trend and no `prefilter`
  after an MCMC).
"""
struct PosteriorSmootherResults
    endogenous_names::Vector{String}
    exogenous_names::Vector{String}
    observed_names::Vector{String}
    draws::Matrix{Float64}
    successful::Vector{Bool}
    smoothed_variables::PosteriorMoments
    updated_variables::PosteriorMoments
    smoothed_shocks::PosteriorMoments
    smoothed_measurement_errors::Union{Nothing, PosteriorMoments}
    initial_state::Union{Nothing, PosteriorMoments}
    filter_step_ahead::Vector{Int}
    filtered_variables::Union{Nothing, PosteriorMoments}
    filtered_variables_k_step_ahead::Array{Float64, 3}
    filtered_variables_steps::Vector{PosteriorMoments}
    state_uncertainty::Union{Nothing, NamedTuple}
    occbin_regime::Union{Nothing, PosteriorMoments}
    occbin_realtime_regime::Union{Nothing, PosteriorMoments}
    per_draw::NamedTuple
    mean_forecast::Union{Nothing, PosteriorMoments}
    point_forecast::Union{Nothing, PosteriorMoments}
    point_forecast_me::Union{Nothing, PosteriorMoments}
    constant::Union{Nothing, PosteriorMoments}
    trend::Union{Nothing, PosteriorMoments}
end

# duration and start of each period's regime (pm3.m, one constraint)
function occbin_regime_duration_start(r::OccbinRegime)
    duration = r.regimestart[1][end] - 1
    k = findfirst(identity, r.regime[1])
    start = k === nothing ? 0 : r.regimestart[1][k] - 1
    return duration, start
end

"""
    occbin_random_initial_state_smoother(context, observations, varobs, s, o, steps, options, rng, z = nothing)

The OccBin smoother of one posterior draw with `smoothed_state_uncertainty` (MATLAB:
prior_posterior_statistics_core.m): after the smoother, a random initial state is drawn from the
smoothed initial state and its variance (over the state variables: `U sqrt(S) z + a0`, `U S U'`
the SVD of the symmetrized variance, singular values above `kalman_tol`, `z` standard normal
from `rng`, or the columns of the matrix `z`, one for each random state drawn), and the smoother runs
again from it (`lik_init = 2`, `Harvey_scale_factor = 0`), up to 10 times, with MATLAB's fallbacks: in the first try after a failure, from the deviation of the
smoothed initial state taken as a level (MATLAB's code does that), then, in the first or last
try, the smoother without a given initial state; otherwise another draw. Returns `(s, o)` of the
last run.
"""
function occbin_random_initial_state_smoother(context, observations, varobs, s, o, steps, options, rng, z = nothing)
    ys = context.results.model_results[1].trends.endogenous_steady_state
    states = context.models[1].i_bkwrd_b
    a0 = s.initial_state .- ys
    alphahat1 = a0[states]
    V0 = o.initial_state_uncertainty[states, states]
    F = svd(0.5 * (V0 + V0'))
    is = findall(>(1e-10), F.S)
    sq = Diagonal(sqrt.(F.S[is]))
    U = F.U[:, is]
    ndraws = 0
    function draw()
        isempty(is) && return copy(alphahat1)
        ndraws += 1
        z === nothing && return U * sq * randn(rng, length(is)) + alphahat1
        size(z, 1) == length(is) && size(z, 2) >= ndraws ||
            throw(OccbinUnsupportedError("posterior_smoother: draw $ndraws of the initial state needs $(length(is)) numbers; the draws given are $(size(z, 1)) x $(size(z, 2))"))
        return U * sq * z[:, ndraws] + alphahat1
    end
    alphahat01 = draw()
    levels = copy(ys)
    run(lv) = occbin_dsge_smoother(context, observations, varobs; filter_step_ahead = steps, state_uncertainty = true,
                                   options = options, initial_levels = lv)
    error_flag = 1
    niter = 0
    while error_flag != 0 && niter < 10
        niter += 1
        levels[states] = alphahat01 + ys[states]
        s, o = run(levels)
        if o.error_flag != 0
            if !isempty(is) && niter == 1
                levels[states] = alphahat1      # as MATLAB: the deviation, as a level
                s, o = run(levels)
            end
            if o.error_flag != 0 && (niter == 1 || niter == 10)
                s, o = occbin_dsge_smoother(context, observations, varobs; filter_step_ahead = steps,
                                            state_uncertainty = true, options = options)
            else
                alphahat01 = draw()
                o.error_flag = 1
            end
        end
        error_flag = o.error_flag
    end
    return s, o
end

"""
    posterior_smoother(context, draws, observations, varobs; filter_step_ahead = Int[],
                       state_uncertainty = false, conf_sig = 0.9, rng = Random.default_rng(), display = true,
                       forecast = 0, forecast_draws = nothing, forecast_me_draws = nothing,
                       initial_state_draws = nothing)

The smoother at each parameter draw (`draws`: draws × estimated parameters, Dynare.jl's order) and
the posterior statistics of its results. Ported from matlab/estimation/prior_posterior_statistics.m,
prior_posterior_statistics_core.m and pm3.m (Dynare 7.2): the classical smoother of a linear
model, or with OccBin the OccBin smoother (without the linear smoother) or, with
`smoother_inversion_filter`, the IVF smoother. A draw where the smoother fails is dropped, with
MATLAB's message, and the statistics are over the others. With OccBin and
`smoothed_state_uncertainty`, the smoother of each draw restarts from a random initial state
([`occbin_random_initial_state_smoother`](@ref), with `rng`, or for draw `b` with the standard normal
numbers `initial_state_draws[b]`, a matrix with a column for each random state drawn), as MATLAB. Returns a
[`PosteriorSmootherResults`](@ref).

With `forecast = h > 0` (prior_posterior_statistics_core.m and its
simulate_posterior_forecasts; with OccBin constraints the piecewise-linear simulations of
[`occbin_posterior_draw_forecasts!`](@ref) instead), at each draw the forecast over `h` periods from the last smoothed
values with the draw's first-order decision rule, without shocks (`MeanForecast`) and with shocks
`chol(Σe)' * z` over the shocks of non-zero variance, `z` standard normal `nxs × h`
(`PointForecast`; `forecast_draws[b]` for draw `b`, or drawn from `rng`, as MATLAB's
`randn(nxs,1,h)`); with measurement errors, the observed variables of the point forecast plus
`chol(H) * randn(nobs, h)` as MATLAB's code (`chol` upper; `forecast_me_draws[b]` or `rng`).
With OccBin, a draw whose forecast simulation fails is left out of the statistics of the forecasts
only, with a message (MATLAB 7.2 stops with an error); its forecasts in `per_draw` are `NaN`.
"""
function posterior_smoother(context::Context, draws::AbstractMatrix, observations, varobs; filter_step_ahead = Int[],
                            state_uncertainty::Bool = false, conf_sig = 0.9, rng = Random.default_rng(),
                            display::Bool = true, forecast::Integer = 0, forecast_draws = nothing,
                            forecast_me_draws = nothing, initial_state_draws = nothing)
    model = context.models[1]
    symboltable = context.symboltable
    results = context.results.model_results[1]
    endo = String.(get_endogenous(symboltable))
    exo = String.(get_exogenous(symboltable))
    n, nx = length(endo), length(exo)
    T = size(observations, 2)
    occbin = !isempty(context.work.occbin.constraints)
    ivf = occbin && context.work.occbin.smoother.inversion_filter
    steps = ivf ? Int[] : collect(Int, filter_step_ahead)   # MATLAB empties filter_step_ahead after the IVF estimation
    uncertainty = state_uncertainty && !ivf
    K = isempty(steps) ? 1 : maximum(steps)
    options = occbin ? deepcopy(context.work.occbin.smoother) : nothing
    if occbin
        options.debug = false
        options.linear_smoother = false   # MATLAB: a speed-up
    end
    nvn = count(t -> t in (EstSDMeasurement, EstVarMeasurement), context.work.estimated_parameters.parametertype)
    problem = occbin ? nothing : DSGELogPosteriorDensity(context, observations, varobs)
    B = size(draws, 1)
    smoothed = fill(NaN, T, n, B)
    updated = fill(NaN, T, n, B)
    shocks = fill(NaN, T, nx, B)
    errors = fill(NaN, T, length(varobs), B)
    init = fill(NaN, n, B)
    kstep = fill(NaN, length(steps), n, T + K, B)
    unc = uncertainty ? fill(NaN, n, n, T, B) : zeros(0, 0, 0, 0)
    horizon = Int(forecast)
    fmean = fill(NaN, horizon, n, B)
    fpoint = fill(NaN, horizon, n, B)
    H = context.work.Sigma_m
    has_me = horizon > 0 && !isempty(H) && any(!=(0), H)
    obs_ids = [findfirst(==(String(v)), endo) for v in varobs]
    fpoint_me = has_me ? fill(NaN, horizon, length(varobs), B) : zeros(0, 0, 0)
    forecast_ok = falses(B)   # with OccBin, the simulation can fail although the smoother succeeded
    regimes = Vector{Vector{OccbinRegime}}(undef, B)
    rt_regimes = Vector{Vector{OccbinRegime}}(undef, B)
    ok = falses(B)
    ys_draws = fill(NaN, n, B)
    # every draw starts its steady-state computation from the steady state at this point, as
    # MATLAB's prior_posterior_statistics_core.m (its oo_.steady_state is not changed in the loop
    # over the draws); see mh_log_posterior
    start = mode_search_steady_state_start(context)
    for b in 1:B
        reset_steady_state_start!(context, start)
        θ = collect(Float64, draws[b, :])
        s = nothing
        failure = ""
        try
            if ivf
                s, o = occbin_ivf_smoother(θ, context, observations, varobs)
                s === nothing && (failure = "the IVF smoother failed (error $(o.error_flag))")
                s === nothing || (regimes[b] = o.regime_history; rt_regimes[b] = o.regime_history)
            elseif occbin
                set_estimated_parameters!(context, θ)
                s, o = occbin_dsge_smoother(context, observations, varobs; filter_step_ahead = steps,
                                            state_uncertainty = uncertainty, options = options)
                if uncertainty && o.error_flag == 0
                    s, o = occbin_random_initial_state_smoother(context, observations, varobs, s, o, steps, options, rng,
                                                                initial_state_draws === nothing ? nothing : initial_state_draws[b])
                end
                if o.error_flag != 0
                    failure = "OccBin smoother error $(o.error_flag)"
                    s = nothing
                else
                    regimes[b] = o.regime_history
                    rt_regimes[b] = o.realtime_regime_history
                end
            else
                if isfinite(problem(θ))
                    s = dsge_smoother(context, observations, varobs; filter_step_ahead = steps,
                                      state_uncertainty = uncertainty)
                else
                    failure = "the model can't be solved at this draw"
                end
            end
        catch e
            e isa Union{OccbinUnsupportedError, ModelFunctionsError} && rethrow()
            failure = sprint(showerror, e)
            s = nothing
        end
        if s === nothing
            display && println("\nprior_posterior_statistics: One of the draws failed with the error:\n$failure")
            continue
        end
        ok[b] = true
        ys_draws[:, b] = results.trends.endogenous_steady_state
        smoothed[:, :, b] = s.smoothed_variables
        updated[:, :, b] = s.updated_variables
        shocks[:, :, b] = s.smoothed_shocks
        nvn > 0 && (errors[:, :, b] = s.smoothed_measurement_errors)
        ivf || (init[:, b] = s.initial_state)
        if !isempty(steps)
            kstep[:, :, :, b] = s.filtered_variables_k_step_ahead
        end
        uncertainty && (unc[:, :, :, b] = s.state_uncertainty)
        if horizon > 0
            z = forecast_draws === nothing ? nothing : forecast_draws[b]
            if occbin
                code = occbin_posterior_draw_forecasts!(view(fmean, :, :, b), view(fpoint, :, :, b), context, s, endo,
                                                        horizon, z, rng)
                forecast_ok[b] = code == 0
                code == 0 || !display ||
                    println("\nprior_posterior_statistics: the OccBin forecast of one of the draws failed with the error:\n" *
                            estimation_error_message(code))
            else
                posterior_draw_forecasts!(view(fmean, :, :, b), view(fpoint, :, :, b), context, s, endo, horizon, z, rng)
                forecast_ok[b] = true
            end
            if has_me && forecast_ok[b]
                # prior_posterior_statistics_core.m: chol(H(i,i))*randn(nxs, horizon) on the observed
                # variables with a non-zero variance, added to the point forecast
                i_me = [i for i in axes(H, 1) if H[i, i] != 0]
                e = forecast_me_draws === nothing ? randn(rng, length(i_me), horizon) : forecast_me_draws[b]
                me = zeros(length(varobs), horizon)
                # as MATLAB's code: the upper Cholesky factor times the draws (covariance U*U', which
                # is H only for uncorrelated measurement errors)
                me[i_me, :] = cholesky(Symmetric(Matrix{Float64}(H[i_me, i_me]))).U * e
                fpoint_me[:, :, b] = fpoint[:, obs_ids, b] .+ transpose(me)
            end
        end
    end
    good = findall(ok)
    isempty(good) && error("estimation: the smoother failed at every posterior draw")
    pm(A) = posterior_moments_array(selectdim(A, ndims(A), good), conf_sig)
    # the forecasts: over the draws whose simulations succeeded (all of them without OccBin)
    good_forecast = findall(forecast_ok)
    horizon > 0 && !isempty(good) && isempty(good_forecast) &&
        error("estimation: the OccBin forecast failed at every posterior draw")
    pmf(A) = posterior_moments_array(selectdim(A, 3, good_forecast), conf_sig)
    filtered = nothing
    kmean = zeros(length(steps), n, T + K)
    ksteps = PosteriorMoments[]
    if !isempty(steps)
        # pm3.m: FilteredVariables from the first step of filter_step_ahead, periods 2..T+1
        filtered = pm(permutedims(kstep[1, :, 2:T+1, :], (2, 1, 3)))
        for (i, k) in enumerate(steps)
            m = pm(permutedims(kstep[i, :, 1+k:T+k, :], (2, 1, 3)))
            push!(ksteps, m)
            kmean[i, :, 1+k:T+k] = transpose(m.mean)
        end
    end
    regstats(rs) = begin
        A = zeros(T, 2, length(good))
        for (j, b) in enumerate(good), t in 1:T
            A[t, 1, j], A[t, 2, j] = occbin_regime_duration_start(rs[b][t])
        end
        posterior_moments_array(A, conf_sig)
    end
    uncertainty_stats = nothing
    if uncertainty
        U = unc[:, :, :, good]
        uncertainty_stats = (mean = dropdims(mean(U; dims = 4); dims = 4), median = dropdims(median(U; dims = 4); dims = 4),
                             var = dropdims(var(U; dims = 4); dims = 4))
    end
    return PosteriorSmootherResults(
        endo, exo, String.(varobs), Matrix{Float64}(draws), Vector{Bool}(ok),
        pm(smoothed), pm(updated), pm(shocks),
        nvn > 0 ? pm(errors) : nothing,
        pm(init),    # all NaN with the IVF smoother, as MATLAB
        steps, filtered, kmean, ksteps, uncertainty_stats,
        occbin ? regstats(regimes) : nothing,
        occbin ? regstats(rt_regimes) : nothing,
        (smoothed = smoothed[:, :, good], shocks = shocks[:, :, good], updated = updated[:, :, good],
         regimes = occbin ? regimes[good] : Vector{OccbinRegime}[], mean_forecast = fmean[:, :, good],
         point_forecast = fpoint[:, :, good]),
        horizon > 0 ? pmf(fmean) : nothing, horizon > 0 ? pmf(fpoint) : nothing, has_me ? pmf(fpoint_me) : nothing,
        posterior_constant_trend(ys_draws[:, good], T, obs_ids, conf_sig)...,
    )
end

"""
    posterior_constant_trend(ys_draws, T, obs_ids, conf_sig) -> (constant, trend)

The smoothed constant and trend of prior_posterior_statistics_core.m (Dynare 7.2) after an MCMC, as pm3.m
summarises them (`oo_.Constant`, `oo_.Trend`): the constant of each draw is its steady state (`ys_draws`:
variables × draws) in every one of the `T` periods; the trend is zero for the observed variables (`obs_ids`,
no observation trend and no `prefilter` here) and `NaN` for the others, as MATLAB's `stock_smoothed_trend`.
Arrays periods × variables.
"""
function posterior_constant_trend(ys_draws::AbstractMatrix, T::Integer, obs_ids, conf_sig)
    n, B = size(ys_draws)
    c = posterior_moments_array(ys_draws, conf_sig)
    rep(a) = repeat(reshape(a, 1, n), T, 1)
    constant = PosteriorMoments(rep(c.mean), rep(c.median), rep(c.var), rep(c.hpd_inf), rep(c.hpd_sup),
                                repeat(reshape(c.deciles, 9, 1, n), 1, T, 1))
    z = posterior_moments_array(zeros(1, B), conf_sig)
    tr = [fill(NaN, T, n) for _ in 1:5]
    dec = fill(NaN, 9, T, n)
    for j in obs_ids
        for (a, v) in zip(tr, (z.mean[1], z.median[1], z.var[1], z.hpd_inf[1], z.hpd_sup[1]))
            a[:, j] .= v
        end
        dec[:, :, j] .= z.deciles[:, 1]
    end
    return constant, PosteriorMoments(tr..., dec)
end

"""
    posterior_draw_forecasts!(fmean, fpoint, context, s, endo, horizon, z, rng)

The forecasts of one parameter draw (prior_posterior_statistics_core.m with
simulate_posterior_forecasts, Dynare 7.2): from the last smoothed values of the smoother results
`s`, with the first-order decision rule of the current parameters, `horizon` periods without shocks
(`fmean`, horizon × endogenous variables) and with the shocks `z' * chol(Σe)` (`fpoint`; `z` the
standard normal draws, `nxs × horizon`, or drawn from `rng`).
"""
function posterior_draw_forecasts!(fmean, fpoint, context::Context, s::SmootherResults, endo, horizon, z, rng)
    model = context.models[1]
    n = model.endogenous_nbr
    nx = model.exogenous_nbr
    y0 = zeros(n)
    for (i, v) in enumerate(endo)
        k = findfirst(==(v), s.endogenous_names)
        k === nothing && error("estimation: forecast: no smoothed values for $v")
        y0[i] = s.smoothed_variables[end, k]
    end
    dr = current_first_order_dr(context)
    Y = zeros(n, horizon + 1)
    simult_!(Y, y0, dr, zeros(horizon, nx), 1, false)
    fmean .= transpose(view(Y, :, 2:horizon+1))
    Σe = Matrix{Float64}(model.Sigma_e)
    i_exo = [j for j in 1:nx if Σe[j, j] != 0]
    exo = zeros(horizon, nx)
    if !isempty(i_exo)
        e = z === nothing ? randn(rng, length(i_exo), horizon) : z
        size(e) == (length(i_exo), horizon) || error("posterior_smoother: the forecast draws must be $(length(i_exo)) x $horizon")
        exo[:, i_exo] = transpose(e) * cholesky(Symmetric(Σe[i_exo, i_exo])).U
    end
    simult_!(Y, y0, dr, exo, 1, false)
    fpoint .= transpose(view(Y, :, 2:horizon+1))
    return nothing
end

"""
    occbin_posterior_draw_forecasts!(fmean, fpoint, context, s, endo, horizon, z, rng) -> error code

The forecasts of one parameter draw of a model with OccBin constraints: the piecewise-linear
simulation over `horizon` periods from the last smoothed values of the smoother results `s`,
without shocks (`fmean`, horizon × endogenous variables, levels) and with one draw of shocks,
unexpected in each period (`fpoint`). Ported from the OccBin branch of
matlab/estimation/prior_posterior_statistics_core.m and from matlab/+occbin/forecast.m (Dynare 7.2):
the solver options are those of `occbin_setup` with `maxit = 30` and `check_ahead_periods = 30`
(`options_.occbin.forecast`), no guess of the regimes; the shocks are `U*sqrt(S)*z`, `U S U'` the
singular value decomposition of the covariance matrix of the shocks of non-zero variance, `z`
standard normal, `nxs × horizon` (drawn from `rng` if `nothing`).

Three bugs of Dynare 7.2's caller are not reproduced (see test/parity/occbin_forecast_mcmc/README.md):
its horizon is always 8, whatever the `forecast` option (an error for other values); it gives the
initial state as a deviation from the steady state where occbin.forecast expects levels (which
subtracts the steady state once more); it adds the steady state to a path already in levels.

The model must be solved at the current parameters (the draw's smoother has done it): only the
regime matrices are computed here. Returns 0, or the solver's error code (310 to 313) with `NaN` in
both forecasts.
"""
function occbin_posterior_draw_forecasts!(fmean, fpoint, context::Context, s::SmootherResults, endo, horizon, z, rng)
    setup = context.work.occbin
    model = context.models[1]
    nx = model.exogenous_nbr
    ys = copy(context.results.model_results[1].trends.endogenous_steady_state)
    Σe = Matrix{Float64}(model.Sigma_e)
    i_exo = [j for j in 1:nx if Σe[j, j] != 0]
    e = z === nothing ? randn(rng, length(i_exo), horizon) : z
    size(e) == (length(i_exo), horizon) || error("posterior_smoother: the forecast draws must be $(length(i_exo)) x $horizon")
    opts = deepcopy(setup.simul)
    opts.maxit = 30
    opts.check_ahead_periods = 30
    opts.periods = horizon
    opts.init_regime = OccbinRegime[]
    opts.init_binding_indicator = Matrix{Bool}(undef, 0, 0)
    opts.piecewise_only = true
    opts.endo_init = zeros(length(ys))
    for (i, v) in enumerate(endo)
        k = findfirst(==(v), s.endogenous_names)
        k === nothing && error("estimation: forecast: no smoothed values for $v")
        opts.endo_init[i] = s.smoothed_variables[end, k] - ys[i]
    end
    DM = OccbinDM(context, setup.constraints)
    solve = length(setup.constraints) == 1 ? occbin_solve_one_constraint : occbin_solve_two_constraints
    F = svd(Σe[i_exo, i_exo])
    paths = ((fmean, collect(1:nx), zeros(horizon, nx)),
             (fpoint, i_exo, Matrix(transpose(F.U * Diagonal(sqrt.(F.S)) * e))))
    for (f, exo_pos, shocks) in paths
        opts.exo_pos = exo_pos
        opts.SHOCKS = shocks
        out = solve(DM, setup.difference, context.work.params, ys, opts)
        if out.error_flag != 0
            fmean .= NaN     # neither forecast of a draw is kept when one of the simulations fails
            fpoint .= NaN
            return out.error_flag
        end
        f .= out.piecewise .+ transpose(ys)
    end
    return 0
end

"""
    posterior_smoother_draws(chains, options; rng = Random.default_rng(), max_subsample_draws = 1200,
                             sub_draws = -1)

The parameter draws of the smoother after an MCMC, as MATLAB's prior_posterior_statistics.m picks
them ([`posterior_number_of_subdraws`](@ref), [`posterior_statistics_draws`](@ref)): `B = sub_draws`
or `min(posterior_max_subsample_draws, kept draws)`; the first `B` kept draws, chain after chain,
when `B` is the number of kept draws of one chain, otherwise `B` draws at random with replacement
(uniforms from `rng`).
"""
function posterior_smoother_draws(chains::MHChains, options::MHOptions; rng = Random.default_rng(),
                                  max_subsample_draws::Integer = 1200, sub_draws::Integer = -1)
    replic, npar, nblck = size(chains.draws)
    B, _, _ = posterior_number_of_subdraws(replic, nblck, options.drop, sub_draws, max_subsample_draws)
    return posterior_statistics_draws(chains, options.drop, B; uniform = () -> rand(rng),
                                      max_nruns = mh_max_nruns(npar, options))
end
