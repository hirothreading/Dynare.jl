# calib_smoother, and the smoother that MATLAB Dynare's evaluate_smoother.m runs for it and for
# the shock decompositions (shock_decomposition, realtime_shock_decomposition,
# initial_condition_decomposition).
# Ported from matlab/kalman/evaluate_smoother.m, matlab/kalman/DsgeSmoother.m (initial state of
# the filter), matlab/kalman/missing_DiffuseKalmanSmootherH1_Z.m (filter_covariance,
# filter_decomposition), matlab/kalman/store_smoother_results.m and the data options of
# matlab/estimation/dynare_estimation_init.m (Dynare 7.2). The smoothers themselves are those of
# the estimation command: `dsge_smoother`, `dsge_smoother_redux` (src/estimation/smoother.jl),
# `occbin_dsge_smoother` and `occbin_ivf_smoother` (src/occbin/smoother.jl).

"""
    CalibSmootherInfo

What MATLAB's `store_smoother_results.m` stores in `oo_.Smoother` besides the smoothed series
(which are in `context.results.model_results[1].estimation.smoother`, a
[`SmootherResults`](@ref)), and the options of the run. Arrays are in declaration order.

- `parameter_set`, `first_obs`, `nobs`: the parameters and the sample of the smoother
  (`first_obs` counts from the first row of the data file).
- `filtered_vars`, `filter_step_ahead`: as MATLAB's `options_` after `dynare_estimation_init.m`
  (`filtered_vars` implies `filter_step_ahead = [1]`, and `filter_step_ahead` implies
  `filtered_vars`); without them MATLAB stores no `oo_.FilteredVariables`.
- `kalman_algo`, `smoother_redux`, `occbin` (the OccBin smoother ran), `inversion_filter`.
- `steady_state`, `trend_coeffs`, `constant`: `oo_.Smoother.SteadyState`, `.TrendCoeffs`,
  `.Constant` (the same in every period).
- `variance`: `oo_.Smoother.Variance` (`filter_covariance`), Var(y_t | data up to t - 1),
  variable × variable × (nobs + 1).
- `k_step_ahead_variances`: `oo_.FilteredVariablesKStepAheadVariances` (`filter_covariance`
  and `filter_step_ahead`), step × variable × variable × (nobs + max step).
- `filter_decomposition`: `oo_.FilteredVariablesShockDecomposition` (`filter_decomposition`),
  step × variable × shock × (nobs + max step).
"""
struct CalibSmootherInfo
    parameter_set::String
    first_obs::Int
    nobs::Int
    filtered_vars::Bool
    filter_step_ahead::Vector{Int}
    kalman_algo::Int
    smoother_redux::Bool
    occbin::Bool
    inversion_filter::Bool
    steady_state::Vector{Float64}
    trend_coeffs::Vector{Float64}
    constant::Vector{Float64}
    variance::Union{Nothing, Array{Float64, 3}}
    k_step_ahead_variances::Union{Nothing, Array{Float64, 4}}
    filter_decomposition::Union{Nothing, Array{Float64, 4}}
end

"""
    SmootherCommandOptions

The options of `calib_smoother` and of the shock decomposition commands that reach
`evaluate_smoother.m` (MATLAB's `options_`). `first_obs = 0` and `nobs = 0` mean "not set" (MATLAB:
the values of the previous estimation or smoother command, else the whole data file).
"""
Base.@kwdef mutable struct SmootherCommandOptions
    datafile::String = ""
    first_obs::Int = 0
    nobs::Int = 0
    parameter_set::String = ""
    filtered_vars::Bool = false
    filter_step_ahead::Vector{Int} = Int[]
    filter_covariance::Bool = false
    filter_decomposition::Bool = false
    smoother_redux::Bool = false
    kalman_algo::Int = 0
    prefilter::Int = 0
    heteroskedastic_filter::Bool = false
end

# options of the manual that Dynare.jl doesn't support yet (calib_smoother and the shock
# decompositions): the JSON name and the manual's name
const SMOOTHER_UNSUPPORTED_OPTIONS = Dict(
    "loglinear" => "loglinear",
    "diffuse_filter" => "diffuse_filter",
    "lik_init" => "diffuse_filter",
    "diffuse_kalman_tol" => "diffuse_kalman_tol",
    "use_univariate_filters_if_singularity_is_detected" => "use_univariate_filters_if_singularity_is_detected",
    "use_univariate_smoother_if_singularity_is_detected" => "use_univariate_smoother_if_singularity_is_detected",
    "xls_sheet" => "xls_sheet",
    "xls_range" => "xls_range",
    "kalman_tol" => "kalman_tol",
)

const SMOOTHER_PARAMETER_SETS = ("calibration", "prior_mode", "prior_mean", "posterior_mode",
                                 "posterior_mean", "posterior_median", "mle_mode")

"""
    smoother_command_option!(opts, k, v, command)

Reads option `k` (preprocessor JSON name) with value `v` into `opts`; returns `false` if `k` is not
an option of the smoother. Raises an error for the options of the manual that are not supported
yet.
"""
function smoother_command_option!(opts::SmootherCommandOptions, k::AbstractString, v, command::AbstractString)
    haskey(SMOOTHER_UNSUPPORTED_OPTIONS, k) &&
        error("$command: option $(SMOOTHER_UNSUPPORTED_OPTIONS[k]) is not supported yet")
    if k == "datafile"
        opts.datafile = String(v)
    elseif k == "first_obs"
        if v isa AbstractVector
            length(v) == 1 ||
                error("$command: first_obs = [$(first(v)):$(last(v))] is not supported (MATLAB Dynare 7.2 rejects it too)")
            v = only(v)
        end
        (v isa Integer && v >= 1) || error("$command: first_obs must be a positive integer")
        opts.first_obs = v
    elseif k == "nobs"
        if v isa AbstractVector
            # MATLAB Dynare 7.2 rejects the range form that the manual shows (calib_smoother
            # fixture fs_cs_nobs_range)
            length(v) == 1 ||
                error("$command: nobs = [$(first(v)):$(last(v))] is not supported (MATLAB Dynare 7.2 rejects it too: " *
                      "\"In an expression like A:B, A and B must be one element dates objects.\")")
            v = only(v)
        end
        (v isa Integer && v >= 1) || error("$command: nobs must be a positive integer")
        opts.nobs = v
    elseif k == "parameter_set"
        String(v) in SMOOTHER_PARAMETER_SETS ||
            error("$command: unknown parameter_set $v (one of $(join(SMOOTHER_PARAMETER_SETS, ", ")))")
        opts.parameter_set = String(v)
    elseif k == "filtered_vars"
        opts.filtered_vars = v != false && v != 0
    elseif k == "filter_step_ahead"
        opts.filter_step_ahead = collect(Int, v isa AbstractVector ? v : [v])
        all(>=(1), opts.filter_step_ahead) || error("$command: filter_step_ahead must hold positive integers")
    elseif k == "filter_covariance"
        opts.filter_covariance = v != false && v != 0
    elseif k == "filter_decomposition"
        opts.filter_decomposition = v != false && v != 0
    elseif k == "smoother_redux"
        opts.smoother_redux = v != false && v != 0
    elseif k == "kalman_algo"
        v in 0:4 || error("$command: kalman_algo = $v is not supported yet (only 0 to 4)")
        opts.kalman_algo = v
    elseif k == "prefilter"
        v in (0, 1) || error("$command: prefilter must be 0 or 1")
        opts.prefilter = v
    elseif k == "heteroskedastic_filter"
        opts.heteroskedastic_filter = v != false && v != 0
    else
        return false
    end
    return true
end

"""
    smoother_dataset(context, opts, command)

The observations of the smoother, as `dynare_estimation_init.m` and `makedataset.m` select them
(Dynare 7.2): the data file of the command, else the one of a previous command; `first_obs` (a
row of the data file) and `nobs` from the command, else those of the previous estimation or
`calib_smoother` command (`context.work.data`, the sample they used: MATLAB's `options_`
persists from one command to the next), else 1 and the whole file. Without any data file, the
sample of the previous estimation is the data (its rows are numbered as in the data file when
it has no dates). After a `data` command, its sample ([`data_command_dataset`](@ref)). Returns `(Y, periods, first_obs, nobs, datafile)`, `Y` observed variable ×
period (`missing` where not observed).
"""
function smoother_dataset(context::Context, opts::SmootherCommandOptions, command::AbstractString)
    varobs = context.work.observed_variables
    isempty(varobs) && error("$command: no observed variables (varobs)")
    data_command = data_command_dataset(context, opts, command)
    data_command === nothing || return data_command
    datafile = isempty(opts.datafile) ? context.work.datafile : opts.datafile
    previous = context.work.data
    has_previous = !isempty(previous) && size(previous, 1) > 0
    if !isempty(datafile)
        table = read_datafile(datafile, varobs)
        offset = 0
    elseif has_previous
        # the sample of the previous estimation (or calib_smoother) command
        labels = row_labels(previous)
        labels[1] isa Undated ||
            error("$command: the datafile option is needed (the data of the previous command have dates)")
        table = previous
        offset = Int(labels[1]) - 1
    else
        error("$command: the datafile option is needed")
    end
    names = column_labels(table)
    columns = [findfirst(==(Symbol(v)), names) for v in varobs]
    any(isnothing, columns) &&
        error("$command: the observed variable(s) $(join(varobs[isnothing.(columns)], ", ")) are not in the data")
    labels = row_labels(table)
    nrows = length(labels)
    # defaults: the sample of the previous command (MATLAB's persistent options_.first_obs and
    # options_.nobs), else the whole file
    previous_first = 1
    previous_nobs = 0
    if has_previous
        p = findfirst(==(row_labels(previous)[1]), labels)
        if p !== nothing
            previous_first = p + offset
            previous_nobs = size(previous, 1)
        end
    end
    first_obs = opts.first_obs > 0 ? opts.first_obs : previous_first
    nobs = opts.nobs > 0 ? opts.nobs : (previous_nobs > 0 ? previous_nobs : nrows + offset - first_obs + 1)
    first_row = first_obs - offset
    last_row = first_row + nobs - 1
    (first_row >= 1 && last_row <= nrows) ||
        error("$command: first_obs = $first_obs and nobs = $nobs go beyond the $(nrows + offset) observations of the data")
    # the option and the dates of the data for the heteroskedastic_shocks blocks (heteroskedastic.jl)
    set_heteroskedastic_filter!(context, opts.heteroskedastic_filter, labels[1])
    data = Matrix(table)
    Y = Matrix{Union{Missing, Float64}}(undef, length(varobs), nobs)
    for (i, c) in enumerate(columns), t in 1:nobs
        x = data[first_row + t - 1, c]
        Y[i, t] = (ismissing(x) || isnan(x)) ? missing : Float64(x)
    end
    return (Y = Y, periods = labels[first_row:last_row], first_obs = first_obs, nobs = nobs, datafile = datafile)
end

"""
    smoother_parameter_values(context, parameter_set, command)

The values of the estimated parameters for `parameter_set` (MATLAB: the `switch` of
evaluate_smoother.m, Dynare 7.2), or `nothing` for `calibration` (the current parameters).
"""
function smoother_parameter_values(context::Context, parameter_set::AbstractString, command::AbstractString)
    parameter_set == "calibration" && return nothing
    ep = context.work.estimated_parameters
    isempty(ep.prior) &&
        error("$command: parameter_set = $parameter_set needs an estimated_params block")
    if parameter_set == "prior_mean"
        # the declared means (MATLAB's bayestopt_.p1)
        return prior_mean(ep)
    elseif parameter_set == "prior_mode"
        return [prior_mode(p) for p in ep.prior]
    elseif parameter_set == "posterior_mode"
        mode = context.results.model_results[1].estimation.posterior_mode
        isempty(mode) && error("$command: parameter_set = posterior_mode needs the posterior mode (run estimation first)")
        return collect(Float64, mode)
    elseif parameter_set == "posterior_mean"
        isempty(ep.posterior_mean) &&
            error("$command: parameter_set = posterior_mean needs the posterior mean (run estimation with mh_replic > 0 first)")
        return collect(Float64, ep.posterior_mean)
    elseif parameter_set == "posterior_median"
        isempty(ep.posterior_median) &&
            error("$command: parameter_set = posterior_median needs the posterior median (run estimation with mh_replic > 0 first)")
        return collect(Float64, ep.posterior_median)
    elseif parameter_set == "mle_mode"
        error("$command: parameter_set = mle_mode is not supported yet (Dynare.jl has no maximum likelihood estimation)")
    end
    error("$command: unknown parameter_set $parameter_set")
end

"""
    current_estimated_parameter_values(context)

The current values of the estimated parameters (parameters, standard deviations, variances and
correlations of the shocks and measurement errors), the vector that `set_estimated_parameters!`
would set.
"""
function current_estimated_parameter_values(context::Context)
    ep = context.work.estimated_parameters
    Σe = context.models[1].Sigma_e
    Σm = context.work.Sigma_m
    values = Float64[]
    for (i, t) in zip(ep.index, ep.parametertype)
        v = if t == EstParameter
            context.work.params[i]
        elseif t == EstSDShock
            sqrt(Σe[i[1], i[2]])
        elseif t == EstVarShock
            Σe[i[1], i[2]]
        elseif t == EstSDMeasurement
            sqrt(Σm[i[1], i[2]])
        elseif t == EstVarMeasurement
            Σm[i[1], i[2]]
        elseif t == EstCorrShock
            Σe[i[1], i[2]] / sqrt(Σe[i[1], i[1]] * Σe[i[2], i[2]])
        else
            Σm[i[1], i[2]] / sqrt(Σm[i[1], i[1]] * Σm[i[2], i[2]])
        end
        push!(values, v)
    end
    return values
end

"""
    smoother_solve!(context)

Solves the model at the current parameters as MATLAB's `dynare_resolve` does in
DsgeSmoother.m: the steady state, the first-order decision rule and, with `lik_init = 1`, the
unconditional variance of the endogenous variables (the initial variance of the filter). With `lik_init = 1`
and a unit root that MATLAB counts as unstable: [`retry_with_matlab_qz_criterium`](@ref).
"""
function smoother_solve!(context::Context)
    model = context.models[1]
    results = context.results.model_results[1]
    ws = DynamicWs(context, order = 1)
    retry_with_matlab_qz_criterium(context, StochSimulOptions(Dict{String, Any}())) do options
        compute_stoch_simul!(context, ws, ComputeStochSimulWs(context), context.work.params, options;
                             variance_decomposition = false)
    end
    context.work.likelihood.lik_init == 1 &&
        compute_variance!(results.linearrationalexpectations, model.Sigma_e,
                          workspace(LinearRationalExpectations.VarianceWs, context))
    return nothing
end

"""
    filter_initial_state!(context, field)

Handles the `filter_initial_state` block: the values of the state variables in period 0 from
which the Kalman filter of `calib_smoother` (and of the shock decompositions) starts (MATLAB's
`M_.filter_initial_state`). The expressions are evaluated when the smoother runs, at its
parameters (set_Kalman_smoother_starting_values in matlab/kalman/DsgeSmoother.m, Dynare 7.2).
"""
function filter_initial_state!(context::Context, field::Dict{String, Any})
    symboltable = context.symboltable
    states = Tuple{Int, String}[]
    for s in field["states"]
        name = String(s["var"])
        (haskey(symboltable, name) && is_endogenous(name, symboltable)) ||
            error("filter_initial_state: $name is not an endogenous variable")
        lag = get(s, "lag", 0)
        lag == 0 || error("filter_initial_state: $name($lag): only period 0 values (lag 0) are supported yet")
        push!(states, (symboltable[name].orderintype, String(s["value"])))
    end
    append!(context.work.filter_initial_state, states)
    return nothing
end

"""
    smoother_initial_state(context)

The prediction of the state for period 1 that the `filter_initial_state` block gives, in
deviations from the steady state (DsgeSmoother.m: `a_initial` set by
set_Kalman_smoother_starting_values, then `T*a_initial`), or `nothing` without the block. As in
MATLAB, only the values of the state variables matter.
"""
function smoother_initial_state(context::Context)
    isempty(context.work.filter_initial_state) && return nothing
    model = context.models[1]
    results = context.results.model_results[1]
    ys = results.trends.endogenous_steady_state
    n = model.endogenous_nbr
    x0 = zeros(n)
    for (i, expr) in context.work.filter_initial_state
        i in model.i_bkwrd_b || continue
        x0[i] = Float64(dynare_parse_eval(expr, context)) - ys[i]
    end
    T = zeros(n, n)
    T[:, model.i_bkwrd_b] .= results.linearrationalexpectations.g1_1
    return T * x0
end

"""
    smoother_filter_moments(context, observations, varobs, s, a_initial, nk; covariance, decomposition, kalman_algo)

The filter variances and the decomposition of the filtered variables by shock that
`filter_covariance` and `filter_decomposition` ask for, from the state space of
[`dsge_smoother`](@ref) and its filtered states `s`. Ported from
matlab/kalman/missing_DiffuseKalmanSmootherH1_Z.m (Dynare 7.2, non-diffuse filter): `P`
(variable × variable × (nobs + 1), Var(y_t | data up to t - 1)), `PK` (step × variable × variable ×
(nobs + nk); `PK[k, :, :, t + k]` the variance of the k-step ahead forecast made in t) and
`decomp` (step × variable × shock × (nobs + nk)). With `kalman_algo` 2 or 4 (the univariate smoother) and a
forecast error variance that is not positive definite, those of [`run_univariate_smoother`](@ref).
"""
function smoother_filter_moments(context::Context, observations, varobs, s, a_initial, nk::Int;
                                 covariance::Bool, decomposition::Bool,
                                 kalman_algo::Int = context.work.likelihood.kalman_algo)
    model = context.models[1]
    symboltable = context.symboltable
    results = context.results.model_results[1]
    LRE_results = results.linearrationalexpectations
    ns = model.endogenous_nbr
    np = model.exogenous_nbr
    Y = Matrix{Union{Missing, Float64}}(observations)
    detrend_data!(Y, context, varobs, dim = 1)
    ny, nobs = size(Y)
    obs_ids = [symboltable[String(v)].orderintype for v in varobs]
    Z = zeros(ny, ns)
    for i in 1:ny
        Z[i, obs_ids[i]] = 1.0
    end
    H = Matrix{Float64}(context.work.Sigma_m)
    T = zeros(ns, ns)
    T[:, model.i_bkwrd_b] .= LRE_results.g1_1
    R = Matrix{Float64}(LRE_results.g1_2)
    Q0 = Matrix{Float64}(model.Sigma_e)
    # heteroskedastic_filter: the covariance matrix of the shocks of each period; that of period t + 1 in every step of
    # the forecasts made in t, and that of the period after the sample in the decomposition, as MATLAB
    Qvec = heteroskedastic_covariances(context, Q0, nobs)
    Q = Qvec === nothing ? Q0 : Qvec
    periods = Qvec !== nothing
    QQ = R * shock_covariance(Q, 1) * transpose(R)
    QRt = shock_covariance(Q, 1) * transpose(R)
    likelihood_options = context.work.likelihood
    P0 = likelihood_options.lik_init == 1 ? Matrix{Float64}(LRE_results.endogenous_variance) :
         likelihood_options.lik_init in (4, 5) ? smoother_initial_variance(context, T, R, Q0, Z, H) :
         likelihood_options.harvey_scale_factor * Matrix{Float64}(I, ns, ns)
    ys = results.trends.endogenous_steady_state
    # the predicted states a_t = E(y_t | data up to t - 1), deviations from the steady state
    a = zeros(ns, nobs + 1)
    a_initial === nothing || (a[:, 1] .= a_initial)
    for t in 1:nobs
        a[:, t + 1] .= view(s.filtered_variables, t, :) .- ys
    end
    data_index = [findall(!ismissing, view(Y, :, t)) for t in 1:nobs]
    P = zeros(ns, ns, nobs + 1)
    P[:, :, 1] .= P0
    PK = covariance ? zeros(nk, ns, ns, nobs + nk) : nothing
    iF = Vector{Matrix{Float64}}(undef, nobs)
    for t in 1:nobs
        Pt = P[:, :, t]
        Pt = tril(Pt) + transpose(tril(Pt, -1))      # make sure P is symmetric
        P[:, :, t] .= Pt
        di = data_index[t]
        periods && (QQ = R * shock_covariance(Q, t + 1) * transpose(R))
        if isempty(di)
            iF[t] = zeros(0, 0)
            P[:, :, t + 1] .= T * Pt * transpose(T) .+ QQ
        else
            ZZ = Z[di, :]
            F = ZZ * Pt * transpose(ZZ) + H[di, di]
            if kalman_algo in (2, 4) && !isposdef(Symmetric(F))
                m = run_univariate_smoother(Y, Z, H, T, R, Q, a[:, 1], zeros(ns, ns), P0, likelihood_options.kalman_tol,
                                            likelihood_options.diffuse_kalman_tol; nk = nk, filter_covariance = covariance,
                                            decomposition = decomposition)
                return (P = m.P1, PK = m.PK, decomp = m.decomp)
            end
            sig = sqrt.(diag(F))
            S = sig * transpose(sig)
            iF[t] = inv(F ./ S) ./ S
            PZI = Pt * transpose(ZZ) * iF[t]
            K = T * PZI
            L = T - K * ZZ
            P[:, :, t + 1] .= T * Pt * transpose(L) .+ QQ
        end
        if covariance
            Pf = P[:, :, t + 1]
            for j in 1:nk
                j > 1 && (Pf = T * Pf * transpose(T) + QQ)
                PK[j, :, :, t + j] .= Pf
            end
        end
    end
    decomp = nothing
    if decomposition
        decomp = zeros(nk, ns, np, nobs + nk)
        ZRQinv = inv(Z * QQ * transpose(Z))
        for t in 1:nobs
            di = data_index[t]
            isempty(di) && continue
            ZZ = Z[di, :]
            v = Float64.(Y[di, t]) - ZZ * a[:, t]
            periods && (QRt = shock_covariance(Q, t) * transpose(R))
            eta_tm1t = QRt * transpose(ZZ) * iF[t] * v
            AAA = P[:, :, t] * transpose(ZZ) * ZRQinv[di, di] * ((ZZ * R) .* transpose(eta_tm1t))
            decomp[1, :, :, t + 1] .= AAA
            for h in 2:nk
                AAA = T * AAA
                decomp[h, :, :, t + h] .= AAA
            end
        end
    end
    return (P = P, PK = PK, decomp = decomp)
end

"""
    evaluate_smoother!(context, observations, varobs, opts; command, parameter_set,
                       first_obs = 1, store = true)

The smoother of MATLAB's evaluate_smoother.m (Dynare 7.2) on `observations` (observed variable ×
period) at the parameters of `parameter_set`:

- with OccBin constraints (MATLAB: `options_.occbin.smoother.status`, set by an
  `occbin_constraints` block whether or not `occbin_setup` is called), the OccBin smoother: the
  piecewise Kalman smoother ([`occbin_dsge_smoother`](@ref)) or, with
  `occbin_setup(smoother_inversion_filter)`, the inversion filter ([`occbin_ivf_smoother`](@ref));
- otherwise the Kalman smoother of the estimation command ([`dsge_smoother`](@ref),
  [`dsge_smoother_redux`](@ref) with `smoother_redux`), started from the `filter_initial_state`
  block if there is one.

The initial variance of the state is that of `context.work.likelihood.lik_init` (MATLAB's `options_.lik_init`, which the
estimation command leaves behind): 1, 2, 4 and 5 without OccBin, 1 to 5 with it. With `store = true`, the option
`smoothed_state_uncertainty` of the last estimation command holds too.

As in MATLAB the parameters of `context` are not changed (those of `parameter_set` are used for
the smoother only). With `store = true` (calib_smoother) the results are stored as the
estimation smoother stores them (`results.estimation.smoother`, `results.smoother`, and the
OccBin smoother's `results.occbin.smoother`), with `results.estimation.calib_smoother` and
`results.filter`; the shock decompositions use the returned values only (MATLAB's `oo_local`).
Returns `(s, info, dr)`: the [`SmootherResults`](@ref) (`nothing` when the OccBin smoother
failed: MATLAB then stores nothing), the [`CalibSmootherInfo`](@ref) and the first-order
decision rule at the smoother's parameters (`ys`, `ghx` (rows: all endogenous variables in
declaration order; columns: the state variables `states`), `ghu`).
"""
function evaluate_smoother!(context::Context, observations::AbstractMatrix, varobs, opts::SmootherCommandOptions;
                            command::AbstractString, parameter_set::AbstractString, first_obs::Int = 1,
                            store::Bool = true)
    # MATLAB's DsgeSmoother and store_smoother_results then work in logs, with the mean of the
    # data as the constant of the observed variables; this state space is in levels
    (context.work.likelihood.loglinear || context.work.likelihood.prefilter == 1) &&
        error("$command: after an estimation with loglinear or prefilter = 1 is not supported yet")
    model = context.models[1]
    results = context.results.model_results[1]
    work = context.work
    nobs = size(observations, 2)
    # dynare_estimation_init.m: the variances of the shocks in each period of this sample
    prepare_heteroskedastic_filter!(context, first_obs, nobs)
    occbin = !isempty(work.occbin.constraints)
    inversion_filter = occbin && work.occbin.smoother.inversion_filter
    # dynare_estimation_init.m: filtered_vars and filter_step_ahead imply each other
    steps = isempty(opts.filter_step_ahead) ? (opts.filtered_vars ? [1] : Int[]) : copy(opts.filter_step_ahead)
    if inversion_filter && !isempty(steps)
        println("dynare_estimation_init: the inversion filter does not support filter_step_ahead and filtered_variables. Disabling the option.")
        empty!(steps)
    end
    filtered_vars = !isempty(steps)
    nk = isempty(steps) ? 1 : maximum(steps)
    if occbin
        (opts.filter_covariance || opts.filter_decomposition) &&
            error("$command: filter_covariance and filter_decomposition are not supported yet with OccBin")
        isempty(work.filter_initial_state) ||
            error("$command: the filter_initial_state block is not supported yet with OccBin")
    end
    opts.smoother_redux && (opts.filter_covariance || opts.filter_decomposition) &&
        error("$command: filter_covariance and filter_decomposition are not supported yet with smoother_redux")
    opts.smoother_redux && !isempty(work.filter_initial_state) &&
        error("$command: the filter_initial_state block is not supported yet with smoother_redux")
    opts.filter_decomposition && isempty(steps) &&
        error("$command: filter_decomposition needs filter_step_ahead (or filtered_vars)")
    # MATLAB changes the parameters only inside the smoother (DsgeSmoother.m's local M_)
    saved_params = copy(work.params)
    saved_Sigma_e = copy(model.Sigma_e)
    saved_Sigma_m = copy(work.Sigma_m)
    θ = smoother_parameter_values(context, parameter_set, command)
    θ === nothing || set_estimated_parameters!(context, θ)
    # MATLAB's options_.kalman_algo: that of a previous estimation if the option is not given
    kalman_algo = opts.kalman_algo == 0 ? work.likelihood.kalman_algo : opts.kalman_algo
    # dynare_estimation_init.m: kalman_algo 3 and 4 replace lik_init 4 and 5 by 3 (calib_smoother! has done it)
    work.likelihood.lik_init in (4, 5) && opts.kalman_algo in (3, 4) &&
        error("$command: kalman_algo = $(opts.kalman_algo) (the diffuse filter) after an estimation with lik_init = $(work.likelihood.lik_init) is not supported yet")
    # options_.smoothed_state_uncertainty, no option of calib_smoother: that of the last estimation command
    state_uncertainty = store && get(context.workspaces, :smoothed_state_uncertainty, false)::Bool
    s = nothing
    occbin_results = nothing
    P = PK = decomp = nothing
    dr = nothing
    try
        if occbin
            if inversion_filter
                s, occbin_results = occbin_ivf_smoother(θ === nothing ? current_estimated_parameter_values(context) : θ,
                                                        context, observations, varobs)
            else
                # kalman_algo 2: the univariate linear smoother (the OccBin smoother is always univariate)
                s, occbin_results = occbin_dsge_smoother(context, observations, varobs; filter_step_ahead = steps,
                                                         state_uncertainty = state_uncertainty,
                                                         options = work.occbin.smoother, redux = opts.smoother_redux,
                                                         kalman_algo = kalman_algo)
            end
            if s === nothing
                println(inversion_filter ? "\nIVF: smoother did not succeed. No results will be written to oo_." :
                        "\nOccBin: smoother did not succeed (error $(occbin_results.error_flag)). No results will be written.")
            end
        else
            (context.modfileinfo.has_trends || !isempty(observation_trend_coeffs(context))) &&
                error("$command: models with deterministic trends are not supported yet")
            smoother_solve!(context)
            LRE_results = results.linearrationalexpectations
            work.likelihood.lik_init in (1, 2, 4, 5) ||
                error("$command: lik_init = $(work.likelihood.lik_init) is not supported yet")
            # (the unconditional variance, hence stationary_variables, is computed with lik_init = 1 only)
            work.likelihood.lik_init != 1 || count(LRE_results.stationary_variables) == model.endogenous_nbr ||
                error("$command: models with unit roots (diffuse filter) are not supported yet")
            if opts.prefilter == 1
                # dynare_estimation_init.m
                ys = results.trends.endogenous_steady_state
                obs_ids = [context.symboltable[String(v)].orderintype for v in varobs]
                all(abs.(ys[obs_ids]) .< 1e-9) ||
                    error("$command: The option \"prefilter\" is inconsistent with the non-zero mean measurement equations in the model.")
                error("$command: prefilter = 1 (demeaned data) is not supported yet")
            end
            a_initial = smoother_initial_state(context)
            s = if opts.smoother_redux
                dsge_smoother_redux(context, observations, varobs; filter_step_ahead = steps, kalman_algo = kalman_algo,
                                    state_uncertainty = state_uncertainty)
            else
                dsge_smoother(context, observations, varobs; filter_step_ahead = steps, a_initial = a_initial,
                              kalman_algo = kalman_algo, state_uncertainty = state_uncertainty)
            end
            if opts.filter_covariance || opts.filter_decomposition
                m = smoother_filter_moments(context, observations, varobs, s, a_initial, nk;
                                            covariance = opts.filter_covariance,
                                            decomposition = opts.filter_decomposition, kalman_algo = kalman_algo)
                P = opts.filter_covariance ? m.P : nothing
                PK = (opts.filter_covariance && !isempty(steps)) ? m.PK[steps, :, :, :] : nothing
                decomp = opts.filter_decomposition ? m.decomp[steps, :, :, :] : nothing
            end
        end
        # the first-order decision rule at the smoother's parameters (MATLAB's oo_local.dr), for
        # the shock decompositions: y_t - ys = ghx (y_{t-1} - ys)[states] + ghu e_t
        LRE_results = results.linearrationalexpectations
        dr = (ys = copy(results.trends.endogenous_steady_state), ghx = Matrix{Float64}(LRE_results.g1_1),
              ghu = Matrix{Float64}(LRE_results.g1_2), states = copy(model.i_bkwrd_b))
    catch e
        # occbin_check_unit_roots
        (occbin && e isa UnstableSystemException && work.likelihood.lik_init == 1 &&
         any(x -> 1 - 1e-6 <= abs(x) < 1 + 1e-6, results.linearrationalexpectations.eigenvalues)) || rethrow()
        error("$command: the model has unit roots: the diffuse filter is needed (calib_smoother(diffuse_filter); MATLAB Dynare stops too)")
    finally
        # back to the parameters of the context (the inversion filter sets them, also for
        # `calibration`), and their solution
        work.params .= saved_params
        model.Sigma_e .= saved_Sigma_e
        work.Sigma_m .= saved_Sigma_m
        (θ !== nothing || inversion_filter) && smoother_solve!(context)
    end
    # +occbin/DSGE_smoother.m: the OccBin smoother's plots, whatever nograph (also in the shock
    # decompositions, which call evaluate_smoother.m), with MATLAB's options_ as earlier commands left them
    if occbin && !inversion_filter
        p = persistent_graph_options(context)
        occbin_smoother_plots!(context, command, occbin_results, s, nobs; nodisplay = p.nodisplay,
                               graph_format = p.graph_format)
    end
    ys = copy(dr.ys)
    n = model.endogenous_nbr
    info = CalibSmootherInfo(String(parameter_set), first_obs, nobs, filtered_vars, steps, opts.kalman_algo,
                             opts.smoother_redux, occbin, inversion_filter, ys, zeros(n), copy(ys),
                             P, PK, decomp)
    if store
        occbin && (results.occbin.smoother = occbin_results)
        if s !== nothing
            store_smoother_results!(context, s)
            results.estimation.calib_smoother = info
            # the one-step ahead predictions a_1, ..., a_{nobs + 1} (levels), as calibsmoother!
            # stored them before
            periods = row_labels(work.data)
            if size(s.filtered_variables, 1) == nobs && length(periods) == nobs
                a1 = transpose(ys)
                if !occbin
                    a_initial = smoother_initial_state(context)
                    a_initial === nothing || (a1 = transpose(a_initial .+ ys))
                end
                lastperiod = periods[end]
                periods1 = vcat(periods, lastperiod isa Dates.UTInstant ?
                                         typeof(lastperiod)(lastperiod.periods.value + 1) : lastperiod + 1)
                results.filter = AxisArrayTable(vcat(a1, s.filtered_variables), periods1,
                                                Symbol.(s.endogenous_names))
            end
        end
    end
    return s, info, dr
end

"""
    calib_smoother!(context, field)

Handles `calib_smoother` (MATLAB: `evaluate_smoother('calibration', ...)`, matlab/kalman/
evaluate_smoother.m, Dynare 7.2): the Kalman smoother at the calibrated parameters (or those of
`parameter_set`) on the data of `datafile`, `first_obs`, `nobs`. Results as the estimation
smoother stores them: `context.results.model_results[1].estimation.smoother` (smoothed, updated
and filtered variables, k-step ahead forecasts, smoothed shocks dated as MATLAB: the shock of
period t moves the state from t - 1 to t), `results.smoother` (smoothed variables and shocks),
`results.estimation.calib_smoother` ([`CalibSmootherInfo`](@ref)), and with OccBin constraints
`results.occbin.smoother`. Options: `datafile`, `first_obs`, `nobs`, `parameter_set` (default
`calibration`), `filtered_vars`, `filter_step_ahead`, `filter_covariance`,
`filter_decomposition`, `smoother_redux`, `kalman_algo` (0 to 4), `prefilter = 0`, `heteroskedastic_filter`
([`heteroskedastic_shocks!`](@ref)), `diffuse_filter` (with OccBin
constraints as MATLAB, [`occbin_calib_smoother_diffuse!`](@ref); without them, with unit roots or trends, only
`datafile`, `first_obs`, `nobs` and `kalman_algo = 3` beside it); the other
options of the manual raise an error. `lik_init`, which the command doesn't have, is that of the last `estimation`
command. The variable list is checked, and all variables are stored. The
graphs of MATLAB's plot_classical_smoother_results.m (smoothed shocks, observed variables and their smoothed
values; [`plot_calib_smoother_results!`](@ref)), unless an earlier command set `nograph`.
"""
function calib_smoother!(context::Context, field::Dict{String, Any})
    opts = SmootherCommandOptions()
    diffuse_filter = false
    for (k, v) in get(field, "options", Dict{String, Any}())
        if k == "diffuse_filter"
            # lik_init = 3: the diffuse filter of the trend and unit-root path (trend_calibsmoother!), or of the
            # OccBin smoothers (occbin_calib_smoother_diffuse!)
            diffuse_filter = v == true
            continue
        end
        smoother_command_option!(opts, k, v, "calib_smoother") ||
            error("calib_smoother: option $k is not supported yet")
    end
    smoother_check_variables(context, get(field, "symbol_list", String[]), "calib_smoother")
    parameter_set = isempty(opts.parameter_set) ? "calibration" : opts.parameter_set
    data = smoother_dataset(context, opts, "calib_smoother")
    varobs = context.work.observed_variables
    isempty(context.work.occbin.constraints) || occbin_calib_smoother_diffuse!(context, diffuse_filter, opts.kalman_algo)
    isempty(context.work.occbin.constraints) &&
        (diffuse_filter = calib_smoother_diffuse!(context, diffuse_filter, opts.kalman_algo))
    # the sample of the smoother becomes the data of the context (and persists for later
    # commands, as MATLAB's options_)
    context.work.data = AxisArrayTable(Matrix(transpose(data.Y)), data.periods, Symbol.(varobs))
    isempty(data.datafile) || (context.work.datafile = data.datafile)
    if isempty(context.work.occbin.constraints) && (diffuse_filter || smoother_trends_or_unit_roots(context))
        # deterministic trends, unit roots or diffuse_filter: MATLAB's diffuse filter initialisation
        # (compute_Pinf_Pstar) and KalmanFilterTools' diffuse smoother (test/parity/trend_models),
        # without the other options. Unlike MATLAB, unit roots don't need the diffuse_filter option
        # (MATLAB stops with a Blanchard-Kahn error without it).
        (parameter_set != "calibration" || opts.filtered_vars || !isempty(opts.filter_step_ahead) ||
         opts.filter_covariance || opts.filter_decomposition || opts.smoother_redux || !(opts.kalman_algo in (0, 3)) ||
         opts.prefilter != 0) &&
            error("calib_smoother: with deterministic trends, unit roots or diffuse_filter, only the datafile, first_obs, nobs and kalman_algo = 3 options are supported yet")
        # after an estimation, the solution at its parameters (without one, that of stoch_simul)
        (context.work.likelihood.lik_init == 3 || isempty(context.results.model_results[1].trends.endogenous_steady_state)) &&
            smoother_solve!(context)
        prepare_heteroskedastic_filter!(context, data.first_obs, data.nobs)
        trend_calibsmoother!(context, data.Y; first_obs = data.first_obs)
        return nothing
    end
    s, _, _ = evaluate_smoother!(context, data.Y, varobs, opts; command = "calib_smoother", parameter_set = parameter_set,
                                 first_obs = data.first_obs, store = true)
    # evaluate_smoother.m: plot_classical_smoother_results.m, unless the OccBin smoother failed
    # (posterior_graphs2.jl)
    delete!(context.workspaces, :smoother_graphs)
    plot_calib_smoother_results!(context, data.Y; smoother = s !== nothing)
    return nothing
end

"""
    calib_smoother_diffuse!(context, diffuse_filter, kalman_algo) -> diffuse_filter

`calib_smoother` without OccBin constraints after an estimation with `lik_init` 4 or 5: whether the diffuse filter runs.
`diffuse_filter` and `kalman_algo` 3 and 4 replace `lik_init` 4 and 5 by 3, also for the commands that follow (MATLAB's
`options_`); so `lik_init = 3` left by such a command does. An error with deterministic or observation trends and `lik_init` 4
or 5, which MATLAB's smoother takes and Dynare.jl doesn't. Ported from matlab/estimation/dynare_estimation_init.m (lines
151-158), called by matlab/kalman/evaluate_smoother.m (Dynare 7.2).
"""
function calib_smoother_diffuse!(context::Context, diffuse_filter::Bool, kalman_algo::Int)
    lik_init = context.work.likelihood.lik_init
    lik_init == 3 && return true
    lik_init in (4, 5) || return diffuse_filter
    if diffuse_filter || kalman_algo in (3, 4)
        occbin_calib_smoother_diffuse!(context, diffuse_filter, kalman_algo)
        return true
    end
    (context.modfileinfo.has_trends || !isempty(observation_trend_coeffs(context))) &&
        error("calib_smoother: models with trends after an estimation with lik_init = $lik_init are not supported yet (use diffuse_filter)")
    return false
end

"""
    occbin_calib_smoother_diffuse!(context, diffuse_filter, kalman_algo)

`calib_smoother` with OccBin constraints: `diffuse_filter` and `kalman_algo` 3 and 4 set `lik_init = 3` (an error after an
estimation with `lik_init = 2`), which persists for the commands that follow, as MATLAB's `options_`. Any other
`kalman_algo` is allowed with it: the check of the estimation is in dsge_likelihood.m, and DsgeSmoother.m takes every
`kalman_algo` but 4 as 3. The inversion filter only uses `qz_criterium`, which `lik_init` sets. Ported from
matlab/estimation/dynare_estimation_init.m (lines 151-158), called by matlab/kalman/evaluate_smoother.m (Dynare 7.2).
"""
function occbin_calib_smoother_diffuse!(context::Context, diffuse_filter::Bool, kalman_algo::Int)
    o = context.work.likelihood
    diffuse_filter || kalman_algo in (3, 4) || return nothing
    o.lik_init == 2 && error("options diffuse_filter, lik_init and/or kalman_algo have contradictory settings")
    algo = kalman_algo == 0 ? o.kalman_algo : kalman_algo
    names = fieldnames(LikelihoodOptions)
    changed = (lik_init = 3, diffuse_filter = true, kalman_algo = algo == 4 ? 4 : 3)
    context.work.likelihood = LikelihoodOptions(; NamedTuple{names}(Tuple(get(changed, n, getfield(o, n)) for n in names))...)
    return nothing
end

# models that the smoother of calib_smoother (and of the estimation) doesn't handle yet: deterministic
# trends, or unit roots (as found by the previous stoch_simul) with the default initial variance
smoother_trends_or_unit_roots(context::Context) =
    context.modfileinfo.has_trends || !isempty(observation_trend_coeffs(context)) ||
    (context.modfileinfo.has_stoch_simul && context.work.likelihood.lik_init == 1 &&
     count(context.results.model_results[1].linearrationalexpectations.stationary_variables) !=
     context.models[1].endogenous_nbr)

function smoother_check_variables(context::Context, symbol_list, command::AbstractString)
    for v in symbol_list
        (haskey(context.symboltable, String(v)) && is_endogenous(String(v), context.symboltable)) ||
            error("$command: $v is not an endogenous variable")
    end
    return nothing
end

"""
    calibsmoother!(; context = context, datafile = "", data = AxisArrayTable(...),
                   first_obs = Undated(typemin(Int)), last_obs = Undated(typemin(Int)), nobs = 0)

Computes the smoothed values of the variables and shocks of a calibrated model (the keyword
interface of the `calib_smoother` command; the data are selected as by `data!`: `first_obs` and
`last_obs` are periods of the data).

# Keyword arguments
- `datafile::String`: file with the observations for the smoother
- `data::AxisArrayTable`: AxisArrayTable containing observed variables (can't be used at the same time as `datafile`)
- `first_obs::PeriodSinceEpoch`: first period used by smoother
                                 (default: first observation in the dataset)
- `last_obs::PeriodSinceEpoch`: last period used by smoother
                                (default: last observation in the dataset)
- `nobs::Int`: number of observations (default: entire dataset)

For stationary models without deterministic trends this is the smoother of `calib_smoother`
([`evaluate_smoother!`](@ref), MATLAB Dynare 7.2's results). Smoothed shocks are dated as in
MATLAB: the shock of period t moves the state from t - 1 to t (before 2026-12-20 they were dated
one period earlier, as in Durbin and Koopman). Models with deterministic trends or unit roots use
the diffuse Kalman smoother of KalmanFilterTools (not compared with MATLAB).
"""
function calibsmoother!(; context = context,
                        datafile = "",
                        data::AxisArrayTable = AxisArrayTable(Matrix{Float64}(undef, 0, 0), Undated[], Symbol[]),
                        first_obs::PeriodsSinceEpoch = Undated(typemin(Int)),
                        last_obs::PeriodsSinceEpoch = Undated(typemin(Int)),
                        nobs::Int = 0
                        )
    varobs = context.work.observed_variables
    observations = get_transposed_data!(context, datafile, data, varobs, first_obs, last_obs, nobs)
    if !context.modfileinfo.has_trends && isempty(observation_trend_coeffs(context)) &&
       isempty(context.work.occbin.constraints)
        smoother_solve!(context)
        if count(context.results.model_results[1].linearrationalexpectations.stationary_variables) ==
           context.models[1].endogenous_nbr
            evaluate_smoother!(context, observations, varobs, SmootherCommandOptions();
                               command = "calibsmoother!", parameter_set = "calibration", store = true)
            return nothing
        end
    elseif !isempty(context.work.occbin.constraints)
        evaluate_smoother!(context, observations, varobs, SmootherCommandOptions();
                           command = "calibsmoother!", parameter_set = "calibration", store = true)
        return nothing
    end
    trend_calibsmoother!(context, observations)
    return nothing
end
