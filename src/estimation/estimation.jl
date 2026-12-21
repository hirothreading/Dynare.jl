include("smc.jl")

using AdvancedMH
using AbstractMCMC
using Distributions
using FillArrays
using FiniteDiff: finite_difference_gradient, finite_difference_hessian
using .Iterators
using KernelDensity
using LogDensityProblems
using MCMCChains
using MCMCDiagnosticTools
using Metaheuristics
using Optim
using Plots
using PolynomialMatrixEquations: UndeterminateSystemException, UnstableSystemException
using Random
using Serialization
using StatsPlots
using TransformVariables
using TransformedLogDensities

import LogDensityProblems: dimension, logdensity, logdensity_and_gradient, capabilities

include("data.jl")
include("priors.jl")
include("newrat.jl")
include("csminwel.jl")
include("mcmc.jl")
include("hessian.jl")
include("mode_file.jl")
include("smoother.jl")
include("posterior_smoother.jl")
include("mode_check.jl")

"""
    EstimationOptions

The options of the `estimation` command that Dynare.jl supports, with MATLAB Dynare 7.2's
defaults. `translate_estimation_options` builds them from the preprocessor's JSON and raises an
error for any other option.
"""
Base.@kwdef struct EstimationOptions
    data::AxisArrayTable = AxisArrayTable(AxisArrayTables.AxisArray(Matrix{Float64}(undef, 0, 0), PeriodsSinceEpoch[], Symbol[]))
    datafile::String = ""
    display::Bool = true
    first_obs::PeriodsSinceEpoch = Undated(typemin(Int))
    last_obs::PeriodsSinceEpoch = Undated(typemin(Int))
    # MCMC options, with MATLAB Dynare 7.2's defaults
    mcmc_chains::Int = 2              # mh_nblocks
    mcmc_conf_sig::Float64 = 0.9      # mh_conf_sig
    mcmc_drop::Float64 = 0.5          # mh_drop
    mcmc_init_scale::Float64 = 2.0    # mh_init_scale_factor
    mcmc_jscale::Float64 = NaN        # mh_jscale; NaN: 2.38/sqrt(number of estimated parameters)
    mcmc_jumping_covariance::String = "hessian"   # mcmc_jumping_covariance
    mcmc_replic::Int = 20000          # mh_replic
    mode_compute::Int = 5      # as MATLAB Dynare: 5 = newrat, 0 = no mode search
    mode_file::String = ""     # a MATLAB _mode.mat file or a Dynare.jl saved context (.jls)
    nobs::Int = 0
    nograph::Bool = false      # no graphs (prior and posterior densities, MCMC traces)
    plot_priors::Bool = true
    smoother::Bool = false
    filter_step_ahead::Vector{Int} = Int[]
    smoothed_state_uncertainty::Bool = false
    presample::Int = 0                # observations filtered but left out of the likelihood
    lik_init::Int = 1                 # 1: unconditional variance, 2: Harvey_scale_factor * I
    prefilter::Int = 0                # 1: demeaned data (the mean of each observed variable is removed)
    optim::String = ""                # optim = (...) as the preprocessor writes it (JSON optim_opt)
    nodisplay::Bool = false           # no graphs shown (Dynare.jl shows none in estimation)
    smoother_redux::Bool = false      # the smoother on the restricted state vector
    forecast::Int = 0                 # forecast horizon after the smoother (forecast option)
    conf_sig::Float64 = 0.9           # probability of the forecast bands (conf_sig option)
    loglinear::Bool = false           # log-linear approximation (the model and the data in logs)
    logdata::Bool = false             # with loglinear: the data are already in logs
    filtered_vars::Bool = false       # filtered variables (implies filter_step_ahead = [1])
    filter_covariance::Bool = false   # variances of the filter (oo_.Smoother.Variance, ...)
    filter_decomposition::Bool = false # decomposition of the k-step ahead filtered variables by shock
    mode_check::Bool = false          # the posterior around the mode, parameter by parameter
    mode_check_neighbourhood_size::Float64 = 0.5
    mode_check_symmetric_plots::Bool = true
    mode_check_number_of_points::Int = 20
end

# The options of the estimation command that Dynare.jl supports: the preprocessor's JSON name and
# the EstimationOptions field (nothing: accepted, no field). `nodiagnostic` changes nothing:
# Dynare.jl computes no MCMC convergence diagnostics.
const ESTIMATION_OPTIONS = Dict(
    "datafile" => :datafile,
    "first_obs" => :first_obs,
    "nobs" => :nobs,
    "plot_priors" => :plot_priors,
    "nograph" => :nograph,
    "nodiagnostic" => nothing,
    "order" => nothing,                  # 1 only, checked below
    "mode_compute" => :mode_compute,
    "mode_file" => :mode_file,
    "mh_replic" => :mcmc_replic,
    "mh_nblck" => :mcmc_chains,
    "mh_jscale" => :mcmc_jscale,
    "mh_drop" => :mcmc_drop,
    "mh_conf_sig" => :mcmc_conf_sig,
    "mh_init_scale_factor" => :mcmc_init_scale,
    "MCMC_jumping_covariance" => :mcmc_jumping_covariance,
    "smoother" => :smoother,
    "filter_step_ahead" => :filter_step_ahead,
    "smoothed_state_uncertainty" => :smoothed_state_uncertainty,
    "presample" => :presample,
    "lik_init" => :lik_init,
    "prefilter" => :prefilter,
    "optim_opt" => :optim,
    "nodisplay" => :nodisplay,
    "smoother_redux" => :smoother_redux,
    "forecast" => :forecast,
    "forecasts.conf_sig" => :conf_sig,
    "loglinear" => :loglinear,
    "logdata" => :logdata,
    "filtered_vars" => :filtered_vars,
    "filter_covariance" => :filter_covariance,
    "filter_decomposition" => :filter_decomposition,
    "mode_check.status" => :mode_check,
    "mode_check.neighbourhood_size" => :mode_check_neighbourhood_size,
    "mode_check.symmetric_plots" => :mode_check_symmetric_plots,
    "mode_check.number_of_points" => :mode_check_number_of_points,
    # consider_all_endogenous: the smoother covers all endogenous variables in any case
    "endo_vars_for_moment_computations_in_estimation" => nothing,
)

# the option names of the manual for the preprocessor's JSON names that differ
const ESTIMATION_OPTION_NAMES = Dict(
    "mh_nblck" => "mh_nblocks",
    "MCMC_jumping_covariance" => "mcmc_jumping_covariance",
    "mode_check.status" => "mode_check",
    "mode_check.neighbourhood_size" => "mode_check_neighbourhood_size",
    "mode_check.symmetric_plots" => "mode_check_symmetric_plots",
    "mode_check.number_of_points" => "mode_check_number_of_points",
    "no_graph.posterior" => "posterior_nograph",
    "forecasts.conf_sig" => "conf_sig",
    "optim_opt" => "optim",
    "TeX" => "tex",
    "hessian.use_penalized_objective" => "use_penalized_objective_for_hessian",
    "lyapunov_db" => "lyapunov = doubling",
    "lyapunov_fp" => "lyapunov = fixed_point",
    "lyapunov_srs" => "lyapunov = square_root_solver",
    "posterior_sampler_options.posterior_sampling_method" => "posterior_sampling_method",
    "posterior_sampler_options.sampling_opt" => "posterior_sampler_options",
    "endo_vars_for_moment_computations_in_estimation" => "consider_all_endogenous",
)

"""
    translate_estimation_options(options)

The `estimation` options of the preprocessor's JSON as keyword arguments of
[`EstimationOptions`](@ref). Raises an error for an option Dynare.jl doesn't support, so that
none is silently ignored.
"""
function translate_estimation_options(options)
    new_options = Dict{String, Any}()
    for (k, v) in options
        if k == "mh_init_scale"
            error("estimation: the mh_init_scale option is deprecated in Dynare 7.2 and not supported; use mh_init_scale_factor")
        end
        if !haskey(ESTIMATION_OPTIONS, k)
            error("estimation: option $(get(ESTIMATION_OPTION_NAMES, k, k)) is not supported yet")
        end
        if k in ("first_obs", "nobs")
            # a range ([INTEGER1:INTEGER2]) asks for recursive estimation
            v isa AbstractVector && length(v) > 1 &&
                error("estimation: $k = [$(first(v)):$(last(v))] (recursive estimation) is not supported yet")
            v = v isa AbstractVector ? only(v) : v
        elseif k == "order"
            v == 1 || error("estimation: order = $v is not supported yet (only order = 1)")
        elseif k == "mode_compute"
            v isa Integer || error("estimation: mode_compute = $v (a user-defined optimizer) is not supported yet")
        elseif k == "plot_priors"
            v = v != 0
        elseif k == "filter_step_ahead"
            v = collect(Int, v isa AbstractVector ? v : [v])
        elseif k == "lik_init"
            v in (1, 2) ||
                error("estimation: lik_init = $v is not supported yet (only 1, the unconditional variance, and 2, Harvey_scale_factor * I)")
        elseif k == "prefilter"
            v in (0, 1) || error("estimation: prefilter must be 0 or 1")
        elseif k in ("loglinear", "logdata", "filtered_vars", "filter_covariance", "filter_decomposition", "mode_check.status")
            v = v != false && v != 0
        elseif k == "mode_check.symmetric_plots"
            v = v != 0
        elseif k == "mode_check.number_of_points"
            (v isa Integer && v > 0) || error("estimation: mode_check_number_of_points must be a positive integer")
        elseif k == "mode_check.neighbourhood_size"
            (v isa Real && v > 0) || error("estimation: mode_check_neighbourhood_size must be positive")
        elseif k == "presample"
            (v isa Integer && v >= 0) || error("estimation: presample must be a nonnegative integer")
        elseif k == "endo_vars_for_moment_computations_in_estimation"
            v == "all_endogenous_variables" ||
                error("estimation: option $(v == "all_endogenous_and_auxiliary_variables" ? "consider_all_endogenous_and_auxiliary" : "consider_only_observed") is not supported yet")
        end
        f = ESTIMATION_OPTIONS[k]
        f === nothing || (new_options[String(f)] = v)
    end
    return new_options
end

function estimation!(context, field::Dict{String, Any})
    opt = translate_estimation_options(field["options"])
    # dynare_estimation_init.m: filtered_vars implies filter_step_ahead = 1 (and filter_step_ahead
    # implies filtered_vars)
    get(opt, "filtered_vars", false) && isempty(get(opt, "filter_step_ahead", Int[])) && (opt["filter_step_ahead"] = [1])
    ff = NamedTuple{Tuple(Symbol.(keys(opt)))}(values(opt))
    options = EstimationOptions(; ff...)
    symboltable = context.symboltable
    results = context.results.model_results[1]
    lre_results = results.linearrationalexpectations
    estimation_results = results.estimation
    varobs = context.work.observed_variables
    observations  = get_transposed_data!(context, options.datafile, options.data, varobs, options.first_obs, options.last_obs, options.nobs)
    # the data file of the estimation, for the commands that run a smoother afterwards on another
    # sample (shock_decomposition and its variants)
    isempty(options.datafile) || (context.work.datafile = options.datafile)
    isempty(context.work.filter_initial_state) ||
        error("estimation: the filter_initial_state block is not supported yet")
    nobs = size(observations, 2)
    options.presample < nobs ||
        error("estimation: presample = $(options.presample) leaves no observation for the likelihood ($nobs observations)")
    occbin = !isempty(context.work.occbin.constraints)
    if occbin && (options.presample != 0 || options.lik_init != 1)
        error("estimation: presample and lik_init = 2 are not supported yet with OccBin constraints")
    end
    estimation_check_data_options(context, options)
    # nodisplay: graphs are saved but not displayed (MATLAB's options_.nodisplay)
    options.nodisplay && (GRAPH_DISPLAY[] = false)
    # as MATLAB's options_ (used by every likelihood and smoother evaluation that follows, and seen
    # by the commands after the estimation)
    context.work.likelihood = LikelihoodOptions(presample = options.presample, lik_init = options.lik_init,
                                                loglinear = options.loglinear, prefilter = options.prefilter)
    # makedataset.m: the logarithm of the data (loglinear without logdata), then, with prefilter = 1,
    # the data less their mean (taken after the logarithm; dataset_info.descriptive.mean is the
    # constant of the observed variables in the smoother's results)
    options.loglinear && !options.logdata && log_observations!(observations)
    data_mean = options.prefilter == 1 ? demean_observations!(observations) : nothing
    estimated_parameters = context.work.estimated_parameters
    # forecast option: after the classical smoother (src/forecast.jl); per posterior draw after an
    # MCMC in MATLAB (oo_.PointForecast, oo_.MeanForecast), not ported
    forecast_var_list = String.(get(field, "symbol_list", String[]))
    options.forecast > 0 && options.mcmc_replic > 0 && !(options.mode_compute == 0 && isempty(options.mode_file)) &&
        error("estimation: the forecast option with mh_replic > 0 (forecasts per posterior draw, oo_.PointForecast and oo_.MeanForecast) is not supported yet")
    initial_parameter_values = get_initial_value_or_mean(context = context)
    options.mode_compute in (0, 4, 5) ||
        error("estimation: mode_compute = $(options.mode_compute) is not supported yet (only 0, 4 (csminwel) and 5 (newrat))")
    # the optim keys of the optimizer (dynare_minimize_objective.m); MATLAB ignores optim with
    # mode_compute = 0
    newrat_options = options.mode_compute == 5 ? newrat_options_from_optim(options.optim) : NewratOptions()
    csminwel_options = options.mode_compute == 4 ?
        csminwel_options_from_optim(options.optim, length(context.work.estimated_parameters)) : CsminwelOptions()
    mode_file_covariance = nothing
    if !isempty(options.mode_file)
        # as MATLAB's dynare_estimation_init.m: the mode file gives the mode (mode_compute = 0) or
        # the starting point of the mode search
        # in MATLAB's order of the estimated parameters, as the names are compared
        path = resolve_mode_file(options.mode_file, dirname(context.modfileinfo.modfilepath))
        perm = matlab_parameter_order(estimated_parameters)
        iperm = invperm(perm)
        names = matlab_parameter_name.(get_parameter_names(estimated_parameters))
        x, invhess = check_mode_file(initial_parameter_values[perm], names[perm], read_mode_file(path),
                                     options.mode_compute; display = options.display)
        initial_parameter_values = x[iperm]
        mode_file_covariance = invhess === nothing ? nothing : invhess[iperm, iperm]
    end
    set_estimated_parameters!(context, initial_parameter_values)
    options.prefilter == 1 && prefilter_check(context, varobs, options.loglinear)
    if options.plot_priors && !options.nograph
        plot_priors()
    end 
    if options.mode_compute == 0 && isempty(options.mode_file)
        # as MATLAB Dynare 7.2 (matlab/estimation/dynare_estimation_1.m): without a mode search or a
        # mode file, the estimation command runs the smoother at the initial values if asked, and
        # stops there (no MCMC)
        options.smoother && estimation_smoother!(context, initial_parameter_values, observations, varobs, options;
                                                 observed_constant = data_mean)
        options.smoother && options.forecast > 0 &&
            estimation_forecast!(context, options.forecast, options.conf_sig, forecast_var_list)
        options.mcmc_replic > 0 &&
            @info "estimation: no MCMC with mode_compute = 0 and no mode_file (as in MATLAB Dynare)"
        options.mode_check &&
            @info "estimation: no mode_check with mode_compute = 0 and no mode_file (as in MATLAB Dynare)"
        return nothing
    end
    mode = mode_covariance = nothing
    if options.mode_compute in (4, 5)
        if options.mode_compute == 5
            (res, mode, tstdh, mode_covariance) = posterior_mode_newrat!(context, initial_parameter_values, observations,
                                                                         varobs; options = newrat_options)
            options.display && println("newrat: $(res.message) ($(res.iterations) iterations, " *
                                       "$(res.fcount) evaluations; minus log posterior $(res.fval))")
        else
            (res, mode, tstdh, mode_covariance) = posterior_mode_csminwel!(context, initial_parameter_values, observations,
                                                                           varobs; options = csminwel_options)
            options.display && println("csminwel: $(res.message) ($(res.iterations) iterations, " *
                                       "$(res.fcount) evaluations; minus log posterior $(res.fval))")
        end
        estimation_result_table(
            get_parameter_names(estimated_parameters),
            mode,
            tstdh,
            "Posterior mode"
        )
        options.display && @printf("Log data density [Laplace approximation] is %f.\n",
                                   results.estimation.marginal_density["LaplaceApproximation"])
    end

    if options.mode_compute == 0 && mode_file_covariance !== nothing
        (mode, tstdh, mode_covariance) = posterior_mode_from_file!(context, initial_parameter_values,
                                                                    mode_file_covariance, observations, varobs)
        estimation_result_table(get_parameter_names(estimated_parameters), mode, tstdh, "Posterior mode")
        options.display && @printf("Log data density [Laplace approximation] is %f.\n",
                                   results.estimation.marginal_density["LaplaceApproximation"])
    end

    # mode_check plots (dynare_estimation_1.m: after the mode search or at the mode file's point)
    options.mode_check && mode === nothing &&
        error("estimation: mode_check needs a posterior mode: a mode search (mode_compute > 0) or a mode_file with the Hessian at the mode")
    if options.mode_check
        results.estimation.mode_check = mode_check(context, mode, observations, varobs;
                                                    neighbourhood_size = options.mode_check_neighbourhood_size,
                                                    symmetric_plots = options.mode_check_symmetric_plots,
                                                    number_of_points = options.mode_check_number_of_points,
                                                    display = options.display)
        options.nograph || plot_mode_check(results.estimation.mode_check; context = context)
    end

    if options.mcmc_replic > 0
        mh_options = MHOptions(replic = options.mcmc_replic, nblck = options.mcmc_chains,
                               jscale = options.mcmc_jscale, init_scale_factor = options.mcmc_init_scale,
                               drop = options.mcmc_drop, conf_sig = options.mcmc_conf_sig)
        proposal_covariance = mcmc_jumping_covariance(mode_covariance, estimated_parameters,
                                                      options.mcmc_jumping_covariance)
        chain = posterior_sampler!(context, observations, varobs, mode, proposal_covariance; options = mh_options)
        if options.display
            display_mh_results(context, mh_options)
        end
        output_MCMCChains(context, chain, options.display, options.display && !options.nograph)
        options.display && !options.nograph && plot_prior_posterior(chain; context = context)
        # the smoother after the MCMC (dynare_estimation_1.m: prior_posterior_statistics with
        # smoother or filter_step_ahead), at MATLAB's selection of the kept draws
        if options.smoother || !isempty(options.filter_step_ahead)
            draws = posterior_smoother_draws(results.estimation.mh_chains, mh_options)
            options.display && println("Posterior smoother: $(size(draws, 1)) draws")
            results.estimation.posterior_smoother =
                posterior_smoother(context, draws, observations, varobs; filter_step_ahead = options.filter_step_ahead,
                                   state_uncertainty = options.smoothed_state_uncertainty,
                                   conf_sig = options.mcmc_conf_sig, display = options.display)
            results.estimation.smoother = nothing
        end
    end 
    # as MATLAB (frequentist_smoother, true by default): the classical smoother at the mode, or at
    # the posterior mean after an MCMC; not after an MCMC with the smoother option (the posterior
    # smoother then ran: "Bayesian smoother requested before: nothing to do")
    θ = options.mcmc_replic > 0 ? collect(Float64, estimated_parameters.posterior_mean) : mode
    if options.mcmc_replic > 0 && options.smoother
        set_estimated_parameters!(context, θ)
    else
        estimation_smoother!(context, θ, observations, varobs, options; observed_constant = data_mean)
        options.mcmc_replic > 0 && !isempty(options.filter_step_ahead) || (results.estimation.posterior_smoother = nothing)
    end
    # dynare_estimation_1.m: the classical forecast after the smoother, without MCMC
    options.forecast > 0 && options.mcmc_replic == 0 &&
        estimation_forecast!(context, options.forecast, options.conf_sig, forecast_var_list)
    return nothing
end

"""
    estimation_check_data_options(context, options)

The combinations of `prefilter`, `loglinear`, `logdata`, `filter_covariance`,
`filter_decomposition` with other options and model features that MATLAB Dynare 7.2 rejects
(with its message) or that Dynare.jl doesn't support yet.
"""
function estimation_check_data_options(context::Context, options::EstimationOptions)
    occbin = !isempty(context.work.occbin.constraints)
    # initial_estimation_checks.m
    occbin && options.prefilter == 1 &&
        error("initial_estimation_checks:: OccBin is incompatible with the prefilter option due to the sample mean generally not corresponding to the steady state with an occasionally binding constraint.")
    occbin && options.loglinear && error("estimation: loglinear is not supported yet with OccBin constraints")
    options.logdata && !options.loglinear &&
        @info "estimation: logdata has no effect without loglinear (as in MATLAB Dynare)"
    # the trend of the measurement equation (dsge_likelihood.m, DsgeSmoother.m: trend coefficients
    # times first_obs + t - 1, demeaned with prefilter = 1, added to log(ys) with loglinear) is not
    # ported for the estimation: its likelihood and smoother would remove the trend with the index
    # starting at 1 whatever first_obs is
    trends = context.modfileinfo.has_trends ||
             (haskey(context.workspaces, :observation_trends) && !isempty(context.workspaces[:observation_trends]))
    trends && error("estimation: models with deterministic or observation trends are not supported yet")
    if options.loglinear || options.prefilter == 1
        what = options.loglinear ? "loglinear" : "prefilter = 1"
        # these commands of Dynare.jl work in levels and with the steady state as constant
        options.forecast > 0 && error("estimation: the forecast option with $what is not supported yet")
        options.mcmc_replic > 0 && !(options.mode_compute == 0 && isempty(options.mode_file)) &&
            (options.smoother || !isempty(options.filter_step_ahead)) &&
            error("estimation: the smoother after an MCMC (smoother or filter_step_ahead with mh_replic > 0) with $what is not supported yet")
    end
    # MATLAB stores no decomposition without k-step ahead forecasts (nk = 0); calib_smoother of
    # Dynare.jl raises this error too
    options.filter_decomposition && isempty(options.filter_step_ahead) &&
        error("estimation: filter_decomposition needs filter_step_ahead (or filtered_vars)")
    if options.filter_covariance || options.filter_decomposition
        occbin && error("estimation: filter_covariance and filter_decomposition are not supported yet with OccBin")
        options.smoother_redux &&
            error("estimation: filter_covariance and filter_decomposition are not supported yet with smoother_redux")
        options.mcmc_replic > 0 && !(options.mode_compute == 0 && isempty(options.mode_file)) &&
            error("estimation: filter_covariance and filter_decomposition after an MCMC are not supported yet")
    end
    return nothing
end

# makedataset.m with loglinear and without logdata: the data in logs
function log_observations!(observations)
    for i in eachindex(observations)
        x = observations[i]
        ismissing(x) && continue
        x > 0 || error("estimation: loglinear: the data must be positive (or in logs, with the logdata option)")
        observations[i] = log(x)
    end
    return observations
end

# makedataset.m with prefilter = 1 (dseries detrend, demean.m): each observed variable less its
# mean over the periods where it is observed (nanmean); returns the means
function demean_observations!(observations)
    ny = size(observations, 1)
    m = zeros(ny)
    for i in 1:ny
        x = [v for v in view(observations, i, :) if !ismissing(v)]
        m[i] = sum(x) / length(x)
        for t in axes(observations, 2)
            ismissing(observations[i, t]) || (observations[i, t] -= m[i])
        end
    end
    return m
end

# dynare_estimation_init.m (and initial_estimation_checks.m): with prefilter = 1 the steady state
# of the observed variables (its log with loglinear) must be zero at the initial parameters
function prefilter_check(context::Context, varobs, loglinear::Bool)
    compute_steady_state!(context)
    ys = context.results.model_results[1].trends.endogenous_steady_state
    obs = [context.symboltable[String(v)].orderintype for v in varobs]
    c = loglinear ? log.(ys[obs]) : ys[obs]
    all(abs.(c) .< 1e-9) ||
        error("The option \"prefilter\" is inconsistent with the non-zero mean measurement equations in the model.")
    return nothing
end

"""
    estimation_smoother!(context, θ, observations, varobs, options; observed_constant = nothing)

The classical smoother that the estimation command runs at the end (MATLAB:
matlab/kalman/save_display_classical_smoother_results.m, Dynare 7.2), at the estimated parameters
`θ`; the results are stored in `context.results.model_results[1].estimation.smoother` (a
[`SmootherResults`](@ref)) and, smoothed variables and shocks, in
`context.results.model_results[1].smoother`. With OccBin constraints, the OccBin smoother
([`occbin_dsge_smoother`](@ref)) runs instead, with its own results in
`context.results.model_results[1].occbin.smoother`; when it fails (`error_flag != 0`), as MATLAB,
no smoother results are stored. Where Dynare.jl has no smoother yet (unit roots; OccBin cases
that are not ported), raises an error if the `smoother` option was given, and otherwise says so
and returns.
"""
function estimation_smoother!(context, θ, observations, varobs, options::EstimationOptions; observed_constant = nothing)
    results = context.results.model_results[1]
    results.estimation.smoother_info = nothing
    if !isempty(context.work.occbin.constraints)
        return occbin_estimation_smoother!(context, θ, observations, varobs, options)
    end
    problem = DSGELogPosteriorDensity(context, observations, varobs)
    isfinite(problem(θ)) || error("estimation: the model can't be solved at the parameters of the smoother")
    # with lik_init = 2 the smoother doesn't need the unconditional variance (nor stationarity;
    # the variance isn't computed then, so stationary_variables isn't up to date)
    if context.work.likelihood.lik_init == 1 &&
       count(results.linearrationalexpectations.stationary_variables) != context.models[1].endogenous_nbr
        unsupported = "the smoother of models with unit roots (diffuse filter)"
        options.smoother && error("estimation: $unsupported is not supported yet")
        options.display && @info "estimation: $unsupported is not ported yet; no smoother results"
        return nothing
    end
    s = (options.smoother_redux ? dsge_smoother_redux : dsge_smoother)(context, observations, varobs;
                                                                        filter_step_ahead = options.filter_step_ahead,
                                                                        state_uncertainty = options.smoothed_state_uncertainty,
                                                                        loglinear = options.loglinear,
                                                                        observed_constant = observed_constant)
    store_smoother_results!(context, s)
    # oo_.Smoother.{SteadyState, Constant, Variance}, oo_.FilteredVariablesKStepAheadVariances and
    # oo_.FilteredVariablesShockDecomposition (store_smoother_results.m)
    m = (options.filter_covariance || options.filter_decomposition) ?
        estimation_filter_moments(context, observations, varobs, s; loglinear = options.loglinear,
                                  observed_constant = observed_constant, filter_step_ahead = options.filter_step_ahead,
                                  covariance = options.filter_covariance, decomposition = options.filter_decomposition) :
        (P = nothing, PK = nothing, decomp = nothing)
    ss_levels = Vector{Float64}(results.trends.endogenous_steady_state)
    obs_ids = [context.symboltable[String(v)].orderintype for v in varobs]
    constant = smoother_constants(options.loglinear ? log.(ss_levels) : copy(ss_levels), obs_ids, observed_constant)
    labels = row_labels(context.work.data)
    first_obs = (!isempty(labels) && labels[1] isa Undated) ? Int(labels[1]) : 1
    n = context.models[1].endogenous_nbr
    results.estimation.smoother_info =
        CalibSmootherInfo("estimation", first_obs, size(observations, 2), !isempty(options.filter_step_ahead),
                          copy(options.filter_step_ahead), 0, options.smoother_redux, false, false, ss_levels,
                          zeros(n), constant, m.P, m.PK, m.decomp)
    return nothing
end

function store_smoother_results!(context, s::SmootherResults)
    results = context.results.model_results[1]
    results.estimation.smoother = s
    periods = row_labels(context.work.data)
    if length(periods) == size(s.smoothed_variables, 1)
        results.smoother = AxisArrayTable(hcat(s.smoothed_variables, s.smoothed_shocks), periods,
                                          Symbol.(vcat(s.endogenous_names, s.exogenous_names)))
    end
    return nothing
end

"""
    occbin_estimation_smoother!(context, θ, observations, varobs, options)

The OccBin part of [`estimation_smoother!`](@ref) (MATLAB: the `occbin.DSGE_smoother` branch of
matlab/kalman/save_display_classical_smoother_results.m and
matlab/estimation/dynare_estimation_1.m, Dynare 7.2).
"""
function occbin_estimation_smoother!(context, θ, observations, varobs, options::EstimationOptions)
    results = context.results.model_results[1]
    set_estimated_parameters!(context, collect(θ))
    smoother_options = context.work.occbin.smoother
    s, occbin = try
        if smoother_options.inversion_filter
            # smoother_inversion_filter, whatever the likelihood (MATLAB tests only
            # options_.occbin.smoother.inversion_filter)
            occbin_ivf_smoother(θ, context, observations, varobs)
        else
            occbin_dsge_smoother(context, observations, varobs; filter_step_ahead = options.filter_step_ahead,
                                 state_uncertainty = options.smoothed_state_uncertainty,
                                 options = smoother_options, redux = options.smoother_redux)
        end
    catch e
        # MATLAB runs this smoother after every estimation; where Dynare.jl lacks a branch, stop
        # only if the smoother was asked for
        (e isa OccbinUnsupportedError && !options.smoother) || rethrow()
        options.display && @info "estimation: no OccBin smoother results ($(sprint(showerror, e)))"
        return nothing
    end
    results.occbin.smoother = occbin
    if s === nothing
        options.display &&
            println(smoother_options.inversion_filter ? "\nIVF: smoother did not succeed (error $(occbin.error_flag)). No results will be written." :
                    "\nOccBin: smoother did not succeed (error $(occbin.error_flag)). No results will be written.")
        return nothing
    end
    store_smoother_results!(context, s)
    return nothing
end

"""
     mode_compute!(; 
                 context=context,
                 data = AxisArrayTable(AxisArrayTables.AxisArray(Matrix(undef, 0, 0))),
                 datafile = "",
                 diffuse_filter::Bool = false,
                 display::Bool = false,
                 fast_kalman_filter::Bool = true,
                 first_obs::PeriodsSinceEpoch = Undated(typemin(Int)),
                 initial_values = get_initial_value_or_mean(),
                 last_obs::PeriodsSinceEpoch = Undated(typemin(Int)),
                 mode_check::Bool = false,
                 nobs::Int = 0,
                 order::Int = 1,
                 presample::Int = 0,
                 transformed_parameters = false)

computes the posterior mode.

# Keyword arguments
- `context::Context=context`: context of the computation
- `data::AxisArrayTable`: AxisArrayTable containing observed variables
- `datafile::String:  data filename (can't be used as the same time as `dataset`)
- `first_obs::PeriodsSinceEpoch`: first observation (default: first observation in the dataset)
- `initial_values`: initival parameter values for optimization algorithm (default: `estimated_params_init` block if present or prior mean)
- `last_obs::PeriodsSinceEpoch`: last period (default: last period of the dataset)
- `nobs::Int = 0`: number of observations (default: entire dataset)
- `transformed_parameters = false`: if `false`, maximize the posterior kernel (log prior + log
  likelihood) in the original parameters, as MATLAB Dynare's `mode_compute` does. If `true`,
  maximize the density of the parameters transformed to take their values on R, which includes
  the log-Jacobian of the transformation: a different function, with a different mode.

Either `data` or `datafile` must be specified.
"""
function mode_compute!(; algorithm = BFGS,
                       context=context,
                       data = AxisArrayTable(AxisArrayTables.AxisArray(Matrix(undef, 0, 0))),
                       datafile = "",
                       diffuse_filter::Bool = false,
                       display::Bool = false,
                       fast_kalman_filter::Bool = true,
                       first_obs::PeriodsSinceEpoch = Undated(typemin(Int)),
                       initial_values = get_initial_value_or_mean(),
                       last_obs::PeriodsSinceEpoch = Undated(typemin(Int)),
                       mode_check::Bool = false,
                       nobs::Int = 0,
                       order::Int = 1,
                       presample::Int = 0,
                       show_trace = false,
                       transformed_parameters = false
)
    symboltable = context.symboltable
    results = context.results.model_results[1]
    lre_results = results.linearrationalexpectations
    estimation_results = results.estimation

    varobs = context.work.observed_variables
    observations = get_transposed_data!(context, datafile, data, varobs, first_obs, last_obs, nobs)
    (res, mode, tstdh, mode_covariance) = posterior_mode!(context, initial_values, observations, varobs, algorithm = algorithm, show_trace = show_trace, transformed_parameters = transformed_parameters)
    if display
        log_result(res)
        estimation_result_table(
            get_parameter_names(context.work.estimated_parameters),
            mode,
            tstdh,
            "Posterior mode"
        )
    end
end

"""
    rwmh_compute!(;context::Context=context,
             back_transformation::Bool = true,
             datafile::String = "",
             data::AxisArrayTable = AxisArrayTable(AxisArrayTables.AxisArray(Matrix(undef, 0, 0))),
             diffuse_filter::Bool = false,
             display::Bool = true,
             fast_kalman_filter::Bool = true,
             first_obs::PeriodsSinceEpoch = Undated(typemin(Int)),
             initial_values = prior_mean(context.work.estimated_parameters),
             covariance::AbstractMatrix{Float64} = Matrix(prior_variance(context.work.estimated_parameters)),
             transformed_covariance::Matrix{Float64} = Matrix{Float64}(undef, 0,0),
             last_obs::PeriodsSinceEpoch = Undated(typemin(Int)),
             mcmc_chains::Int = 1,
             mcmc_init_scale::Float64 = 0.0,
             mcmc_jscale::Float64 = 0.0,
             mcmc_replic::Int =  0,
             mode_compute::Bool = true,
             nobs::Int = 0,
             order::Int = 1,
             plot_chain::Bool = true,
             plot_posterior_density::Bool = false, 
             presample::Int = 0,
             transformed_parameters::Bool = true
)

runs random walk Monte Carlo simulations of the posterior

# Keyword arguments
- `context::Context=context`: context of the computation
- `covariance::AbstractMatrix{Float64}`: 
- `data::AxisArrayTable`: AxisArrayTable containing observed variables
- `datafile::String`:  data filename
- `first_obs::PeriodsSinceEpoch`: first observation (default: first observation in the dataset)
- `initial_values`: initival parameter values for optimization algorithm (default: `estimated_params_init` block if present or prior mean)
- `last_obs::PeriodsSinceEpoch`: last period (default: last observation in the dataset)
- `mcmc_chains::Int` number of MCMC chains (default: 1)
- `mcmc_jscale::Float64`: scale factor of the proposal: the proposal covariance is `mcmc_jscale` times
  `covariance` (MATLAB Dynare's `mh_jscale` scales the standard deviations instead; the `estimation`
  command follows MATLAB). Must be positive.
- `mcmc_replic::Int`: =  0,
- `nobs::Int = 0`: number of observations (default: entire dataset)
- `plot_chain::Bool`: whether to display standard MCMC chain output (default:true)
- `plot_posterior_density::Bool`: wether to display plots with prior and posterior densities (default: false)
- `transformed_covariance::Matrix{Float64}`: covariance of transformed parameters (default: empty)
- `transformed_parameters = true`: whether to transform estimated parameter so as they take their value on R

Either `data` or `datafile` must be specified.
"""
function rwmh_compute!(;context::Context=context,
             back_transformation::Bool = true,
             datafile::String = "",
             data::AxisArrayTable = AxisArrayTable(AxisArrayTables.AxisArray(Matrix(undef, 0, 0))),
             diffuse_filter::Bool = false,
             display::Bool = true,
             fast_kalman_filter::Bool = true,
             first_obs::PeriodsSinceEpoch = Undated(typemin(Int)),
             initial_values = prior_mean(context.work.estimated_parameters),
             covariance::AbstractMatrix{Float64} = Matrix(prior_variance(context.work.estimated_parameters)),
             transformed_covariance::Matrix{Float64} = Matrix{Float64}(undef, 0,0),
             last_obs::PeriodsSinceEpoch = Undated(typemin(Int)),
             mcmc_chains::Int = 1,
             mcmc_init_scale::Float64 = 0.0,
             mcmc_jscale::Float64 = 0.0,
             mcmc_replic::Int =  0,
             mode_compute::Bool = true,
             nobs::Int = 0,
             order::Int = 1,
             plot_chain::Bool = true,
             plot_posterior_density::Bool = false, 
             presample::Int = 0,
             transformed_parameters::Bool = true
)
    symboltable = context.symboltable
    results = context.results.model_results[1]
    lre_results = results.linearrationalexpectations
    estimation_results = results.estimation
    varobs = context.work.observed_variables
    observations = get_transposed_data!(context, datafile, data, varobs, first_obs, last_obs, nobs)
    chain = mh_estimation(context, 
        observations,
        varobs, 
        initial_values, 
        covariance = mcmc_jscale*covariance, 
        transformed_covariance = mcmc_jscale*transformed_covariance,
        back_transformation=back_transformation, 
        first_obs=first_obs, 
        last_obs=last_obs, 
        mcmc_chains=mcmc_chains, 
        mcmc_replic=mcmc_replic, 
        transformed_parameters=transformed_parameters
    )
    output_MCMCChains(context, chain, display, plot_chain)
    plot_posterior_density && plot_prior_posterior(chain)
    return chain
end

function output_MCMCChains(context, chain, display, plot_chain)
    estimation_results = context.results.model_results[1].estimation
    n = estimation_results.posterior_mcmc_chains_nbr += 1
    path = mkpath(joinpath(context.modfileinfo.modfilepath, "output"))
    serialize("$path/mcmc_chain_$n.jls", chain)
    display && log_result(chain)
    plot_chain && plot_MCMCChains(chain, n, "$path/graphs", display)
end

function plot_MCMCChains(chain, n, path, display)
    mkpath(path)
    filename = "$(path)/MCMC_chains_$n"
    pl = StatsPlots.plot(chain)
    display && graph_display(pl)
    savefig(filename)
end 

function smc_compute!(;context=context,
                      datafile = "",
                      first_obs = 1,
                      last_obs = 0,
                      nobs = 0
                      )
    symboltable = context.symboltable
    results = context.results.model_results[1]
    lre_results = results.linearrationalexpectations
    estimation_results = results.estimation
    trends = results.trends
    has_trends = context.modfileinfo.has_trends

    ep = context.work.estimated_parameters
    np = length(ep.prior)
    observations = get_observations(context, datafile, data, first_obs, last_obs, nobs)
    ssws = SSWs(context, size(observations, 1), context.work.observed_variables)    
    
    pdraw!(θ) = prior_draw!(θ, ep)
    logprior(θ) = logpriordensity(θ, ep)
    function llikelihood(θ)
        try 
            return loglikelihood(θ, context, observations, ssws)
        catch
            return -Inf
        end 
    end 

    smc(pdraw!, logprior, llikelihood, ep.name, length(ep.prior))
end 

function prior_draw!(pdraw, ep)
    for (i, p) in enumerate(ep.prior)
        pdraw[i] = rand(p, 1)[1]
    end
end

prior_mean(ep::EstimatedParameters) = [mean(p) for p in ep.prior]

function prior_variance(ep::EstimatedParameters)
    d = Vector{Float64}(undef, length(ep.prior))
    for (i, p) in enumerate(ep.prior)
        v = var(p)
        d[i] = v > 1 ? 1 : v
    end 
    return Diagonal(d)
end 

"""
 covariance(chain:Chains)

computes the covariance matrix of MCMC `chain`
"""
function covariance(chain::Chains)
    c = copy(chain.value.data[:,1:end-1,1])
    m = mean(c, dims=1)
    c .-= m
    return Symmetric(c'*c/size(c,1))
end

struct SSWs{D<:AbstractFloat,I<:Integer}
    a0::Vector{D}
    dynamicws::Dynare.DynamicWs
    cssws::ComputeStochSimulWs
    stochsimulws::Dynare.StochSimulWs
    H::Matrix{D}
    lagged_state_ids::Vector{I}
    P::Matrix{D}
    Q::Matrix{D}
    R::Matrix{D}
    state_ids::Vector{I}
    stoch_simul_options::Dynare.StochSimulOptions
    T::Matrix{D}
    obs_idx::Vector{I}
    obs_idx_state::Vector{I}
    Y::Matrix{Union{D,Missing}}
    Z::Matrix{D}
    kalman_ws::KalmanLikelihoodWs{D, I}
    function SSWs(context, observations, varobs)
        model = context.models[1]
        D = eltype(context.work.params)
        symboltable = context.symboltable
        dynamicws = Dynare.DynamicWs(context)
        cssws = Dynare.ComputeStochSimulWs(context)
        stochsimulws = Dynare.StochSimulWs(context, 1)
        stoch_simul_options = Dynare.StochSimulOptions(Dict{String,Any}())
        obs_idx = [
            symboltable[String(v)].orderintype for
            v in varobs]
        state_ids = sort!(union(obs_idx, model.i_bkwrd_b))
        obs_idx_state = [Base.findfirst(isequal(i), 
        state_ids) for i in obs_idx]
        lagged_state_ids = findall(in(model.i_bkwrd_b), state_ids)
        np = model.exogenous_nbr
        ns = length(state_ids)
        ny = length(varobs)
        nobs = size(observations, 2)
        Y = similar(observations)
        Z = zeros(D, (ny, ns))
        H = zeros(D, (ny, ny))
        T = zeros(D, (ns, ns))
        R = zeros(D, (ns, np))
        Q = zeros(D, (np, np))
        a0 = zeros(D, ns)
        P = zeros(D, (ns, ns))
        T = zeros(D, (ns, ns))
        new{D,Int64}(
            a0,
            dynamicws,
            cssws,
            stochsimulws,
            H,
            lagged_state_ids,
            P,
            Q,
            R,
            state_ids,
            stoch_simul_options,
            T,
            obs_idx,
            obs_idx_state,
            Y,
            Z,
            KalmanLikelihoodWs(
                ny,
                ns,
                np,
                nobs
            )
        )
    end
end

## Estimation problems
struct DSGELogLikelihood{F<:Function, UT}
    dimension::Int
    context::Context
    observations::Matrix{UT}
    ssws::SSWs
end

struct DSGELogPosteriorDensity{UT}
    dimension::Integer
    context::Context
    observations::Matrix{Union{Missing, UT}}
    ssws::SSWs
end

function DSGELogPosteriorDensity(context, observations, obsvarnames)
    n = length(context.work.estimated_parameters)
    ssws = SSWs(context, observations, obsvarnames)
    DSGELogPosteriorDensity{eltype(observations)}(n, context, observations, ssws)
end

LogDensityProblems.capabilities(p::DSGELogPosteriorDensity) = LogDensityProblems.LogDensityOrder{0}()
LogDensityProblems.logdensity(p::DSGELogPosteriorDensity, θ) = p(θ) 

function logpriordensity(x, estimated_parameters)::Float64
    lpd = 0.0
    k = 1
    for (k, p) in enumerate(estimated_parameters.prior)
        lpd += logpdf(p, x[k])
    end
    return lpd
end

## Parameters transformation on ℝ
function DSGETransformation(ep::EstimatedParameters)
    tvec = []
    for p in ep.prior
        if typeof(p) <: Distributions.Beta
            push!(tvec, as𝕀)
        elseif typeof(p) <: Distributions.Gamma
            push!(tvec, asℝ₊)
        elseif typeof(p) <: Distributions.InverseGamma
            push!(tvec, asℝ₊)
        elseif typeof(p) <: InverseGamma1
            push!(tvec, asℝ₊)
        elseif typeof(p) <: Distributions.Normal
            push!(tvec, asℝ)
        elseif typeof(p) <: Distributions.Uniform
            push!(tvec, as(Real, p.a, p.b))
        elseif typeof(p) <: Distributions.Weibull
            push!(tvec, asℝ₊)
        else
            error("Unknown prior distribution")
        end 
    end
    return as((tvec...,))
end

function (problem::DSGELogLikelihood)(θ)
    @debug θ
    lpd = -Inf
    context = problem.context
    try
      lpd = logpriordensity(θ, context.work.estimated_parameters)
      lpd += loglikelihood(θ, context, problem.observations, problem.ssws)
    catch e
        @debug e
        lpd = -Inf
    end
    return lpd
end    

function (problem::DSGELogPosteriorDensity)(θ)
    @debug θ
    lpd = -Inf
    context = problem.context
    try
        lpd = logpriordensity(θ, context.work.estimated_parameters)
        if isempty(context.work.occbin.constraints)
            lpd += loglikelihood(θ, context, problem.observations, problem.ssws)
        elseif context.work.occbin.inversion_filter
            # occbin_setup(likelihood_inversion_filter): MATLAB's objective is occbin.IVF_posterior
            lpd += occbin_ivf_loglikelihood(θ, context, problem.observations)
        else
            # with OccBin constraints, MATLAB Dynare uses an OccBin filter (dsge_likelihood.m)
            lpd += occbin_pkf_loglikelihood(θ, context, problem.observations)
        end
    catch e
        e isa OccbinUnsupportedError && rethrow()
        @debug e
        lpd = -Inf
    end
    return lpd
end    

function set_estimated_parameters!(context::Context, value::AbstractVector{T}) where {T<:Union{Missing,Real}}
    ep = context.work.estimated_parameters
    for (k, p) in enumerate(zip(ep.index, ep.parametertype))
        set_estimated_parameters!(context, p[1], value[k], Val(p[2]))
    end
end

function set_estimated_parameters!(
    context::Context,
    index::N,
    value::T,
    ::Val{EstParameter},
) where {T<:Real, N<:Integer}
    context.work.params[index] = value
    return nothing
end

function set_estimated_parameters!(
    context::Context,
    index::Pair{N,N},
    value::T,
    ::Val{EstSDMeasurement},
) where {T<:Real, N<:Integer}
    context.work.Sigma_m[index[1], index[2]] = value*value
    return nothing
end

function set_estimated_parameters!(
    context::Context,
    index::Pair{N,N},
    value::T,
    ::Val{EstSDShock},
) where {T<:Real, N<:Integer}
    context.models[1].Sigma_e[index[1], index[2]] = value*value
    return nothing
end

function set_estimated_parameters!(
    context::Context,
    index::Pair{N,N},
    value::T,
    ::Val{EstVarMeasurement},
) where {T<:Real, N<:Integer}
    context.work.Sigma_m[index[1], index[2]] = value
    return nothing
end

function set_estimated_parameters!(
    context::Context,
    index::Pair{N,N},
    value::T,
    ::Val{EstVarShock},
) where {T<:Real, N<:Integer}
    context.models[1].Sigma_e[index[1], index[2]] = value
    return nothing
end

function set_covariance!(corr, covariance, index1, index2)
    V1 = covariance[index1, index1]
    V2 = covariance[index2, index2]
    covariance[index1, index2] = corr*sqrt(V1*V2)
    covariance[index2, index1] = corr*sqrt(V1*V2)
end

function set_estimated_parameters!(
    context::Context,
    index::Pair{N,N},
    value::T,
    ::Val{EstCorrMeasurement},
) where {T<:Real, N<:Integer}
    set_covariance!(value, context.work.Sigma_m,
    index[1], index[2])
    return nothing
end

function set_estimated_parameters!(
    context::Context,
    index::Pair{N,N},
    value::T,
    ::Val{EstCorrShock},
) where {T<:Real, N<:Integer}
    set_covariance!(value, context.models[1].Sigma_e,
    index[1], index[2])
    return nothing
end

function loglikelihood(
    θ,
    context::Context,
    observations::AbstractMatrix{D},
    ssws::SSWs{T,I},
)::T where {T<:Real,D<:Union{Missing,<:Real},I<:Integer}
    @debug θ
    parameters = collect(θ)
    model = context.models[1]
    results = context.results.model_results[1]
    work = context.work
    estimated_parameters = work.estimated_parameters
    model_parameters = work.params
    set_estimated_parameters!(context, parameters)
    fill!(context.results.model_results[1].trends.exogenous_steady_state, 0.0)
    #compute steady state and first order solution
    compute_steady_state!(context)
    compute_stoch_simul!(
        context,
        ssws.dynamicws,
        ssws.cssws,
        model_parameters,
        ssws.stoch_simul_options;
        variance_decomposition = false,
    )
    LRE = LinearRationalExpectations
    LRE_results = results.linearrationalexpectations
    # the unconditional variance is the initial state variance only with lik_init = 1
    work.likelihood.lik_init == 1 &&
        compute_variance!(LRE_results, model.Sigma_e, workspace(LRE.VarianceWs, context))
    likelihood_options = work.likelihood
    # build state space representation
    ssws.Y .= observations
    loglinear = likelihood_options.loglinear
    ys = results.trends.endogenous_steady_state
    if loglinear
        # dsge_likelihood.m with loglinear: the constant of the measurement equation is log(ys)
        # (the observations are already in logs)
        loglinear_check(context)
        for (i, k) in enumerate(ssws.obs_idx), t in axes(ssws.Y, 2)
            ismissing(ssws.Y[i, t]) || (ssws.Y[i, t] -= log(ys[k]))
        end
    else
        detrend_data!(
            ssws.Y,
            context,
            context.work.observed_variables,
            dim = 1
        )
    end
    ns = length(ssws.state_ids)
    np = model.exogenous_nbr
    ny, nobs = size(ssws.Y)
    obs_idx_state = ssws.obs_idx_state
    for i = 1:ny
        ssws.Z[i, obs_idx_state[i]] = T(1)
    end
    ssws.H .= work.Sigma_m
    vg1 = view(LRE_results.g1_1, ssws.state_ids, :)
    view(ssws.T, :, ssws.lagged_state_ids) .= vg1
    vg2 = view(LRE_results.g1_2, ssws.state_ids, :)
    ssws.R .= vg2
    ssws.Q .= model.Sigma_e
    fill!(ssws.a0, T(0))
    if likelihood_options.lik_init == 1
        ssws.P .= view(
            LRE_results.endogenous_variance,
            ssws.state_ids,
            ssws.state_ids,
        )
    else
        # lik_init = 2 (MATLAB's dsge_likelihood.m): Harvey_scale_factor * I for the states of the
        # likelihood (observed and lagged variables); a_0 = 0, and with Harvey_scale_factor > 0
        # this is the variance of the prediction for period 1 (no T P T' + R Q R' step)
        fill!(ssws.P, T(0))
        for i in 1:ns
            ssws.P[i, i] = likelihood_options.harvey_scale_factor
        end
    end
    if loglinear
        # the first-order solution of the logarithms (stochastic_solvers.m with loglinear:
        # ghx[i, j] * ys[j] / ys[i], ghu[i, :] / ys[i]) and its unconditional variance (the
        # Lyapunov equation of the rescaled system, which MATLAB solves directly)
        for (jj, j) in enumerate(ssws.state_ids), (ii, i) in enumerate(ssws.state_ids)
            ssws.T[ii, jj] *= ys[j] / ys[i]
            likelihood_options.lik_init == 1 && (ssws.P[ii, jj] /= ys[i] * ys[j])
        end
        for (ii, i) in enumerate(ssws.state_ids)
            view(ssws.R, ii, :) ./= ys[i]
        end
    end
    start = 1
    last = nobs
    # the first presample periods are filtered but left out of the likelihood (kalman_filter.m)
    presample = likelihood_options.presample
    # workspace for kalman_likelihood
    klws = ssws.kalman_ws
    Y = ssws.Y
    if any(ismissing.(Y))
        # indices of non-missing observations are in data_pattern
        data_pattern = Vector{Vector{Int}}(undef, 0)
        for i = 1:nobs
            push!(data_pattern, findall(.!ismissing.(view(Y[:, i]))))
        end
        return Dynare.kalman_likelihood(
            Y,
            ssws.Z,
            ssws.H,
            ssws.T,
            ssws.R,
            ssws.Q,
            ssws.a0,
            ssws.P,
            start,
            last,
            presample,
            klws,
            data_pattern,
        )
    else
        return Dynare.kalman_likelihood(
            Y,
            ssws.Z,
            ssws.H,
            ssws.T,
            ssws.R,
            ssws.Q,
            ssws.a0,
            ssws.P,
            start,
            last,
            presample,
            klws,
        )
    end
end

## Smooth penalty functions
"""
function penalty(e::UndeterminateSystemException, eigenvalues, backward_nbr)

returns the sum of the modulus of the forward_nbr largest eigenvalues smaller or equal to 1.0 in modulus 
"""      
function smooth_penalty(e::UndeterminateSystemException,  
                 eigenvalues::AbstractVector{<:Union{T,Complex{T}}},
                 backward_nbr::Integer,
                 ) where {T<:Real}
    n = length(eigenvalues)
    sort!(eigenvalues, by=abs)
    first_unstable_root = findfirst(x -> x > 1.0, eigenvalues)
    return sum(eigenvalues, backward_nbr + 1, first_unstable_root)
end

"""
function penalty(e::UnstableSystemException, eigenvalues, backward_nbr)

returns the sum of the modulus of the backward_nbr smallest eigenvalues larger than 1.0 in modulus 
"""      
function smooth_penalty(e::UnstableSystemException,  
                 eigenvalues::AbstractVector{<:Union{T,Complex{T}}},
                 backward_nbr::Integer,
                 ) where {T<:Real}
    n = length(eigenvalues)
    sort!(eigenvalues, by=abs)
    first_unstable_root = findfirst(x -> x > 1.0, eigenvalues)
    return sum(view(eigenvalues, first_unstable_root, backward_nbr))
end


"""
function penalty(e::DomainError, eigenvalues, backward_nbr)

returns the absolute value of the argument triggering a DomainError exception
"""      
function smooth_penalty(e::DomainError, 
                 eigenvalues::AbstractVector{<:Union{T,Complex{T}}},
                 backard_nbr::Integer,
                 ) where {T<:Real}
    msg = sprint(showerror, e, catch_backtrace())
    x = parse(Float64, rsplit(rsplit(msg, ":")[1], " ")[3])
    return abs(x)
end

"""
function penalty(e::LinearAlgebra.LAPACKException, eigenvalues, backward_nbr)

catches unexpected exceptions and rethrow
"""      
function smooth_penalty(e::LinearAlgebra.LAPACKException, 
                 eigenvalues::AbstractVector{<:Union{T,Complex{T}}},
                 backard_nbr::Integer,
                 ) where {T<:Real}
    return -Inf
end

"""
function penalty(e::Exception, eigenvalues, backward_nbr)

catches unexpected exceptions and rethrow
"""      
function smooth_penalty(e::Exception, 
                 eigenvalues::AbstractVector{<:Union{T,Complex{T}}},
                 backard_nbr::Integer,
                 ) where {T<:Real}
    return -Inf
end

function get_symbol(symboltable, indx)
    for k in symboltable
        if k[2].symboltype == SymbolType(3) && k[2].orderintype == indx
            return k[2].longname
        end
    end
end

function dynare_optimize(objective, initialvalue, algorithm; algoptions=(), optimoptions=() )
    let res, minimizer
        if algorithm in [ABC]
            n = length(initialvalue)
            bounds = BoxConstrainedSpace(lb = -10*ones(n), ub=10*ones(n))
            res = Metaheuristics.optimize(objective, bounds, algorithm(;algoptions...))
            minimizer = Metaheuristics.minimizer(res)
        elseif algorithm in [BFGS, LBFGS, NelderMead, Newton, NewtonTrustRegion]
            res = Optim.optimize(objective, initialvalue, algorithm(;algoptions...), Optim.Options(;optimoptions...) )
            minimizer = res.minimizer
        else
            error("Unknown algorithm $algorithm")
        end
        return res, minimizer
    end 
end 

## Estimation
function ml_estimation(
    context;
    datafile = "",
    first_obs = 1,
    last_obs = 0,
    kwargs...,
)
    ep = context.work.estimated_parameters
    problem = DSGELogLikelihood(context, datafile, first_obs, last_obs)
    problem(θ) = -Loglikelihood(θ)
    transformation = DSGETransformation(ep)
    ℓ = TransformedLogDensity(transformation, problem)
    objective(θ) = -LogDensityProblems.logdensity(ℓ, θ)
    p0 = ep.initialvalue
    ip0 = collect(TransformVariables.inverse(transformation, tuple(p0...)))

    (res, minimizer) = dynare_optimize(
        tansformed_problem,
        p0,
        algorithm,
        optimoptions = (f_tol = 1e-5, show_trace = true)
    )

    hess = finite_difference_hessian(problem.f, minimizer)
    inv_hess = inv(hess)
    hsd = sqrt.(diag(hess))
    invhess = inv(hess ./ (hsd * hsd')) ./ (hsd * hsd')
    stdh = sqrt.(diag(invhess))
#=
    maximum_likelihood_result_table(
        context.symboltable,
        params_indices,
        res.minimizer,
        stdh,
    )
    results = maximum_likelihood(
        params,
        params_indices,
        shock_variance_indices,
        measurement_variance_indices,
        observed_variables,
        observations,
        context,
        ssws,
    )
=#
end

"""
    posterior_mode!(context, initialvalue, observations, obsvarnames; algorithm = BFGS,
                    iterations = 1000, show_trace = false, transformed_parameters = false)

Computes the posterior mode and stores it, its standard deviations and covariance (inverse
Hessian) in `context.results.model_results[1].estimation`.

With `transformed_parameters = false` (the default), maximizes the posterior kernel, log prior +
log likelihood, in the original parameters: the same objective as MATLAB Dynare's
`mode_compute` (matlab/estimation/dynare_estimation_1.m, Dynare 7.2). With
`transformed_parameters = true`, maximizes the density of the parameters transformed to take
their values on R, which adds the log-Jacobian of the transformation; its mode differs.
"""
function posterior_mode!(
    context,
    initialvalue,
    observations,
    obsvarnames;
    algorithm = BFGS,
    iterations = 1000,
    show_trace = false,
    transformed_parameters = false
)
    ep = context.work.estimated_parameters
    results = context.results.model_results[1].estimation
    problem = DSGELogPosteriorDensity(context, observations, obsvarnames)
    if transformed_parameters
        transformation = DSGETransformation(ep)
        ℓ = TransformedLogDensity(transformation, problem)
        objective(θ) = -LogDensityProblems.logdensity(ℓ, θ)
        p0 = collect(TransformVariables.inverse(transformation, tuple(initialvalue...)))
        @debug objective(p0)
        (res, minimizer) = dynare_optimize(
            objective,
            p0,
            algorithm,
            optimoptions = (show_trace = show_trace, f_tol = 1e-5, iterations = iterations),
        )
        hess = finite_difference_hessian(objective, minimizer)
        hsd = sqrt.(diag(hess))
        invhess = inv(hess ./ (hsd * hsd')) ./ (hsd * hsd')
        stdh = sqrt.(diag(invhess))
        results.transformed_posterior_mode = copy(minimizer)
        results.transformed_posterior_mode_std = copy(stdh)
        results.transformed_posterior_mode_covariance = copy(invhess)
        results.posterior_mode = copy(collect(TransformVariables.transform(transformation, minimizer)))
        objective2(θ) = -problem(θ)
        hess = finite_difference_hessian(objective2, results.posterior_mode)
        hsd = sqrt.(diag(hess))
        invhess = inv(hess ./ (hsd * hsd')) ./ (hsd * hsd')
        d = diag(invhess)
        if any(d .< 0)
            k = findall(d .< 0)
            d[k] .= NaN
        end
        results.posterior_mode_std = copy(sqrt.(d))
        results.posterior_mode_covariance = copy(invhess)
    else
        objective1(θ) = -problem(θ)
        p0 = initialvalue
        @debug objective1(p0)
        (res, minimizer) = dynare_optimize(
            objective1,
            p0,
            algorithm,
            optimoptions = (show_trace = show_trace, f_tol = 1e-5, iterations = iterations),
        )
        hess = finite_difference_hessian(objective1, minimizer)
        # as matlab/estimation/dynare_estimation_1.m (Dynare 7.2): the inverse Hessian is
        # computed and stored whether or not it is positive definite; MATLAB then reports a NaN
        # Laplace approximation. Standard deviations are NaN where its diagonal is negative.
        if !isposdef((hess + hess')/2)
            @warn "The Hessian at the end of the posterior mode search is not positive definite: " *
                  "its inverse is not a covariance matrix (MATLAB Dynare reports a NaN Laplace approximation)"
        end
        if all(diag(hess) .> 0)
            hsd = sqrt.(diag(hess))
            invhess = inv(hess ./ (hsd * hsd')) ./ (hsd * hsd')
        else
            invhess = inv(hess)
        end
        d = diag(invhess)
        results.posterior_mode = copy(minimizer)
        results.posterior_mode_std = [x >= 0 ? sqrt(x) : NaN for x in d]
        results.posterior_mode_covariance = copy(invhess)
    end
    
    return(res,
           results.posterior_mode,
           results.posterior_mode_std,
           results.posterior_mode_covariance
           )
end

function mh_estimation(
    context,
    observations,
    obsvarnames,
    initial_values;
    covariance,
    back_transformation = true,
    first_obs = 1,
    last_obs = 0,
    mcmc_chains = 1,
    mcmc_replic = 100000,
    transformed_covariance = Matrix(undef, 0, 0),
    transformed_parameters = true,
    kwargs...,
)
    ep = context.work.estimated_parameters
    param_names = ep.name
    problem = DSGELogPosteriorDensity(context, observations, obsvarnames)

    if transformed_parameters
        transformation = DSGETransformation(context.work.estimated_parameters)
 #       transformed_density(θ) = problem(collect(TransformVariables.transform(transformation, θ)))
        transformed_problem = TransformedLogDensity(transformation, problem)
        if back_transformation
            initial_values = Vector(collect(TransformVariables.inverse(transformation, tuple(initial_values...))))
        end
        let proposal_covariance
            if !isempty(transformed_covariance)
                proposal_covariance = transformed_covariance
            else
                proposal_covariance = inverse_transform_variance(transformation, initial_values, Matrix(covariance))    
            end
            chain = run_mcmc(transformed_problem, initial_values, proposal_covariance, get_parameter_names(ep), mcmc_replic, mcmc_chains)
        end 
        if back_transformation
            transform_chains!(chain, transformation, problem)
        end 
    else
        chain = run_mcmc(problem, initial_values, Matrix(covariance), get_parameter_names(ep), mcmc_replic, mcmc_chains)
    end 
    return chain
end 

function run_mcmc(posterior_density, initial_values, proposal_covariance, param_names, mcmc_replic, mcmc_chains)    
    model = DensityModel(posterior_density)
    proposal_covariance = (proposal_covariance + proposal_covariance')/2
    isposdef(proposal_covariance) ||
        error("rwmh_compute!: the proposal covariance is not positive definite (is mcmc_jscale > 0?)")
    spl = RWMH(MvNormal(zeros(length(initial_values)), proposal_covariance))
    if mcmc_chains == 1
        AbstractMCMC.setprogress!(false, silent=true)
        chain = MCMCChains.sample(posterior_density, spl, mcmc_replic,
                   initial_params = Float64.(initial_values),
                   param_names = param_names,
                   chain_type = Chains)
    else    
        old_blas_threads = BLAS.get_num_threads()
        BLAS.set_num_threads(1)
        if ndims(initial_values) == 1 || size(initial_values, 2) == 1
            initial_values_ = FillArrays.Fill(initial_values, mcmc_chains)
        end
        chain = MCMCChains.sample(posterior_density, spl, MCMCThreads(), mcmc_replic,
                   mcmc_chains,
                   initial_params = initial_values_,
                   param_names = param_names,
                   chain_type = Chains)
        BLAS.set_num_threads(old_blas_threads)
    end 
    display_acceptance_rate(chain)
    return chain
end 

## Results
function estimation_result_table(param_names, estimated_value, stdh, title)
    table = Matrix{Any}(undef, length(param_names) + 1, 4)
    table[1, 1] = "Parameter"
    table[1, 2] = "Estimated value"
    table[1, 3] = "Standard error"
    table[1, 4] = "80% confidence interval"
    for (i, n) in enumerate(param_names)
        table[i+1, 1] = n
        table[i+1, 2] = estimated_value[i]
        table[i+1, 3] = stdh[i]
        table[i+1, 4] = estimated_value[i] ± (1.28 * stdh[i])
    end
    dynare_table(table, title)
end

function maximum_likelihood_result_table(symboltable, param_indices, estimated_params, stdh)
    table = Matrix{Any}(undef, length(param_indices) + 1, 4)
    table[1, 1] = "Parameter"
    table[1, 2] = "Estimated value"
    table[1, 3] = "Standard error"
    table[1, 4] = "80% confidence interval"
    for (i, k) in enumerate(param_indices)
        table[i+1, 1] = get_symbol(symboltable, k)
        table[i+1, 2] = estimated_params[i]
        table[i+1, 3] = stdh[i]
        table[i+1, 4] = estimated_params[i] ± (1.28 * stdh[i])
    end
    dynare_table(table, "Results from maximum likelihood estimation")
end

function display_acceptance_rate(chains)
    ar = acceptance_rate(chains)
    println("")
    for (i, s) in enumerate(ar) 
        println("Acceptance rate chain $i: $(ar[i])")
    end
    println("")
end 


function acceptance_rate(chains::Chains)
    data = chains.value.data
    n1, n2, n3 = size(data)
    rr = zeros(n3)
    k = drop(axes(data, 1), 1)
    @inbounds for j in 1:n3      
        for i in 2:n1
            # 2 identical draws indicate a rejected proposal
            if data[i, n2, j] == data[i-1, n2, j]
                rr[j] += 1
            end
        end
    end
    return 1 .- rr./n1
end    

# Utilities
function get_eigenvalues(context)
    eigenvalues = context.results.model_results[1].linearrationalexpectations.eigenvalues
    return eigenvalues
end

function get_initial_value_or_mean(; context = context, 
                                   initialvalues = context.work.estimated_parameters.initialvalue)
    epprior = context.work.estimated_parameters.prior
    if isempty(initialvalues)
        return [mean(p) for p in epprior]
    else
        @assert length(initialvalues) == length(epprior)
        return [ismissing(initialvalue) ? mean(prior) : initialvalue for (initialvalue, prior) in zip(initialvalues, epprior)]
    end
end

"""
    posterior_mode_from_file!(context, mode, invhess, observations, varobs)

Stores the posterior mode `mode` and its covariance `invhess` read from a mode file
([`check_mode_file`](@ref)) as [`posterior_mode_newrat!`](@ref) stores its results, with the
Laplace approximation of the log marginal data density at `mode`, as
matlab/estimation/dynare_estimation_1.m does with `mode_compute = 0` (Dynare 7.2). Returns
`(mode, standard deviations, invhess)`.
"""
function posterior_mode_from_file!(context, mode, invhess, observations, varobs)
    results = context.results.model_results[1].estimation
    problem = DSGELogPosteriorDensity(context, observations, varobs)
    if !(all(isfinite, invhess) && isposdef(Symmetric(invhess, :U)))
        @warn "The Hessian in the mode file is not positive definite: its inverse is not a covariance matrix"
    end
    results.marginal_density["LaplaceApproximation"] = laplace_approximation(invhess, -problem(mode))
    results.posterior_mode = copy(mode)
    results.posterior_mode_std = [x >= 0 ? sqrt(x) : NaN for x in diag(invhess)]
    results.posterior_mode_covariance = copy(invhess)
    return results.posterior_mode, results.posterior_mode_std, results.posterior_mode_covariance
end

function get_parameter_names(estimated_parameters::EstimatedParameters)
    parametertype = estimated_parameters.parametertype
    name = estimated_parameters.name
    return [get_parameter_name(Val(t), n) for (t, n) in zip(parametertype, name)]
end

get_parameter_name(::Val{EstParameter}, name) = name
get_parameter_name(::Val{EstSDShock}, name) = "Std($(name))"
get_parameter_name(::Val{EstSDMeasurement}, name) = "Std($(name))"
get_parameter_name(::Val{EstVarShock}, name) = "Var($(name))"
get_parameter_name(::Val{EstVarMeasurement}, name) = "Var($(name))"
get_parameter_name(::Val{EstCorrShock}, name) = "Corr($(name[1]), $(name[2]))"
get_parameter_name(::Val{EstCorrMeasurement}, name) = "Corr($(name[1]), $(name[2]))"



function get_observations(context, datafile, data, first_obs, last_obs, nobs)
    results = context.results.model_results[1]
    symboltable = context.symboltable
    varobs = context.work.observed_variables
    if datafile != "" || length(data) > 0
        Yorig = get_data!(context, datafile, data, varobs, first_obs, last_obs, nobs)
    else
        error("The procedure needs a data file or a AxisArrayTable!")
    end
    return transpose(Yorig), column_labels(Yorig)
end

# Pretty printing name of estimated parameters

# Delta-method transformation of standard deviations and covariance matrices between the
# estimated parameters x and their transformation y on R (DSGETransformation): x = t(y) for each
# parameter, so dx/dy = exp(logjac(t, y)). The point `y` is in transformed coordinates.
_dxdy(t, y) = exp(TransformVariables.transform_and_logjac(t, y)[2])
_transform_jacobian(T::TransformVariables.TransformTuple, y) =
    [_dxdy(t, y[i]) for (i, t) in enumerate(T.inner)]

"""
    transform_std(T, y, std)

standard deviations of the estimated parameters from those of their transformation `std` at the
point `y` (transformed coordinates), by the delta method.
"""
transform_std(T::TransformVariables.TransformTuple, y, std) = _transform_jacobian(T, y) .* std

"""
    transform_variance(T, y, var)

covariance matrix of the estimated parameters from that of their transformation `var` at the
point `y` (transformed coordinates), by the delta method.
"""
function transform_variance(T::TransformVariables.TransformTuple, y, var)
    J = _transform_jacobian(T, y)
    return J .* var .* J'
end

"""
    inverse_transform_std(T, y, std)

standard deviations of the transformed parameters from those of the estimated parameters `std`,
at the point `y` (transformed coordinates), by the delta method.
"""
inverse_transform_std(T::TransformVariables.TransformTuple, y, std) = std ./ _transform_jacobian(T, y)

"""
    inverse_transform_variance(T, y, var)

covariance matrix of the transformed parameters from that of the estimated parameters `var`, at
the point `y` (transformed coordinates), by the delta method.
"""
function inverse_transform_variance(T::TransformVariables.TransformTuple, y, var)
    J = 1 ./ _transform_jacobian(T, y)
    return J .* var .* J'
end

function find(names::Vector, s)
    for (i, n) in enumerate(names)
        if n == s
            return i
        end
    end
end

has_posterior_mode(context) = length(context.work.estimated_parameters.posterior_mode)>0

function mcmc_diagnostics(chains, context, names)
    indices = [find(context.work.estimated_parameters.name, e) for e in names]
    iterations, column_nbr = size(chains.value.data)
    prior_pdfs = []
    n_plots = length(indices)
    posterior_pdfs = []
    posterior_x_axes = []
    prior_x_axes = []
    transformation = Dynare.DSGETransformation(context.work.estimated_parameters)
    transformed_data = Matrix{Float64}(undef, iterations, column_nbr - 1)
    
    for it in 1:iterations
        @views transformed_data[it, :] .= TransformVariables.transform(transformation, chains.value.data[it, 1:end-1])
    end
    
    for i in indices
        U = kde(transformed_data[:, i])
        prior = context.work.estimated_parameters.prior[i]
        m, v = mean(prior), var(prior)
        prior_x_axis = LinRange(m-15*v, m+15*v, length(U.x))
        prior_pdf = [pdf(prior, e) for e in prior_x_axis]
        push!(posterior_pdfs, U.density*(U.x[2] - U.x[1]))
        push!(posterior_x_axes, U.x)
        push!(prior_pdfs, prior_pdf/sum(prior_pdf))
        push!(prior_x_axes, prior_x_axis)
    end

    posterior_pdfs = hcat(posterior_pdfs...)
    posterior_x_axes = hcat(posterior_x_axes...)
    prior_pdfs = hcat(prior_pdfs...)
    prior_x_axes = hcat(prior_x_axes...)
    names = hcat(names...)

    f = Plots.plot(posterior_x_axes, posterior_pdfs, layout=n_plots, linecolor=:darkblue, legend=false, linewidth=3)
    plot!(f, prior_x_axes, prior_pdfs, layout=n_plots, title=names, linecolor=:darkgrey, legend=false, linewidth=3)
    if has_posterior_mode(context)
        posterior_modes = [context.work.estimated_parameters.posterior_mode[i] for i in indices]
        Plots.plot!(f, hcat(posterior_modes...), layout=n_plots, seriestype=:vline, line=(:dot,3), linecolor=:green, legend=false, linewidth=3)
    end
    f
end

function transform_chains!(chains, t, posterior_density)
    y = chains.value.data
    nparams = size(y, 2) - 1
    tmp = Vector{Float64}(undef, size(y, 1))
    for i in axes(y, 3)
        for j in axes(y, 1)
            @views vj1 = y[j, 1:nparams, i]  
            @views vj2 = y[j, nparams + 1, i]  
            tparam, dp = TransformVariables.transform_and_logjac(t, vj1)
            @views vj1 .= tparam
            y[j, nparams + 1, i] -= dp
        end          
    end
end 

function log_result(result)
    io = IOBuffer()
    show(io, "text/plain", result)
    @info String(take!(io))
end
