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
include("simplex.jl")
include("solvopt.jl")
include("simulated_annealing.jl")
include("mcmc.jl")
include("hessian.jl")
include("mode_file.jl")
include("model_comparison.jl")
include("heteroskedastic.jl")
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
    nograph::Bool = false      # no graphs (prior and posterior densities, smoother; posterior_graphs.jl)
    plot_priors::Bool = true
    graph_format::Vector{String} = ["eps"]  # eps, pdf, fig, none (eps and fig saved as PNG)
    posterior_nograph::Bool = false   # no graphs of bayesian_irf and the posterior smoother (posterior_graphs2.jl)
    posterior_kernel_density::Bool = true  # no_posterior_kernel_density: false (Dynare.jl computes no such density)
    smoother::Bool = false
    filter_step_ahead::Vector{Int} = Int[]
    smoothed_state_uncertainty::Bool = false
    prior_trunc::Float64 = 0.0        # probability cut from each tail of the priors for the bounds of the parameters
    presample::Int = 0                # observations filtered but left out of the likelihood
    lik_init::Int = 1                 # 1: unconditional variance, 2: Harvey_scale_factor * I, 3: diffuse filter, 4: Riccati, 5: 2 on the unit roots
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
    # mh_tune_jscale (target acceptance rate), mh_tune_guess (NaN: 2.38/sqrt(npar))
    mh_tune_jscale::Bool = false
    mh_tune_target::Float64 = 0.33
    mh_tune_guess::Float64 = NaN
    load_mh_file::Bool = false        # continue the MCMC of the previous run (<model>/metropolis)
    frequentist_smoother::Bool = true # the classical smoother where the posterior smoother doesn't run
    mh_recover::Bool = false          # complete an interrupted MCMC
    # the posterior sampler and its options as the preprocessor writes them (slice_sampler.jl)
    posterior_sampling_method::String = "random_walk_metropolis_hastings"
    posterior_sampler_options::String = ""
    # posterior analyses after the MCMC
    sub_draws::Int = -1               # -1: min(posterior_max_subsample_draws, kept draws)
    posterior_max_subsample_draws::Int = 1200
    bayesian_irf::Bool = false
    irf::Int = 40
    relative_irf::Bool = false
    irf_shocks::Vector{String} = String[]
    irf_plot_threshold::Float64 = 1e-10   # the posterior IRF graphs (posterior_graphs2.jl)
    moments_varendo::Bool = false
    ar::Int = 5
    conditional_variance_decomposition::Vector{Int} = Int[]
    contemporaneous_correlation::Bool = false
    # stochastic singularity in the first period: a message, not an error (initial_estimation_checks.jl)
    no_init_estimation_check_first_obs::Bool = false
    nodecomposition::Bool = false
    # Kalman filter options (MATLAB's defaults; src/estimation/likelihood.jl)
    kalman_algo::Int = 0
    diffuse_filter::Bool = false
    use_univariate_filters_if_singularity_is_detected::Bool = true
    kalman_tol::Float64 = 1e-10
    diffuse_kalman_tol::Float64 = 1e-6
    heteroskedastic_filter::Bool = false  # the heteroskedastic_shocks blocks (heteroskedastic.jl)
    # analytic gradient and Hessian of the mode search (analytic_derivation.jl)
    analytic_derivation::Bool = false
    analytic_derivation_mode::Int = 0     # not an option of the command in Dynare 7.2 (options_.analytic_derivation_mode)
    dsge_var::Bool = false            # a DSGE-VAR (dsge_var.jl); its weight is the parameter dsge_prior_weight
    dsge_varlag::Int = 4
    # MCMC convergence diagnostics (src/estimation/mcmc_diagnostics.jl)
    nodiagnostic::Bool = false
    taper_steps::Vector{Int} = [4, 8, 15]
    geweke_interval::Vector{Float64} = [0.2, 0.5]
    raftery_lewis_diagnostics::Bool = false
    raftery_lewis_qrs::Vector{Float64} = [0.025, 0.005, 0.95]
    brooks_gelman_plotrows::Int = 3
    # the mode search (estimation_steps.jl)
    additional_optimizer_steps::Vector{Int} = Int[]   # optimizers run after mode_compute, each from the end of the one before
    silent_optimizer::Bool = false        # the optimizers print nothing
    cova_compute::Bool = true             # the Hessian after the search
    huge_number::Float64 = 1e7            # in the place of infinite bounds (simulated annealing)
    # the variables and the folder of the results (estimation_steps.jl)
    endo_vars::String = ""                # consider_all_endogenous, consider_all_endogenous_and_auxiliary, consider_only_observed
    selected_variables_only::Bool = false # the classical smoother's results for the variables listed after the command only
    dirname::String = ""                  # the folder of the results in the place of the model's name
    # the MCMC from the results of a previous one (mcmc_restart.jl)
    mh_initialize_from_previous_mcmc::Bool = false
    mh_initialize_from_previous_mcmc_directory::String = ""
    mh_initialize_from_previous_mcmc_record::String = ""
    mh_initialize_from_previous_mcmc_prior::String = ""
    load_results_after_load_mh::Bool = false
    mh_posterior_mode_estimation::Bool = false
    endogenous_prior::Bool = false        # the variances of the observed variables in the prior (endogenous_prior.jl)
    # the order of approximation, with a nonlinear filter above 1, whose options are the preprocessor's (nonlinear_filters/options.jl)
    order::Int = 1
    particle::Dict{String, Any} = Dict{String, Any}()
    pruning::Bool = false
end

# bayesian_irf, moments_varendo, sub_draws and the MCMC part of the estimation command (after
# EstimationOptions, which it uses)
include("posterior_analysis.jl")
# the samplers hssmc, dsmh and dime_mcmc
include("smc_samplers.jl")
include("hssmc.jl")
include("dsmh.jl")
include("dime.jl")
include("estimation_steps.jl")
include("mcmc_restart.jl")
include("recursive_estimation.jl")
include("initial_estimation_checks.jl")

# The options of the estimation command that Dynare.jl supports: the preprocessor's JSON name and
# the EstimationOptions field (nothing: accepted, no field).
const ESTIMATION_OPTIONS = Dict(
    "datafile" => :datafile,
    "first_obs" => :first_obs,
    "nobs" => :nobs,
    "plot_priors" => :plot_priors,
    "nograph" => :nograph,
    "nodiagnostic" => :nodiagnostic,
    "order" => :order,                   # 1, or 2 and 3 with a nonlinear filter (nonlinear_filters/), whose options particle.* are read together
    "pruning" => :pruning,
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
    "prior_trunc" => :prior_trunc,
    "presample" => :presample,
    "lik_init" => :lik_init,
    "prefilter" => :prefilter,
    "optim_opt" => :optim,
    "nodisplay" => :nodisplay,
    # the graphs (src/estimation/posterior_graphs.jl)
    "graph_format" => :graph_format,
    "no_graph.posterior" => :posterior_nograph,
    "estimation.moments_posterior_density.indicator" => :posterior_kernel_density,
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
    # consider_all_endogenous, consider_all_endogenous_and_auxiliary, consider_only_observed (estimation_variables)
    "endo_vars_for_moment_computations_in_estimation" => :endo_vars,
    # phase 1 step 3 (2026-12-21): MCMC options and the posterior analyses
    "mh_tune_jscale.status" => :mh_tune_jscale,
    "mh_tune_jscale.target" => :mh_tune_target,
    "mh_tune_jscale.guess" => :mh_tune_guess,
    "load_mh_file" => :load_mh_file,
    "frequentist_smoother" => :frequentist_smoother,
    "mh_recover" => :mh_recover,
    "posterior_sampler_options.posterior_sampling_method" => :posterior_sampling_method,
    "posterior_sampler_options.sampling_opt" => :posterior_sampler_options,
    "sub_draws" => :sub_draws,
    "posterior_max_subsample_draws" => :posterior_max_subsample_draws,
    "bayesian_irf" => :bayesian_irf,
    "irf" => :irf,
    "relative_irf" => :relative_irf,
    "irf_shocks" => :irf_shocks,
    "impulse_responses.plot_threshold" => :irf_plot_threshold,
    "moments_varendo" => :moments_varendo,
    "ar" => :ar,
    "conditional_variance_decomposition" => :conditional_variance_decomposition,
    "contemporaneous_correlation" => :contemporaneous_correlation,
    "nodecomposition" => :nodecomposition,
    "no_init_estimation_check_first_obs" => :no_init_estimation_check_first_obs,
    # Kalman filter options (2026-12-21, src/estimation/likelihood.jl)
    "kalman_algo" => :kalman_algo,
    "diffuse_filter" => :diffuse_filter,
    "use_univariate_filters_if_singularity_is_detected" => :use_univariate_filters_if_singularity_is_detected,
    "kalman_tol" => :kalman_tol,
    "diffuse_kalman_tol" => :diffuse_kalman_tol,
    "heteroskedastic_filter" => :heteroskedastic_filter,
    "analytic_derivation" => :analytic_derivation,
    "analytic_derivation_mode" => :analytic_derivation_mode,
    # DSGE-VAR (dsge_var.jl); the preprocessor gives the weight to the parameter dsge_prior_weight
    "dsge_var" => :dsge_var,
    "dsge_varlag" => :dsge_varlag,
    # MCMC convergence diagnostics (src/estimation/mcmc_diagnostics.jl)
    "convergence.geweke.taper_steps" => :taper_steps,
    "convergence.geweke.geweke_interval" => :geweke_interval,
    "convergence.rafterylewis.indicator" => :raftery_lewis_diagnostics,
    "convergence.rafterylewis.qrs" => :raftery_lewis_qrs,
    "convergence.brooksgelman.plotrows" => :brooks_gelman_plotrows,
    # the mode search and the results (estimation_steps.jl)
    "additional_optimizer_steps" => :additional_optimizer_steps,
    "silent_optimizer" => :silent_optimizer,
    "cova_compute" => :cova_compute,
    "huge_number" => :huge_number,
    "selected_variables_only" => :selected_variables_only,
    "dirname" => :dirname,
    # the MCMC from the results of a previous one (mcmc_restart.jl)
    "mh_initialize_from_previous_mcmc.status" => :mh_initialize_from_previous_mcmc,
    "mh_initialize_from_previous_mcmc.directory" => :mh_initialize_from_previous_mcmc_directory,
    "mh_initialize_from_previous_mcmc.record" => :mh_initialize_from_previous_mcmc_record,
    "mh_initialize_from_previous_mcmc.prior" => :mh_initialize_from_previous_mcmc_prior,
    "load_results_after_load_mh" => :load_results_after_load_mh,
    "mh_posterior_mode_estimation" => :mh_posterior_mode_estimation,
    "endogenous_prior" => :endogenous_prior,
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
    "mh_tune_jscale.status" => "mh_tune_jscale",
    "mh_tune_jscale.target" => "mh_tune_jscale",
    "mh_tune_jscale.guess" => "mh_tune_guess",
    "impulse_responses.plot_threshold" => "irf_plot_threshold",
    "convergence.geweke.taper_steps" => "taper_steps",
    "convergence.geweke.geweke_interval" => "geweke_interval",
    "convergence.rafterylewis.indicator" => "raftery_lewis_diagnostics",
    "convergence.rafterylewis.qrs" => "raftery_lewis_qrs",
    "convergence.brooksgelman.plotrows" => "brooks_gelman_plotrows",
    "estimation.moments_posterior_density.indicator" => "no_posterior_kernel_density",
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
        if startswith(k, "particle.")
            get!(new_options, "particle", Dict{String, Any}())[k] = v
            continue
        end
        if !haskey(ESTIMATION_OPTIONS, k)
            error("estimation: option $(get(ESTIMATION_OPTION_NAMES, k, k)) is not supported yet")
        end
        if k in ("first_obs", "nobs")
            # several values ask for one estimation for each (recursive_estimation!), whose options have one
            v isa AbstractVector && length(v) > 1 &&
                error("estimation: $k = [$(first(v)):$(last(v))] (recursive estimation): one estimation has one value")
            v = v isa AbstractVector ? only(v) : v
        elseif k == "order"
            v == 0 && error("Estimation:: The order of the Taylor approximation cannot be 0!")
        elseif k == "mode_compute"
            v isa Integer || error("estimation: mode_compute = $v (a user-defined optimizer) is not supported yet")
        elseif k == "additional_optimizer_steps"
            v = [estimation_optimizer(a, "additional_optimizer_steps") for a in (v isa AbstractVector ? v : [v])]
        elseif k == "cova_compute"
            v in (0, 1) || error("estimation: cova_compute must be 0 or 1")
            v = v == 1
        elseif k == "huge_number"
            (v isa Real && v > 0) || error("estimation: huge_number must be positive")
            v = Float64(v)
        elseif k == "plot_priors"
            v = v != 0
        elseif k == "graph_format"
            v = String.(v isa AbstractDict ? v["symbol_list"] : v isa AbstractVector ? v : [v])
            for f in v
                f in ("eps", "pdf", "fig", "none") ||
                    error("estimation: graph_format = $f: the formats are eps, pdf, fig and none")
            end
        elseif k in ("no_graph.posterior", "estimation.moments_posterior_density.indicator")
            v = v != false && v != 0
        elseif k == "filter_step_ahead"
            v = collect(Int, v isa AbstractVector ? v : [v])
        elseif k == "lik_init"
            v in 1:5 || error("estimation: lik_init = $v: unknown initialization of the Kalman filter (1 to 5)")
        elseif k == "kalman_algo"
            v in 0:4 || error("estimation: kalman_algo = $v is not supported yet")
        elseif k in ("diffuse_filter", "use_univariate_filters_if_singularity_is_detected", "heteroskedastic_filter", "analytic_derivation")
            v = v != false && v != 0
        elseif k == "prefilter"
            v in (0, 1) || error("estimation: prefilter must be 0 or 1")
        elseif k in ("loglinear", "logdata", "filtered_vars", "filter_covariance", "filter_decomposition", "mode_check.status",
                     "frequentist_smoother")
            v = v != false && v != 0
        elseif k == "mode_check.symmetric_plots"
            v = v != 0
        elseif k == "mode_check.number_of_points"
            (v isa Integer && v > 0) || error("estimation: mode_check_number_of_points must be a positive integer")
        elseif k == "mode_check.neighbourhood_size"
            (v isa Real && v > 0) || error("estimation: mode_check_neighbourhood_size must be positive")
        elseif k == "prior_trunc"
            v = Float64(v)
        elseif k == "presample"
            (v isa Integer && v >= 0) || error("estimation: presample must be a nonnegative integer")
        elseif k in ("mh_tune_jscale.status", "load_mh_file", "mh_recover", "bayesian_irf", "relative_irf",
                     "moments_varendo", "contemporaneous_correlation", "nodecomposition",
                     "no_init_estimation_check_first_obs", "silent_optimizer", "selected_variables_only",
                     "mh_initialize_from_previous_mcmc.status", "load_results_after_load_mh", "mh_posterior_mode_estimation",
                     "endogenous_prior", "pruning")
            v = v != false && v != 0
        elseif k == "mh_tune_jscale.target"
            (v isa Real && 0 < v < 1) || error("estimation: mh_tune_jscale must be in (0, 1)")
        elseif k == "mh_tune_jscale.guess"
            (v isa Real && v > 0) || error("estimation: mh_tune_guess must be positive")
        elseif k in ("sub_draws", "irf", "ar")
            (v isa Integer && v >= 0) || error("estimation: $(k) must be a nonnegative integer")
        elseif k == "posterior_max_subsample_draws"
            (v isa Integer && v > 0) || error("estimation: posterior_max_subsample_draws must be a positive integer")
        elseif k == "irf_shocks"
            v = String.(v isa AbstractDict ? v["symbol_list"] : v)
        elseif k == "conditional_variance_decomposition"
            v = collect(Int, v isa AbstractVector ? v : [v])
        elseif k == "dsge_var"
            v = true      # a number, or "NaN" for an estimated weight
        elseif k == "dsge_varlag"
            (v isa Integer && v >= 0) || error("estimation: dsge_varlag must be a nonnegative integer")
        elseif k in ("nodiagnostic", "convergence.rafterylewis.indicator")
            v = v != false && v != 0
        elseif k == "convergence.geweke.taper_steps"
            v = v isa AbstractVector ? v : [v]
            all(t -> t isa Real && isinteger(t) && 1 <= t <= 100, v) ||
                error("estimation: taper_steps must be integers from 1 to 100")
            v = collect(Int, v)
        elseif k in ("convergence.geweke.geweke_interval", "convergence.rafterylewis.qrs")
            # invalid values: MATLAB's message and its defaults when the diagnostics run
            v = collect(Float64, v isa AbstractVector ? v : [v])
        elseif k == "convergence.brooksgelman.plotrows"
            (v isa Integer && v > 0) || error("estimation: brooks_gelman_plotrows must be a positive integer")
        elseif k == "endo_vars_for_moment_computations_in_estimation"
            v in ("all_endogenous_variables", "all_endogenous_and_auxiliary_variables", "only_observed_variables") ||
                error("estimation: Unknown option (endo_vars_for_moment_computations_in_estimation = $v)")
        end
        f = ESTIMATION_OPTIONS[k]
        f === nothing || (new_options[String(f)] = v)
    end
    return new_options
end

"""
    estimation!(context, field; cmaes_rng = Random.default_rng())

The `estimation` command. With several values of `nobs` (recursive estimation) or of `first_obs` (rolling window), one
estimation for each ([`recursive_estimation!`](@ref)); otherwise [`estimation_run!`](@ref). `cmaes_rng`: the source of the draws
of `mode_compute = 9` ([`posterior_mode_cmaes!`](@ref)); the parity tests give MATLAB's.
"""
function estimation!(context, field::Dict{String, Any}; cmaes_rng = Random.default_rng())
    several(k) = (v = get(field["options"], k, nothing); v isa AbstractVector && length(v) > 1)
    several("nobs") || several("first_obs") || return estimation_run!(context, field; cmaes_rng = cmaes_rng)
    return recursive_estimation!(context, field; cmaes_rng = cmaes_rng)
end

"""
    estimation_run!(context, field; cmaes_rng = Random.default_rng(), start = nothing)

One estimation (matlab/estimation/dynare_estimation_1.m, Dynare 7.2), its results in the folder of the option `dirname`
([`with_results_folder`](@ref)). `start`: the starting point of the mode search (Dynare.jl's order), as a mode file gives it, for the
recursive estimation.
"""
function estimation_run!(context, field::Dict{String, Any}; cmaes_rng = Random.default_rng(), start = nothing)
    occbin_fast_kalman_filter_check(context, field["options"])
    opt = translate_estimation_options(field["options"])
    # options_.dirname and options_.huge_number persist, as in MATLAB
    opt["dirname"] = context.workspaces[:estimation_dirname] = get(opt, "dirname", get(context.workspaces, :estimation_dirname, ""))
    opt["huge_number"] = context.workspaces[:huge_number] = get(opt, "huge_number", current_huge_number(context))
    return with_results_folder(context, opt["dirname"]) do
        try
            estimation_run!(context, field, opt; cmaes_rng = cmaes_rng, start = start)
        finally
            # the lik_init that nonlinear_estimation_options sets doesn't stay for the commands after
            get(opt, "order", 1) > 1 && (context.work.likelihood = with_fields(context.work.likelihood; lik_init = 1))
        end
    end
end

function estimation_run!(context, field::Dict{String, Any}, opt::Dict{String, Any}; cmaes_rng = Random.default_rng(), start = nothing)
    dsge_var_options!(context, opt, field["options"])
    # dynare_estimation_init.m: filtered_vars implies filter_step_ahead = 1 (and filter_step_ahead
    # implies filtered_vars)
    get(opt, "filtered_vars", false) && isempty(get(opt, "filter_step_ahead", Int[])) && (opt["filter_step_ahead"] = [1])
    # MATLAB's options_.nograph and nodisplay persist from the commands before (posterior_graphs2.jl)
    persistent_graph_options(context).nograph && (opt["nograph"] = true)
    persistent_graph_options(context).nodisplay && (opt["nodisplay"] = true)
    # and options_.prior_trunc (generalized_priors.jl: mode_search_bounds, mcmc_prior_bounds)
    opt["prior_trunc"] = context.workspaces[:prior_trunc] = get(opt, "prior_trunc", current_prior_trunc(context))
    # the posterior sampler (slice_sampler.jl)
    sampler = posterior_sampler_options(get(opt, "posterior_sampling_method", "random_walk_metropolis_hastings"),
                                        get(opt, "posterior_sampler_options", ""))
    smc = sampler isa SMCSamplerOptions      # smc_samplers.jl
    if smc
        smc_estimation_options!(context, opt, sampler)
    elseif sampler isa SliceOptions
        # dynare_estimation_init.m
        if opt["prior_trunc"] == 0
            println("\ndynare_estimation_init: slice requires bounded support. Setting options_.prior_trunc=1e-10.")
            opt["prior_trunc"] = context.workspaces[:prior_trunc] = 1e-10
        end
        # dynare_estimation_1.m
        if get(opt, "mh_tune_jscale", false)
            @warn "mh_tune_jscale is only available with Random Walk Metropolis Hastings!"
            opt["mh_tune_jscale"] = false
        end
    elseif sampler isa RWMHOptions && !isempty(sampler.scale_file)
        opt["mcmc_jscale"] = read_scale_file(sampler.scale_file, model_folder(context))
    end
    # the sample of the data command in the place of datafile, first_obs and nobs (data.jl); the initial observations of
    # a DSGE-VAR
    dsge_var_data_options!(context, opt)
    estimation_m_datafile!(context, opt)
    ff = NamedTuple{Tuple(Symbol.(keys(opt)))}(values(opt))
    options = EstimationOptions(; ff...)
    options = online_estimation_options(context, options, sampler)
    check_posterior_sampler(sampler, options)
    # the slice sampler starts from the prior: no mode search, whatever mode_compute is
    slice_alone = slice_runs_alone(sampler, options)
    # mh_posterior_mode_estimation: neither mode search nor mode file, the MCMC starts from the prior and gives the mode
    # (check_posterior_sampler_options.m sets the option to false with the slice sampler)
    mcmc_mode = options.mh_posterior_mode_estimation && !(sampler isa SliceOptions)
    prior_start = slice_alone || mcmc_mode
    prior_start || estimation_optimizer(options.mode_compute, "mode_compute")
    options = nonlinear_estimation_options(context, options; prior_start = prior_start)
    check_estimation_steps(context, options, sampler; prior_start = prior_start)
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
    # dynare_estimation_init.m: the variances of the shocks in each period of the sample (heteroskedastic.jl)
    estimation_heteroskedastic_filter!(context, options, nobs)
    options.presample < nobs ||
        error("estimation: presample = $(options.presample) leaves no observation for the likelihood ($nobs observations)")
    occbin = !isempty(context.work.occbin.constraints)
    # as MATLAB's options_ (used by every likelihood and smoother evaluation that follows, and seen
    # by the commands after the estimation); check_likelihood_options normalises them as
    # dynare_estimation_init.m (diffuse_filter or kalman_algo 3, 4 imply lik_init = 3)
    likelihood_options = check_likelihood_options(
        LikelihoodOptions(presample = options.presample, lik_init = options.lik_init,
                          loglinear = options.loglinear, prefilter = options.prefilter,
                          kalman_algo = occbin_kalman_algo(context, options), diffuse_filter = options.diffuse_filter,
                          use_univariate_filters_if_singularity_is_detected = options.use_univariate_filters_if_singularity_is_detected,
                          kalman_tol = options.kalman_tol, diffuse_kalman_tol = options.diffuse_kalman_tol,
                          # not an option of the estimation command (nor of MATLAB's): the value set
                          # in context.work.likelihood before the command is kept
                          riccati_tol = context.work.likelihood.riccati_tol))
    # OccBin: the likelihoods and the piecewise smoother take presample, lik_init and kalman_algo from
    # context.work.likelihood (src/occbin/diffuse.jl); kalman_algo 2 and 4 are MATLAB's error with the piecewise
    # Kalman filter (in initial_estimation_checks). The forecast option (without an MCMC) is the linear forecast from the
    # last smoothed values, also with OccBin constraints (+forecasts/run.m), whatever lik_init is
    # the diffuse filter (lik_init = 3): the likelihood and the classical smoother (MATLAB's
    # diffuse smoother in DsgeSmoother.m, diffuse_estimation_smoother) are ported; not what
    # follows, nor the smoother after an MCMC
    if likelihood_options.lik_init == 3 && !occbin
        diffuse = "the diffuse filter (lik_init = 3, diffuse_filter, kalman_algo = 3 or 4)"
        mcmc = options.mcmc_replic > 0 && !mcmc_mode && (slice_alone || !(options.mode_compute == 0 && isempty(options.mode_file)))
        mcmc && (options.smoother || !isempty(options.filter_step_ahead)) &&
            error("estimation: the smoother after an MCMC (smoother or filter_step_ahead with mh_replic > 0) with $diffuse is not supported yet")
        options.forecast > 0 && error("estimation: the forecast option with $diffuse is not supported yet")
        options.moments_varendo && error("estimation: moments_varendo with $diffuse is not supported yet")
        options.smoother_redux && error("estimation: smoother_redux with $diffuse is not supported yet")
        (options.filter_covariance || options.filter_decomposition || options.smoothed_state_uncertainty) &&
            error("estimation: filter_covariance, filter_decomposition and smoothed_state_uncertainty with $diffuse are not supported yet")
        (options.loglinear || options.prefilter == 1) &&
            error("estimation: loglinear and prefilter = 1 with $diffuse are not supported yet")
    end
    estimation_check_data_options(context, options; slice_alone = slice_alone, mcmc_mode = mcmc_mode)
    # nodisplay: graphs are saved but not displayed (MATLAB's options_.nodisplay)
    options.nodisplay && (GRAPH_DISPLAY[] = false)
    context.work.likelihood = likelihood_options
    # options_.smoothed_state_uncertainty, for a calib_smoother command that follows (evaluate_smoother!)
    context.workspaces[:smoothed_state_uncertainty] = options.smoothed_state_uncertainty
    # makedataset.m: the logarithm of the data (loglinear without logdata), then, with prefilter = 1,
    # the data less their mean (taken after the logarithm; dataset_info.descriptive.mean is the
    # constant of the observed variables in the smoother's results)
    options.loglinear && !options.logdata && log_observations!(observations)
    data_mean = options.prefilter == 1 ? demean_observations!(observations) : nothing
    # with dsge_var, the observations with the moments of the VAR: the methods for this type give its likelihood (dsge_var.jl)
    observations = dsge_var_sample(context, options, observations)
    observations = endogenous_prior_sample(context, options, observations)
    # with order > 1, the observations with the options of the nonlinear filter, whose methods give its likelihood (nonlinear_filters/)
    observations = nonlinear_sample(context, options, observations)
    estimated_parameters = context.work.estimated_parameters
    # forecast option: after the classical smoother (src/forecast.jl), or per posterior draw after
    # an MCMC (oo_.PointForecast, oo_.MeanForecast: posterior_smoother.jl)
    forecast_var_list = estimation_variables(context, options, String.(get(field, "symbol_list", String[])))
    initial_parameter_values = get_initial_value_or_mean(context = context)
    # the optimizers and their optim keys (dynare_minimize_objective.m); MATLAB ignores optim and additional_optimizer_steps with
    # mode_compute = 0
    searches = prior_start || options.mode_compute == 0 ? [] :
               [estimation_optimizer_options(k, options, length(context.work.estimated_parameters)) for k in vcat(options.mode_compute, options.additional_optimizer_steps)]
    mode_file_covariance = nothing
    if start !== nothing && options.mode_compute != 0 && !prior_start
        # recursive estimation: the mode of the first sample (dynare_estimation.m sets options_.mode_file to its file)
        initial_parameter_values = collect(Float64, start)
    elseif !isempty(options.mode_file) && !mcmc_mode
        # as MATLAB's dynare_estimation_init.m: the mode file gives the mode (mode_compute = 0) or
        # the starting point of the mode search
        # in MATLAB's order of the estimated parameters, as the names are compared
        path = resolve_mode_file(options.mode_file, model_folder(context))
        perm = matlab_parameter_order(estimated_parameters)
        iperm = invperm(perm)
        names = matlab_parameter_name.(get_parameter_names(estimated_parameters))
        x, invhess = check_mode_file(initial_parameter_values[perm], names[perm], estimation_mode_file(path, options),
                                     options.mode_compute; display = options.display)
        initial_parameter_values = x[iperm]
        mode_file_covariance = invhess === nothing ? nothing : invhess[iperm, iperm]
    end
    set_estimated_parameters!(context, initial_parameter_values)
    options.prefilter == 1 && prefilter_check(context, varobs, options.loglinear)
    # dynare_estimation_init.m (check_prior_bounds) and initial_estimation_checks.m (called by
    # dynare_estimation_1.m:164): MATLAB stops when the starting point (initial values or mode
    # file) is outside the bounds, has an infinite prior density or a failed likelihood, whatever
    # mode_compute is (PYDYNARE_TRIAGE.md #977)
    initial_estimation_checks(context, initial_parameter_values, observations, varobs; options = options)
    set_analytic_derivation!(context, options, initial_parameter_values, observations)
    previous_smoother = results.estimation.smoother
    # MATLAB says so at the end of initial_estimation_checks.m
    !isempty(options.conditional_variance_decomposition) && !options.moments_varendo &&
        println("The conditional_variance_decomposition-option will be ignored. You need to set moments_varendo")
    # the graphs (posterior_graphs.jl): the options trace_plot and mh_autocorrelation_function use
    # afterwards, the prior densities (MATLAB: dynare_estimation_init.m)
    estimation_graph_setup!(context, options)
    options.plot_priors && !options.nograph && plot_priors(context = context, formats = options.graph_format)
    # the online filter in the place of the mode search and the MCMC (nonlinear_filters/online.jl)
    sampler isa OnlineOptions &&
        return online_estimation!(context, initial_parameter_values, observations, varobs, sampler, options, forecast_var_list; observed_constant = data_mean)
    if options.mode_compute == 0 && isempty(options.mode_file) && !prior_start && options.order == 1
        # as MATLAB Dynare 7.2 (matlab/estimation/dynare_estimation_1.m): without a mode search or a
        # mode file, the estimation command runs the smoother at the initial values if asked, and
        # stops there (no MCMC)
        options.smoother && estimation_smoother!(context, initial_parameter_values, observations, varobs, options;
                                                 observed_constant = data_mean)
        options.smoother && options.forecast > 0 &&
            estimation_forecast!(context, options.forecast, options.conf_sig, forecast_var_list)
        options.smoother && select_smoother_variables!(context, options, forecast_var_list, previous_smoother)
        (options.mcmc_replic > 0 || options.load_mh_file || options.mh_recover) &&
            @info "estimation: no MCMC with mode_compute = 0 and no mode_file (as in MATLAB Dynare)"
        options.mode_check &&
            @info "estimation: no mode_check with mode_compute = 0 and no mode_file (as in MATLAB Dynare)"
        return nothing
    end
    mode = mode_covariance = nothing
    if prior_start
        mode, mode_covariance = slice_start(context)
        mcmc_mode && clear_posterior_mode!(results.estimation)
    elseif !isempty(searches)
        mode, tstdh, mode_covariance = estimation_mode_search!(context, searches, initial_parameter_values, observations, varobs, options;
                                                               cmaes_rng = cmaes_rng)
        estimation_result_table(
            get_parameter_names(estimated_parameters),
            mode,
            tstdh,
            "Posterior mode"
        )
        options.display && options.cova_compute && @printf("Log data density [Laplace approximation] is %f.\n",
                                                           results.estimation.marginal_density["LaplaceApproximation"])
    end

    # with order > 1, mode_compute = 0 and no mode file, MATLAB takes the initial values for the mode (without Hessian) and goes on to the MCMC
    initial_mode = options.order > 1 && options.mode_compute == 0 && isempty(options.mode_file) && !prior_start
    if initial_mode || options.mode_compute == 0 && mode_file_covariance !== nothing && !prior_start && !options.cova_compute
        (mode, tstdh, mode_covariance) = store_mode_without_hessian!(context, initial_parameter_values)
        estimation_result_table(get_parameter_names(estimated_parameters), mode, tstdh, "Posterior mode")
    elseif options.mode_compute == 0 && mode_file_covariance !== nothing && !prior_start
        (mode, tstdh, mode_covariance) = posterior_mode_from_file!(context, initial_parameter_values,
                                                                    mode_file_covariance, observations, varobs)
        estimation_result_table(get_parameter_names(estimated_parameters), mode, tstdh, "Posterior mode")
        options.display && @printf("Log data density [Laplace approximation] is %f.\n",
                                   results.estimation.marginal_density["LaplaceApproximation"])
    end

    mode === nothing || prior_start || store_dsge_var_mode!(context, mode, observations, varobs)

    # mode_check plots (dynare_estimation_1.m: after the mode search or at the mode file's point)
    mode_check_runs = options.mode_check && !prior_start     # MATLAB makes none without a mode
    mode_check_runs && mode === nothing &&
        error("estimation: mode_check needs a posterior mode: a mode search (mode_compute > 0) or a mode_file with the Hessian at the mode")
    if mode_check_runs
        results.estimation.mode_check = mode_check(context, mode, observations, varobs;
                                                    neighbourhood_size = options.mode_check_neighbourhood_size,
                                                    symmetric_plots = options.mode_check_symmetric_plots,
                                                    number_of_points = options.mode_check_number_of_points,
                                                    display = options.display)
        options.nograph || plot_mode_check(results.estimation.mode_check; context = context, formats = options.graph_format)
    end

    # the MCMC (mh_replic > 0, or the draws of a previous run with load_mh_file) and the posterior
    # analyses (dynare_estimation_1.m)
    mcmc = options.mcmc_replic > 0 || options.load_mh_file || options.mh_recover
    results.estimation.convergence = nothing
    delete!(context.workspaces, :smc_sampler)
    if smc
        estimation_smc!(context, observations, varobs, sampler, options, forecast_var_list)
    elseif mcmc
        context.workspaces[:posterior_sampler] = sampler
        try
            loaded = estimation_mcmc!(context, observations, varobs, mode, mode_covariance, options, forecast_var_list; mcmc_mode = mcmc_mode)
            if mcmc_mode
                # dynare_estimation_1.m returns there: neither posterior statistics nor smoother
                set_estimated_parameters!(context, initial_parameter_values)
                return nothing
            end
            plot_dsge_var_irf!(context, observations, options)
            # MCMC convergence diagnostics (dynare_estimation_1.m: before the posterior statistics, here after)
            if options.nodiagnostic
                # none
            elseif loaded !== nothing && loaded.convergence !== nothing
                results.estimation.convergence = loaded.convergence
            else
                estimation_mcmc_diagnostics!(context, options)
            end
            loaded === nothing && save_mcmc_results(context)
        finally
            delete!(context.workspaces, :posterior_sampler)
        end
    end
    # as MATLAB (dynare_estimation_1.m; frequentist_smoother, true by default): the classical
    # smoother at the mode, or at the posterior mean after an MCMC; not after an MCMC with the
    # smoother option (the posterior smoother then ran: "Bayesian smoother requested before:
    # nothing to do"), and not with frequentist_smoother = false
    θ = mcmc ? collect(Float64, estimated_parameters.posterior_mean) : mode
    if options.order > 1
        # dynare_estimation_1.m: no smoother, no forecast
        set_estimated_parameters!(context, θ)
        results.estimation.posterior_smoother = nothing
        return nothing
    end
    # with a sampler that starts from the prior (smc) MATLAB runs the classical smoother and forecast too, at the posterior mean (mh_replic is 0)
    if mcmc && options.smoother && !smc
        set_estimated_parameters!(context, θ)
    elseif !options.frequentist_smoother
        options.forecast > 0 && (!mcmc || smc) &&
            error("estimation: the forecast option needs the smoother, which frequentist_smoother = false turns off")
        set_estimated_parameters!(context, θ)
        smc || mcmc && (!isempty(options.filter_step_ahead) || options.forecast > 0) || (results.estimation.posterior_smoother = nothing)
    else
        s0 = results.estimation.smoother
        estimation_smoother!(context, θ, observations, varobs, options; observed_constant = data_mean)
        smc || mcmc && (!isempty(options.filter_step_ahead) || options.forecast > 0) || (results.estimation.posterior_smoother = nothing)
        # save_display_classical_smoother_results.m: the smoother's graphs (if it ran)
        results.estimation.smoother !== s0 &&
            plot_classical_smoother_results!(context, observations, data_mean, options)
    end
    # dynare_estimation_1.m: the classical forecast after the smoother, without MCMC
    options.forecast > 0 && (!mcmc || smc) &&
        estimation_forecast!(context, options.forecast, options.conf_sig, forecast_var_list)
    options.frequentist_smoother && !(mcmc && options.smoother && !smc) && select_smoother_variables!(context, options, forecast_var_list, previous_smoother)
    return nothing
end

"""
    estimation_check_data_options(context, options; slice_alone = false, mcmc_mode = false)

The combinations of `prefilter`, `loglinear`, `logdata`, `filter_covariance`,
`filter_decomposition` with other options and model features that MATLAB Dynare 7.2 rejects
(with its message) or that Dynare.jl doesn't support yet. `slice_alone`: see [`slice_runs_alone`](@ref).
`mcmc_mode`: with `mh_posterior_mode_estimation` nothing follows the MCMC.
"""
function estimation_check_data_options(context::Context, options::EstimationOptions; slice_alone::Bool = false,
                                       mcmc_mode::Bool = false)
    occbin = !isempty(context.work.occbin.constraints)
    # an MCMC runs (or a previous one is loaded): not with mode_compute = 0 and no mode_file
    mcmc = (options.mcmc_replic > 0 || options.load_mh_file || options.mh_recover) && !mcmc_mode &&
           (slice_alone || !(options.mode_compute == 0 && isempty(options.mode_file)))
    occbin && options.loglinear && error("estimation: loglinear is not supported yet with OccBin constraints")
    options.logdata && !options.loglinear &&
        @info "estimation: logdata has no effect without loglinear (as in MATLAB Dynare)"
    # the trend of the measurement equation (dsge_likelihood.m, DsgeSmoother.m: trend coefficients
    # times first_obs + t - 1, demeaned with prefilter = 1, added to log(ys) with loglinear) is not
    # ported for the estimation: its likelihood and smoother would remove the trend with the index
    # starting at 1 whatever first_obs is
    trends = context.modfileinfo.has_trends ||
             (haskey(context.workspaces, :observation_trends) && !isempty(context.workspaces[:observation_trends]))
    # with the diffuse filter (lik_init = 3) the likelihood and the smoother remove the trend
    # (compute_trend_coefficients.m)
    diffuse = !occbin && (options.lik_init == 3 || options.diffuse_filter || options.kalman_algo in (3, 4))
    trends && !diffuse &&
        error("estimation: models with deterministic or observation trends are not supported yet (except with the diffuse filter: diffuse_filter, lik_init = 3)")
    if options.loglinear || options.prefilter == 1
        what = options.loglinear ? "loglinear" : "prefilter = 1"
        # these commands of Dynare.jl work in levels and with the steady state as constant
        options.forecast > 0 && error("estimation: the forecast option with $what is not supported yet")
        mcmc && (options.smoother || !isempty(options.filter_step_ahead)) &&
            error("estimation: the smoother after an MCMC (smoother or filter_step_ahead with mh_replic > 0) with $what is not supported yet")
        mcmc && (options.bayesian_irf || options.moments_varendo) &&
            error("estimation: bayesian_irf and moments_varendo with $what are not supported yet")
    end
    if mcmc
        context.models[1].maximum_lag > 1 && options.forecast > 0 &&
            error("estimation: the forecast option after an MCMC with maximum_lag > 1 is not supported yet")
        options.mh_recover && options.mcmc_replic == 0 &&
            error("estimation: mh_recover needs mh_replic > 0 (the number of draws of the run to recover)")
    end
    # MATLAB stores no decomposition without k-step ahead forecasts (nk = 0); calib_smoother of
    # Dynare.jl raises this error too
    options.filter_decomposition && isempty(options.filter_step_ahead) &&
        error("estimation: filter_decomposition needs filter_step_ahead (or filtered_vars)")
    if options.filter_covariance || options.filter_decomposition
        occbin && error("estimation: filter_covariance and filter_decomposition are not supported yet with OccBin")
        options.smoother_redux &&
            error("estimation: filter_covariance and filter_decomposition are not supported yet with smoother_redux")
        mcmc && error("estimation: filter_covariance and filter_decomposition after an MCMC are not supported yet")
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

# MATLAB's get_error_message.m (Dynare 7.2) for the codes that newrat_objective gives
function estimation_error_message(code::Integer)
    code == 3 && return "Blanchard & Kahn conditions are not satisfied: no stable equilibrium."
    code == 4 && return "Blanchard & Kahn conditions are not satisfied: indeterminacy."
    code == 5 && return "Blanchard & Kahn conditions are not satisfied: indeterminacy due to rank failure."
    code == 6 && return "The Jacobian matrix evaluated at the steady state contains elements that are not real or are infinite."
    code == 7 && return @sprintf("One of the eigenvalues is close to 0/0 (the absolute value of numerator and denominator is smaller than %5.4f!\n If you believe that the model has a unique solution you can try to reduce the value of qz_zero_threshold.", 1e-6)
    code == 40 && return "Prior density is Inf"
    code == 43 && return "Covariance matrix of structural shocks is not positive definite"
    code == 44 && return "The covariance matrix of the measurement errors is not positive definite."
    code == 45 && return "Likelihood is not a number (NaN)"
    code == 46 && return "Likelihood is a complex number"
    code == 47 && return "Prior density is not a number (NaN)"
    code == 52 && return "You are estimating a DSGE-VAR model, but the implied covariance matrix of the VAR's innovations, based on artificial and actual sample is not positive definite!"
    code == 53 && return "You are estimating a DSGE-VAR model, but the implied covariance matrix of the VAR's innovations, based on the artificial sample, is not positive definite!"
    code == 71 && return "Calibrated covariance of the structural errors implies correlation larger than +-1."
    code == 72 && return "Calibrated covariance of the measurement errors implies correlation larger than +-1."
    code == 201 && return "Particle Filter: Initial covariance of the states is not positive definite. Try a different nonlinear_filter_initialization"
    code == 202 && return "Particle Filter: Initial covariance of the states based on simulation resulted in NaN/Inf. Use pruning or try a different nonlinear_filter_initialization"
    code == 300 && return "IVF: The likelihood is a complex number."
    code == 301 && return "IVF: The likelihood is Inf."
    code == 302 && return "IVF: The likelihood is NaN."
    code == 303 && return "IVF: The residuals are not 0."
    code == 304 && return "IVF: The solver returned with an error code."
    code == 305 && return "IVF: The returned shocks are bigger than 1e8."
    code == 310 && return "OccBin: Simulation terminated with periodic solution (no convergence)."
    code == 311 && return "OccBin: Simulation did not converge, increase maxit or check_ahead_periods."
    code == 312 && return "OccBin: Constraint(s) are binding at the end of the sample."
    code == 313 && return "OccBin: Simulation did not converge -- infinite loop of guess regimes"
    code == 320 && return "Piecewise linear Kalman filter: There was a problem in obtaining the likelihood."
    return "error code $code"
end

# MATLAB's get_the_name.m (Dynare 7.2, TeX = 0): the name of an estimated parameter in the
# messages of check_prior_bounds.m
function check_prior_bounds_name(t, name)
    t in (EstSDShock, EstVarShock) && return "SE_$name"
    t in (EstSDMeasurement, EstVarMeasurement) && return "SE_EOBS_$name"
    t == EstCorrShock && return "CC_$(name[1])_$(name[2])"
    t == EstCorrMeasurement && return "CC_EOBS_$(name[1])_$(name[2])"
    return String(name)
end

"""
    initial_estimation_checks(context, θ, observations, varobs; options = nothing)

The checks of the starting point `θ` (Dynare.jl's order) of the estimation command, as MATLAB
Dynare 7.2 makes them before the mode search (or the smoother, the MCMC), whatever `mode_compute`
is (PYDYNARE_TRIAGE.md #977; test/parity/estimation_side_effects):

1. matlab/estimation/check_prior_bounds.m (from dynare_estimation_init.m): a value outside the
   bounds ([`mode_search_bounds`](@ref)) is an error, and so is a
   zero for an inverse gamma prior of type 1, also where its lower bound is negative; then, with
   the `options` of the command, [`initial_estimation_option_checks`](@ref);
2. initial_estimation_checks.m:196-200: a parameter whose log prior density is infinite at `θ`
   (MATLAB's message says "Inf"; it is the zero density on the bound of a beta prior, for example)
   is an error;
3. initial_estimation_checks.m:228-270: the objective at `θ` (the likelihood and the prior); MATLAB's
   error for a singular forecast error variance (info 50), for a NaN value, and for any other
   failure, the message of its error code after "Error in computing likelihood for initial
   parameter values". As MATLAB, this evaluation never switches to the univariate filter.

The steady state in `context` (the starting point of the next steady-state computations) is left
as it was.
"""
function initial_estimation_checks(context::Context, θ, observations, varobs;
                                   options::Union{Nothing, EstimationOptions} = nothing)
    ep = context.work.estimated_parameters
    # 1. check_prior_bounds.m
    lb, ub = mode_search_bounds(context)
    out = filter(k -> θ[k] < lb[k] || θ[k] > ub[k], matlab_parameter_order(ep))
    if !isempty(out)
        names = join([check_prior_bounds_name(ep.parametertype[k], ep.name[k]) for k in out], ", ")
        advice = occursin("CC_", names) ? "\n- correlations to be within theoretical bound of [-1;1]\n- prior_trunc = 0\n" :
                                          " prior_trunc = 0. "
        error("Initial value(s) of $names are outside parameter bounds.\nPotentially, you should set$advice" *
              "If you used the mode_file-option, check whether your mode-file is consistent with the priors.")
    end
    zero_ig1 = findall(k -> θ[k] == 0 && prior_hyperparameters(ep, k)[1] == 4, eachindex(θ))
    if !isempty(zero_ig1)
        names = join([check_prior_bounds_name(ep.parametertype[k], ep.name[k]) for k in zero_ig1], ", ")
        error("Initial value(s) of $names is zero. This is not allowed when using an inverse gamma prior.")
    end
    options === nothing || initial_estimation_option_checks(context, observations, options)
    # 2. initial_estimation_checks.m:196-200 (priordens.m's info: the parameters whose log density is
    # infinite; MATLAB's densities are -Inf on the bounds of a bounded support, e.g. lpdfgbeta.m)
    inf_density = findall(k -> isinf(prior_logpdf(ep.prior[k], θ[k])), eachindex(θ))
    if !isempty(inf_density)
        println("The prior density evaluated at the initial values is Inf for the following parameters: " *
                join(matlab_parameter_name.(get_parameter_names(ep)[inf_density]), ", "))
        error("The initial value of the prior is -Inf")
    end
    # 3. initial_estimation_checks.m: the objective at θ, as the mode search evaluates it
    trends = context.results.model_results[1].trends
    saved_steady_state = copy(trends.endogenous_steady_state)
    code = 0
    exception = nothing
    try
        if !isempty(context.work.occbin.constraints)
            last_error = Ref{Any}(nothing)
            _, code, _, _ = newrat_objective(context, observations, varobs; last_error = last_error)(θ)
            exception = last_error[]
        else
            ssws = SSWs(context, observations, varobs)
            try
                loglik = without_univariate_switch(() -> loglikelihood(θ, context, observations, ssws), context)
                code = isnan(loglik) ? 45 : isfinite(loglik) ? 0 : 50
                if code != 0
                    # an eigenvalue of modulus 1 that the solver accepted (criterion 1 + 1e-6) and
                    # MATLAB's estimation counts as unstable (qz_criterium = 1 - 1e-6 with lik_init = 1,
                    # select_qz_criterium_value.m): MATLAB's Blanchard-Kahn error, not the filter's
                    bk, _ = blanchard_kahn_penalty(context.results.model_results[1].linearrationalexpectations.eigenvalues,
                                                   context.models[1].n_fwrd + context.models[1].n_both;
                                                   qz_criterium = context.work.likelihood.lik_init == 1 ? 1 - 1e-6 : 1 + 1e-6)
                    bk != 0 && (code = bk)
                end
            catch e
                if e isa CovarianceMatrixError
                    code = e.code
                elseif e isa ComplexLikelihoodError
                    code = 46
                elseif e isa LinearRationalExpectations.QZZeroEigenvalueException
                    code = 7
                elseif e isa ComplexJacobianError
                    code = 6
                elseif e isa UnstableSystemException || e isa UndeterminateSystemException
                    code, _ = blanchard_kahn_penalty(context.results.model_results[1].linearrationalexpectations.eigenvalues,
                                                     context.models[1].n_fwrd + context.models[1].n_both;
                                                     qz_criterium = context.work.likelihood.lik_init == 1 ? 1 - 1e-6 : 1 + 1e-6)
                    if code == 0
                        # the count holds at MATLAB's criterion: its rank condition (error 5), as newrat_objective
                        if blanchard_kahn_rcond(context; qz_criterium = context.work.likelihood.lik_init == 1 ? 1 - 1e-6 : 1 + 1e-6) < 1e-9
                            code = 5
                        else
                            code = 50
                            exception = e
                        end
                    end
                else
                    code, exception = 50, e
                end
            end
            if code == 0
                lnprior = logpriordensity(θ, ep)
                code = isnan(lnprior) ? 47 : isinf(lnprior) ? 40 : 0
            end
        end
    finally
        trends.endogenous_steady_state = saved_steady_state
    end
    code == 0 && return nothing
    nonlinear_initial_error(context, observations, code)
    if exception !== nothing
        # a failure that has no MATLAB code in Dynare.jl (steady state, solver, ...)
        println("Error in computing likelihood for initial parameter values")
        error("Error in computing likelihood for initial parameter values: " * sprint(showerror, exception))
    end
    if code == 50
        println("\ninitial_estimation_checks:: The forecast error variance in the multivariate Kalman filter became singular.")
        println("initial_estimation_checks:: This is often a sign of stochastic singularity, but can also sometimes happen by chance")
        println("initial_estimation_checks:: for a particular combination of parameters and data realizations.")
        println("initial_estimation_checks:: If you think the latter is the case, you should try with different initial values for the estimated parameters.")
        error("initial_estimation_checks:: The forecast error variance in the multivariate Kalman filter became singular.")
    end
    println("Error in computing likelihood for initial parameter values")
    error(code == 51 ? dsge_var_weight_message(context, observations) : estimation_error_message(code))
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
    if context.work.likelihood.lik_init == 3
        # DsgeSmoother.m with lik_init = 3: the diffuse smoother, at the solution just computed
        first_obs = likelihood_first_period(context)
        s, trend_coeffs = diffuse_estimation_smoother(context, observations; filter_step_ahead = options.filter_step_ahead,
                                                      first_obs = first_obs)
        store_smoother_results!(context, s)
        ys = Vector{Float64}(results.trends.endogenous_steady_state)
        kalman_algo = context.work.likelihood.kalman_algo == 4 ? 4 : 3
        results.estimation.smoother_info =
            CalibSmootherInfo("estimation", first_obs, size(observations, 2), !isempty(options.filter_step_ahead),
                              copy(options.filter_step_ahead), kalman_algo, false, false, false, ys, trend_coeffs,
                              copy(ys), nothing, nothing, nothing)
        return nothing
    end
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

# `f()` with `lik_init = 1`, `kalman_algo = 0`: the linear smoother of the OccBin smoother (occbin_dsge_smoother) for a
# stationary model with lik_init = 3 (the diffuse smoother of DsgeSmoother.m): the diffuse part of the initial variance
# is zero and the rest is the unconditional variance.
function with_stationary_initial_variance(f, context::Context)
    saved = context.work.likelihood
    names = fieldnames(LikelihoodOptions)
    changed = (lik_init = 1, kalman_algo = 0, diffuse_filter = false)
    context.work.likelihood =
        LikelihoodOptions(; NamedTuple{names}(Tuple(get(changed, n, getfield(saved, n)) for n in names))...)
    try
        return f()
    finally
        context.work.likelihood = saved
    end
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
    # +occbin/DSGE_smoother.m: the OccBin smoother's plots, whatever nograph
    smoother_options.inversion_filter ||
        occbin_smoother_plots!(context, "estimation", occbin, s, size(observations, 2); nodisplay = options.nodisplay,
                               graph_format = options.graph_format)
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
        catch e
            e isa ModelFunctionsError && rethrow()
            return -Inf
        end 
    end 

    smc(pdraw!, logprior, llikelihood, ep.name, length(ep.prior))
end 

function prior_draw!(pdraw, ep)
    for i in eachindex(ep.prior)
        pdraw[i] = prior_draw(ep, i)
    end
end

prior_mean(ep::EstimatedParameters) = declared_prior_means(ep)

function prior_variance(ep::EstimatedParameters)
    d = Vector{Float64}(undef, length(ep.prior))
    for (i, σ) in enumerate(declared_prior_stds(ep))
        v = σ^2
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

# SSWs, loglikelihood, DSGELogLikelihood, DSGELogPosteriorDensity, set_estimated_parameters!,
# the penalty functions
include("likelihood.jl")
# the options analytic_derivation and analytic_derivation_mode
include("kalman_derivatives.jl")
include("analytic_derivation.jl")
# estimation(dsge_var, dsge_varlag)
include("dsge_var.jl")
# estimation(endogenous_prior), and a .m file as datafile
include("endogenous_prior.jl")
# estimation(order = 2) and estimation(order = 3)
include("../nonlinear_filters/nonlinear_filters.jl")
include("posterior_analysis_nonlinear.jl")
include("m_datafile.jl")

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

# as MATLAB's set_prior.m (Dynare 7.2): the declared prior mean where no initial value is given
function get_initial_value_or_mean(; context = context, 
                                   initialvalues = context.work.estimated_parameters.initialvalue)
    means = declared_prior_means(context.work.estimated_parameters)
    if isempty(initialvalues)
        return means
    else
        @assert length(initialvalues) == length(means)
        return [ismissing(initialvalue) ? μ : initialvalue for (initialvalue, μ) in zip(initialvalues, means)]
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
# parameter, so |dx/dy| = exp(logjac(t, y)); the transformation is decreasing for a parameter with an upper
# bound only. The point `y` is in transformed coordinates.
_dxdy(t, y) = copysign(exp(TransformVariables.transform_and_logjac(t, y)[2]),
                       TransformVariables.transform(t, y + 1) - TransformVariables.transform(t, y))
_transform_jacobian(T::TransformVariables.TransformTuple, y) =
    [_dxdy(t, y[i]) for (i, t) in enumerate(T.inner)]

"""
    transform_std(T, y, std)

standard deviations of the estimated parameters from those of their transformation `std` at the
point `y` (transformed coordinates), by the delta method.
"""
transform_std(T::TransformVariables.TransformTuple, y, std) = abs.(_transform_jacobian(T, y)) .* std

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
inverse_transform_std(T::TransformVariables.TransformTuple, y, std) = std ./ abs.(_transform_jacobian(T, y))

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
