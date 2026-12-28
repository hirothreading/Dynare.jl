# The options of the command method_of_moments (matlab/+mom/default_option_mom_values.m, Dynare 7.2). MATLAB's driver starts
# from an empty options_mom_ for each command: the options of an earlier method_of_moments or estimation command don't count.

"""
    MomOptions

The options of `method_of_moments(mom_method = irf_matching)` that Dynare.jl supports, with the defaults of MATLAB Dynare 7.2
(default_option_mom_values.m). [`mom_options`](@ref) builds them from the preprocessor's JSON.
"""
Base.@kwdef struct MomOptions
    method::String = "IRF_MATCHING"
    verbose::Bool = false
    # the model's IRFs
    solution::StochSimulOptions = StochSimulOptions()    # order, pruning, replic, drop, relative_irf, dr, qz_criterium
    add_tiny_number_to_cholesky::Float64 = 1e-14
    # the mode search
    optimizers::Vector{Int} = [5]                        # mode_compute, then additional_optimizer_steps
    optim::String = ""
    silent_optimizer::Bool = false
    huge_number::Float64 = 1e7
    mode_file::String = ""
    cova_compute::Bool = true
    mode_check::Bool = false
    mode_check_neighbourhood_size::Float64 = 0.5
    mode_check_symmetric_plots::Bool = true
    mode_check_number_of_points::Int = 20
    # graphs and output
    nograph::Bool = false
    nodisplay::Bool = false
    noprint::Bool = false
    graph_format::Vector{String} = ["eps"]
    plot_priors::Bool = true
    # Bayesian estimation
    prior_trunc::Float64 = 1e-10
    mcmc_replic::Int = 0
    mcmc_chains::Int = 2
    mcmc_conf_sig::Float64 = 0.9
    mcmc_drop::Float64 = 0.5
    mcmc_init_scale::Float64 = 2.0
    mcmc_jscale::Float64 = NaN
    mcmc_jumping_covariance::String = "hessian"
    mh_tune_jscale::Bool = false
    mh_tune_target::Float64 = 0.33
    mh_tune_guess::Float64 = NaN
    sub_draws::Int = -1
    nodiagnostic::Bool = false
    taper_steps::Vector{Int} = [4, 8, 15]
    geweke_interval::Vector{Float64} = [0.2, 0.5]
    raftery_lewis_diagnostics::Bool = false
    raftery_lewis_qrs::Vector{Float64} = [0.025, 0.005, 0.95]
    brooks_gelman_plotrows::Int = 3
end

# the options that hold a value as it is: JSON name => (field of MomOptions, conversion)
const MOM_OPTIONS = Dict{String, Tuple{Symbol, Any}}(
    "mom.verbose" => (:verbose, v -> v in (true, 1)),
    "add_tiny_number_to_cholesky" => (:add_tiny_number_to_cholesky, Float64),
    "optim_opt" => (:optim, String),
    "silent_optimizer" => (:silent_optimizer, v -> v in (true, 1)),
    "huge_number" => (:huge_number, Float64),
    "mode_file" => (:mode_file, String),
    "cova_compute" => (:cova_compute, v -> !(v in (false, 0))),
    "mode_check.status" => (:mode_check, v -> v in (true, 1)),
    "mode_check.neighbourhood_size" => (:mode_check_neighbourhood_size, Float64),
    "mode_check.symmetric_plots" => (:mode_check_symmetric_plots, v -> !(v in (false, 0))),
    "mode_check.number_of_points" => (:mode_check_number_of_points, Int),
    "nograph" => (:nograph, v -> v in (true, 1)),
    "nodisplay" => (:nodisplay, v -> v in (true, 1)),
    "noprint" => (:noprint, v -> v in (true, 1)),
    "graph_format" => (:graph_format, v -> String.(v isa AbstractDict ? v["symbol_list"] : v isa AbstractVector ? v : [v])),
    "plot_priors" => (:plot_priors, v -> !(v in (false, 0))),
    "prior_trunc" => (:prior_trunc, Float64),
    "mh_replic" => (:mcmc_replic, Int),
    "mh_nblck" => (:mcmc_chains, Int),
    "mh_conf_sig" => (:mcmc_conf_sig, Float64),
    "mh_drop" => (:mcmc_drop, Float64),
    "mh_init_scale_factor" => (:mcmc_init_scale, Float64),
    "mh_jscale" => (:mcmc_jscale, Float64),
    "MCMC_jumping_covariance" => (:mcmc_jumping_covariance, String),
    "mh_tune_jscale.status" => (:mh_tune_jscale, v -> v in (true, 1)),
    "mh_tune_jscale.target" => (:mh_tune_target, Float64),
    "mh_tune_jscale.guess" => (:mh_tune_guess, Float64),
    "sub_draws" => (:sub_draws, Int),
    "nodiagnostic" => (:nodiagnostic, v -> v in (true, 1)),
    "convergence.geweke.taper_steps" => (:taper_steps, v -> collect(Int, v isa AbstractVector ? v : [v])),
    "convergence.geweke.geweke_interval" => (:geweke_interval, v -> collect(Float64, v isa AbstractVector ? v : [v])),
    "convergence.rafterylewis.indicator" => (:raftery_lewis_diagnostics, v -> v in (true, 1)),
    "convergence.rafterylewis.qrs" => (:raftery_lewis_qrs, v -> collect(Float64, v isa AbstractVector ? v : [v])),
    "convergence.brooksgelman.plotrows" => (:brooks_gelman_plotrows, Int),
)

# the options of the model's solution and IRFs, which stoch_simul has too (StochSimulOptions reads and checks them)
const MOM_SOLUTION_OPTIONS = ("order", "pruning", "replic", "drop", "relative_irf", "k_order_solver", "dr_cycle_reduction",
                              "dr_cycle_reduction_tol", "dr_cycle_reduction_maxiter", "dr_logarithmic_reduction",
                              "dr_logarithmic_reduction_tol", "dr_logarithmic_reduction_maxiter", "aim_solver", "qz_criterium",
                              "qz_zero_threshold")

# the options that only GMM and SMM use (the manual's names)
const MOM_GMM_SMM_OPTIONS = Dict(
    "datafile" => "datafile", "first_obs" => "first_obs", "nobs" => "nobs", "logdata" => "logdata", "prefilter" => "prefilter",
    "xls_sheet" => "xls_sheet", "xls_range" => "xls_range", "mom.penalized_estimator" => "penalized_estimator",
    "mom.weighting_matrix" => "weighting_matrix", "mom.weighting_matrix_scaling_factor" => "weighting_matrix_scaling_factor",
    "mom.bartlett_kernel_lag" => "bartlett_kernel_lag", "mom.se_tolx" => "se_tolx", "mom.burnin" => "burnin",
    "mom.bounded_shock_support" => "bounded_shock_support", "mom.seed" => "seed", "mom.simulation_multiple" => "simulation_multiple",
    "mom.analytic_standard_errors" => "analytic_standard_errors", "mom.analytic_jacobian" => "analytic_jacobian")

# MATLAB's errors for the filters of the data (GMM or IRF_MATCHING)
const MOM_FILTER_OPTIONS = Dict("hp_filter" => "HP filtering of data is only supported for SMM.",
                                "one_sided_hp_filter" => "One-sided HP filtering of data is only supported for SMM.",
                                "bandpass.indicator" => "Bandpass filtering of data is only supported for SMM.",
                                "bandpass.passband" => "Bandpass filtering of data is only supported for SMM.")

# the options that MATLAB's code accepts and doesn't use with IRF matching (the unconditional moments, the draws of posterior
# analyses that run.m doesn't make, a density that Dynare.jl doesn't compute)
const MOM_UNUSED_OPTIONS = Dict(
    "lyapunov_db" => "lyapunov", "lyapunov_fp" => "lyapunov", "lyapunov_srs" => "lyapunov",
    "lyapunov_complex_threshold" => "lyapunov_complex_threshold", "lyapunov_fixed_point_tol" => "lyapunov_fixed_point_tol",
    "lyapunov_doubling_tol" => "lyapunov_doubling_tol", "schur_vec_tol" => "schur_vec_tol",
    "posterior_max_subsample_draws" => "posterior_max_subsample_draws",
    "estimation.moments_posterior_density.indicator" => "no_posterior_kernel_density")

const MOM_UNSUPPORTED_OPTIONS = Dict(
    "TeX" => "tex", "dirname" => "dirname", "load_mh_file" => "load_mh_file", "mh_recover" => "mh_recover",
    "load_results_after_load_mh" => "load_results_after_load_mh",
    "mh_posterior_mode_estimation" => "mh_posterior_mode_estimation",
    "mh_initialize_from_previous_mcmc.status" => "mh_initialize_from_previous_mcmc",
    "mh_initialize_from_previous_mcmc.directory" => "mh_initialize_from_previous_mcmc_directory",
    "mh_initialize_from_previous_mcmc.record" => "mh_initialize_from_previous_mcmc_record",
    "mh_initialize_from_previous_mcmc.prior" => "mh_initialize_from_previous_mcmc_prior",
    "posterior_sampler_options.sampling_opt" => "posterior_sampler_options")

# the optimizers of dynare_minimize_objective.m that Dynare.jl doesn't have
const MOM_OPTIMIZERS_NOT_PORTED = Dict(
    1 => "fmincon, of MATLAB's Optimization Toolbox",
    3 => "fminunc, of MATLAB's Optimization Toolbox",
    6 => "gmhmaxlik",
    7 => "fminsearch, of MATLAB",
    10 => "simpsa",
    12 => "particleswarm, of MATLAB's Global Optimization Toolbox",
    102 => "simulannealbnd, of MATLAB's Global Optimization Toolbox")

const MOM_OPTIMIZER_NAMES = Dict(0 => "no minimization", 2 => "continuous simulated annealing", 4 => "csminwel", 5 => "newrat",
                                 8 => "Dynare Nelder-Mead simplex", 9 => "CMA-ES", 101 => "SolveOpt")

mom_flag(v) = !(v in (false, 0))

# `f()` with the messages of the functions of another command naming this one
function mom_messages(f)
    return try
        f()
    catch e
        e isa ErrorException || rethrow()
        error(replace(e.msg, r"^(estimation|stoch_simul):" => "method_of_moments:", "mode_compute = 5:" => ""))
    end
end

# an optimizer (mode_compute or an element of additional_optimizer_steps): the number, or the error for one that can't run
function mom_optimizer(a, option::AbstractString)
    n = a isa Real ? Int(a) : tryparse(Int, String(a))
    n === nothing &&
        error("method_of_moments: $option = $a: an optimizer given by the name of a function is not supported by Dynare.jl")
    haskey(MOM_OPTIMIZER_NAMES, n) && return n
    n == 11 && error("method_of_moments: online_auxiliary_filter (mode_compute=11) is only supported with likelihood-based estimation techniques!")
    n == 13 && error("method_of_moments: lsqnonlin (mode_compute=13) is not yet supported for IRF matching!")
    haskey(MOM_OPTIMIZERS_NOT_PORTED, n) || error("method_of_moments: Unknown optimizer! ($option = $n)")
    error("method_of_moments: $option = $n ($(MOM_OPTIMIZERS_NOT_PORTED[n])) is not supported by Dynare.jl (only 0, 2 (simulated annealing), " *
          "4 (csminwel), 5 (newrat), 8 (simplex), 9 (CMA-ES) and 101 (SolvOpt))")
end

"""
    mom_options(options) -> MomOptions

The options of `method_of_moments` from the preprocessor's JSON. An option that Dynare.jl doesn't support, or that only GMM and SMM
use, raises an error; one that has no effect on IRF matching in MATLAB either gives a message.
"""
function mom_options(options::AbstractDict)
    method = uppercase(String(options["mom.mom_method"]))
    method in ("GMM", "SMM") &&
        error("method_of_moments: mom_method = $method is not supported by Dynare.jl yet (only irf_matching)")
    method == "IRF_MATCHING" || error("method_of_moments: unknown mom_method = $method")
    kw = Dict{Symbol, Any}()
    solution = Dict{String, Any}()
    for (k, v) in options
        if k == "mom.mom_method"
            continue
        elseif haskey(MOM_OPTIONS, k)
            field, convert_value = MOM_OPTIONS[k]
            kw[field] = convert_value(v)
        elseif k in MOM_SOLUTION_OPTIONS
            solution[k] = v
        elseif k == "mode_compute"
            kw[:mode_compute] = v
        elseif k == "additional_optimizer_steps"
            kw[:additional_steps] = v isa AbstractVector ? v : [v]
        elseif k == "mom.simulation_method"
            uppercase(String(v)) == "STOCH_SIMUL" ||
                error("method_of_moments: simulation_method = $v is not supported (only STOCH_SIMUL, as MATLAB Dynare)")
        elseif k == "mom.irf_matching_file.name"
            isempty(v) ||
                error("method_of_moments: irf_matching_file = $v: a MATLAB function that transforms the model's IRFs can't run in Dynare.jl. " *
                      "Define the transformed variables in the model block and match their IRFs instead")
        elseif k == "posterior_sampler_options.posterior_sampling_method"
            v == "random_walk_metropolis_hastings" ||
                error("method_of_moments: posterior_sampling_method = $v is not supported by Dynare.jl yet (only random_walk_metropolis_hastings)")
        elseif k == "hessian.use_penalized_objective"
            mom_flag(v) && @warn "method_of_moments: The 'use_penalized_objective_for_hessian' option is not supported yet and will be skipped."
        elseif haskey(MOM_FILTER_OPTIONS, k)
            mom_flag(v) && error("method_of_moments: " * MOM_FILTER_OPTIONS[k])
        elseif haskey(MOM_GMM_SMM_OPTIONS, k)
            error("method_of_moments: the option $(MOM_GMM_SMM_OPTIONS[k]) is for mom_method = GMM or SMM, not for irf_matching")
        elseif haskey(MOM_UNUSED_OPTIONS, k)
            @info "method_of_moments: the option $(MOM_UNUSED_OPTIONS[k]) has no effect with mom_method = irf_matching (as in MATLAB Dynare)"
        elseif haskey(MOM_UNSUPPORTED_OPTIONS, k)
            mom_flag(v) && error("method_of_moments: the option $(MOM_UNSUPPORTED_OPTIONS[k]) is not supported by Dynare.jl yet")
        else
            error("method_of_moments: the option $k is unknown")
        end
    end
    kw[:optimizers] = vcat(mom_optimizer(pop!(kw, :mode_compute, 5), "mode_compute"),
                           Int[mom_optimizer(a, "additional_optimizer_steps") for a in pop!(kw, :additional_steps, [])])
    # the solution
    order = Int(get!(solution, "order", 1))
    order < 1 && error("method_of_moments: The order of the Taylor approximation cannot be 0!")
    order > 2 &&
        error("method_of_moments: order = $order is not supported by Dynare.jl (MATLAB Dynare 7.2 stops there: its k-order solver reads an " *
              "option that method_of_moments doesn't set)")
    mom_flag(get(solution, "k_order_solver", false)) &&
        error("method_of_moments: the option k_order_solver is not supported by Dynare.jl (MATLAB Dynare 7.2 stops there, as with order = 3)")
    get!(solution, "qz_criterium", 1 - 1e-6)
    get!(solution, "replic", order == 1 ? 1 : 50)
    kw[:solution] = mom_messages(() -> (o = StochSimulOptions(solution); check_stoch_simul_options(o); o))
    o = MomOptions(; kw...)
    for f in o.graph_format
        f in ("eps", "pdf", "fig", "none") || error("method_of_moments: graph_format = $f: the formats are eps, pdf, fig and none")
    end
    o.mcmc_replic > 0 && o.mcmc_chains < 1 &&
        error("method_of_moments: Bayesian MCMC estimation cannot be conducted with 'mh_nblocks'=0!")
    0 < o.mh_tune_target < 1 || error("method_of_moments: mh_tune_jscale must be in (0, 1)")
    o.mode_check_number_of_points > 0 || error("method_of_moments: mode_check_number_of_points must be a positive integer")
    o.mode_check_neighbourhood_size > 0 || error("method_of_moments: mode_check_neighbourhood_size must be positive")
    return o
end
