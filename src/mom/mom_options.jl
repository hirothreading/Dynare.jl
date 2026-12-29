# The options of the command method_of_moments (matlab/+mom/default_option_mom_values.m, Dynare 7.2). MATLAB's driver starts
# from an empty options_mom_ for each command: the options of an earlier method_of_moments or estimation command don't count.

"""
    MomOptions

The options of `method_of_moments` that Dynare.jl supports, with the defaults of MATLAB Dynare 7.2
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
    # GMM and SMM: the data (nobs = 0: to the last observation)
    datafile::String = ""
    first_obs::Int = 1
    nobs::Int = 0
    prefilter::Bool = false
    # the filters of the data and of the simulated series (SMM)
    hp_filter::Float64 = 0.0
    one_sided_hp_filter::Float64 = 0.0
    bandpass_filter::Bool = false
    bandpass_passband::Vector{Float64} = [6.0, 32.0]
    # the distance, one element of weighting_matrix per stage: DIAGONAL, OPTIMAL, IDENTITY_MATRIX or a file
    weighting_matrix::Vector{String} = ["DIAGONAL", "OPTIMAL"]
    weighting_matrix_scaling_factor::Float64 = 1.0
    bartlett_kernel_lag::Int = 20
    penalized_estimator::Bool = false
    se_tolx::Float64 = 1e-5
    # the derivatives of the moments of GMM at order 1: for the standard errors, for the optimizers that take a gradient
    analytic_standard_errors::Bool = false
    analytic_jacobian::Bool = false
    # the folder of the results in the place of the model's name
    dirname::String = ""
    # the unconditional moments of GMM at order 1
    schur_vec_tol::Float64 = 1e-11
    lyapunov_complex_threshold::Float64 = 1e-15
    # the simulation of SMM
    burnin::Int = 500
    bounded_shock_support::Bool = false
    seed::Int = 24051986
    simulation_multiple::Float64 = 7.0
end

# the options that hold a value as it is: JSON name => (field of MomOptions, conversion)
const MOM_OPTIONS = Dict{String, Tuple{Symbol, Any}}(
    "mom.verbose" => (:verbose, v -> v in (true, 1)),
    "add_tiny_number_to_cholesky" => (:add_tiny_number_to_cholesky, Float64),
    "optim_opt" => (:optim, String),
    "silent_optimizer" => (:silent_optimizer, v -> v in (true, 1)),
    "huge_number" => (:huge_number, Float64),
    "mode_file" => (:mode_file, String),
    "dirname" => (:dirname, String),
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

# an option of one value that the preprocessor writes as a vector (nobs = [100])
function mom_single_value(v, option::AbstractString)
    v isa AbstractVector || return v
    length(v) == 1 || error("method_of_moments: Recursive estimation is not supported. Please set an integer as '$option'!")
    return only(v)
end

# the options of GMM and SMM that hold a value as it is: JSON name => (field of MomOptions, conversion)
const MOM_GMM_SMM_FIELDS = Dict{String, Tuple{Symbol, Any}}(
    "datafile" => (:datafile, String),
    "first_obs" => (:first_obs, v -> Int(mom_single_value(v, "first_obs"))),
    "nobs" => (:nobs, v -> Int(mom_single_value(v, "nobs"))),
    "prefilter" => (:prefilter, v -> !(v in (false, 0))),
    "mom.penalized_estimator" => (:penalized_estimator, v -> !(v in (false, 0))),
    "mom.weighting_matrix" => (:weighting_matrix, v -> String.(v isa AbstractVector ? v : [v])),
    "mom.weighting_matrix_scaling_factor" => (:weighting_matrix_scaling_factor, Float64),
    "mom.bartlett_kernel_lag" => (:bartlett_kernel_lag, Int),
    "mom.se_tolx" => (:se_tolx, Float64),
    "schur_vec_tol" => (:schur_vec_tol, Float64),
    "lyapunov_complex_threshold" => (:lyapunov_complex_threshold, Float64))
const MOM_SMM_FIELDS = Dict{String, Tuple{Symbol, Any}}(
    "mom.burnin" => (:burnin, Int),
    "mom.bounded_shock_support" => (:bounded_shock_support, v -> !(v in (false, 0))),
    "mom.seed" => (:seed, Int),
    "mom.simulation_multiple" => (:simulation_multiple, Float64),
    "hp_filter" => (:hp_filter, Float64),
    "one_sided_hp_filter" => (:one_sided_hp_filter, Float64),
    "bandpass.indicator" => (:bandpass_filter, v -> !(v in (false, 0))),
    "bandpass.passband" => (:bandpass_passband, v -> collect(Float64, v)))

# the options that MATLAB's code accepts with GMM and SMM and doesn't use (the names of the manual): those of IRF matching, those of the
# chains (an error with mh_replic > 0 and priors), logdata (it matters with loglinear only)
const MOM_UNUSED_GMM_SMM_OPTIONS = Dict(
    "logdata" => "logdata", "relative_irf" => "relative_irf", "replic" => "replic", "drop" => "drop",
    "add_tiny_number_to_cholesky" => "add_tiny_number_to_cholesky", "mom.simulation_method" => "simulation_method",
    "mom.irf_matching_file.name" => "irf_matching_file", "cova_compute" => "cova_compute",
    "mh_nblck" => "mh_nblocks", "mh_conf_sig" => "mh_conf_sig", "mh_drop" => "mh_drop", "mh_init_scale_factor" => "mh_init_scale_factor",
    "mh_jscale" => "mh_jscale", "MCMC_jumping_covariance" => "mcmc_jumping_covariance", "mh_tune_jscale.status" => "mh_tune_jscale",
    "mh_tune_jscale.target" => "mh_tune_jscale", "mh_tune_jscale.guess" => "mh_tune_guess", "sub_draws" => "sub_draws",
    "posterior_max_subsample_draws" => "posterior_max_subsample_draws", "nodiagnostic" => "nodiagnostic",
    "convergence.geweke.taper_steps" => "taper_steps", "convergence.geweke.geweke_interval" => "geweke_interval",
    "convergence.rafterylewis.indicator" => "raftery_lewis_diagnostics", "convergence.rafterylewis.qrs" => "raftery_lewis_qrs",
    "convergence.brooksgelman.plotrows" => "brooks_gelman_plotrows",
    "estimation.moments_posterior_density.indicator" => "no_posterior_kernel_density",
    "posterior_sampler_options.posterior_sampling_method" => "posterior_sampling_method",
    "posterior_sampler_options.sampling_opt" => "posterior_sampler_options",
    "lyapunov_db" => "lyapunov", "lyapunov_fp" => "lyapunov", "lyapunov_srs" => "lyapunov",
    "lyapunov_fixed_point_tol" => "lyapunov_fixed_point_tol")
# with GMM, those of SMM too; with SMM, those of the unconditional moments
const MOM_UNUSED_GMM_OPTIONS = Dict("mom.burnin" => "burnin", "mom.bounded_shock_support" => "bounded_shock_support", "mom.seed" => "seed",
                                    "mom.simulation_multiple" => "simulation_multiple")
const MOM_UNUSED_SMM_OPTIONS = Dict("schur_vec_tol" => "schur_vec_tol", "lyapunov_complex_threshold" => "lyapunov_complex_threshold",
                                    "lyapunov_doubling_tol" => "lyapunov_doubling_tol")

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
    "TeX" => "tex", "load_mh_file" => "load_mh_file", "mh_recover" => "mh_recover",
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

const MOM_OPTIMIZERS_TEXT = "0, 2 (simulated annealing), 4 (csminwel), 5 (newrat), 8 (simplex), 9 (CMA-ES) and 101 (SolvOpt)"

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
function mom_optimizer(a, option::AbstractString, method::AbstractString = "IRF_MATCHING")
    n = a isa Real ? Int(a) : tryparse(Int, String(a))
    n === nothing &&
        error("method_of_moments: $option = $a: an optimizer given by the name of a function is not supported by Dynare.jl")
    haskey(MOM_OPTIMIZER_NAMES, n) && return n
    n == 11 && error("method_of_moments: online_auxiliary_filter (mode_compute=11) is only supported with likelihood-based estimation techniques!")
    n == 13 && method == "IRF_MATCHING" && error("method_of_moments: lsqnonlin (mode_compute=13) is not yet supported for IRF matching!")
    n == 13 &&
        error("method_of_moments: $option = 13 (lsqnonlin, of MATLAB's Optimization Toolbox, the default of mode_compute for $method in MATLAB Dynare) " *
              "is not supported by Dynare.jl: choose mode_compute = $MOM_OPTIMIZERS_TEXT")
    haskey(MOM_OPTIMIZERS_NOT_PORTED, n) || error("method_of_moments: Unknown optimizer! ($option = $n)")
    error("method_of_moments: $option = $n ($(MOM_OPTIMIZERS_NOT_PORTED[n])) is not supported by Dynare.jl (only " *
          "$MOM_OPTIMIZERS_TEXT)")
end

"""
    mom_options(options) -> MomOptions

The options of `method_of_moments` from the preprocessor's JSON. An option that Dynare.jl doesn't support, or with IRF matching one that only GMM
and SMM use, raises an error; one that has no effect with `mom_method` in MATLAB either gives a message.
"""
function mom_options(options::AbstractDict)
    method = uppercase(String(options["mom.mom_method"]))
    method in ("GMM", "SMM") && return gmm_smm_options(options, method)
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
    return check_mom_options(MomOptions(; kw...))
end

function check_mom_options(o::MomOptions)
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

# The optimizers that use analytic_jacobian: 1, 3, 4, 13 and 101 in MATLAB (options_mom_.mom.analytic_jacobian_optimizers), of which Dynare.jl gives the
# gradient to csminwel (4). The others don't use it in MATLAB either.
const MOM_ANALYTIC_JACOBIAN_OPTIMIZERS = (4,)
uses_analytic_jacobian(options::MomOptions, optimizer::Int) = options.analytic_jacobian && optimizer in MOM_ANALYTIC_JACOBIAN_OPTIMIZERS
function check_analytic_jacobian(optimizers::Vector{Int})
    101 in optimizers &&
        error("method_of_moments: analytic_jacobian with the optimizer 101 (SolvOpt) is not supported by Dynare.jl yet (only with 4, csminwel)")
    others = unique(filter(!in(MOM_ANALYTIC_JACOBIAN_OPTIMIZERS), optimizers))
    isempty(others) ||
        @info "method_of_moments: the option analytic_jacobian has no effect with the optimizer(s) $(join(others, ", ")) (as in MATLAB Dynare)"
    return nothing
end

# the options of GMM and SMM (default_option_mom_values.m)
function gmm_smm_options(options::AbstractDict, method::AbstractString)
    kw = Dict{Symbol, Any}(:method => String(method))
    solution = Dict{String, Any}()
    unused = merge(MOM_UNUSED_GMM_SMM_OPTIONS, method == "GMM" ? MOM_UNUSED_GMM_OPTIONS : MOM_UNUSED_SMM_OPTIONS)
    fields = merge(MOM_OPTIONS, MOM_GMM_SMM_FIELDS, method == "SMM" ? MOM_SMM_FIELDS : empty(MOM_SMM_FIELDS))
    doubling_tol = 1e-16
    for (k, v) in options
        if k == "mom.mom_method"
            continue
        elseif haskey(unused, k)
            @info "method_of_moments: the option $(unused[k]) has no effect with mom_method = $method (as in MATLAB Dynare)"
        elseif haskey(fields, k)
            field, convert_value = fields[k]
            kw[field] = convert_value(v)
        elseif k in MOM_SOLUTION_OPTIONS
            solution[k] = v
        elseif k == "mode_compute"
            kw[:mode_compute] = v
        elseif k == "additional_optimizer_steps"
            kw[:additional_steps] = v isa AbstractVector ? v : [v]
        elseif k == "lyapunov_doubling_tol"
            doubling_tol = Float64(v)
        elseif k == "hessian.use_penalized_objective"
            mom_flag(v) && @warn "method_of_moments: The 'use_penalized_objective_for_hessian' option is not supported yet and will be skipped."
        elseif haskey(MOM_FILTER_OPTIONS, k)
            mom_flag(v) && error("method_of_moments: " * MOM_FILTER_OPTIONS[k])
        elseif k in ("mom.analytic_standard_errors", "mom.analytic_jacobian")
            name = MOM_GMM_SMM_OPTIONS[k]
            if !mom_flag(v)
                continue
            elseif method == "SMM"
                # (in a .mod file the preprocessor rejects both with SMM; MATLAB's code dismisses analytic_jacobian and ignores the other)
                @info "method_of_moments: the option $name has no effect with mom_method = SMM (as in MATLAB Dynare)"
            else
                kw[k == "mom.analytic_jacobian" ? :analytic_jacobian : :analytic_standard_errors] = true
            end
        elseif k in ("xls_sheet", "xls_range")
            error("method_of_moments: the option $k is not supported by Dynare.jl (it reads .csv and .mat data files)")
        elseif haskey(MOM_UNSUPPORTED_OPTIONS, k)
            mom_flag(v) && error("method_of_moments: the option $(MOM_UNSUPPORTED_OPTIONS[k]) is not supported by Dynare.jl yet")
        else
            error("method_of_moments: the option $k is unknown")
        end
    end
    kw[:optimizers] = vcat(mom_optimizer(pop!(kw, :mode_compute, 13), "mode_compute", method),
                           Int[mom_optimizer(a, "additional_optimizer_steps", method) for a in pop!(kw, :additional_steps, [])])
    order = Int(get!(solution, "order", 1))
    order < 1 && error("method_of_moments: The order of the Taylor approximation cannot be 0!")
    if order > 3
        method == "GMM" &&
            error("method_of_moments: Perturbation orders higher than 3 are not implemented for GMM estimation, try using SMM!")
        error("method_of_moments: order = $order is not supported by Dynare.jl (only 1 to 3)")
    end
    order > 2 && println("Dynare will use 'k_order_solver' as the order>2")
    if method == "GMM" && order > 1 && !mom_flag(get(solution, "pruning", false))
        println("GMM at higher order only works with pruning, so we set pruning option to 1.")
        solution["pruning"] = true
    end
    if order > 1
        for name in (:analytic_standard_errors, :analytic_jacobian)
            get(kw, name, false) &&
                error("method_of_moments: the option $name is not supported by Dynare.jl at order $order yet (only at order 1: it needs the derivatives of the " *
                      "pruned state space with respect to the parameters): without it the derivatives are finite differences")
        end
    end
    get(kw, :analytic_jacobian, false) && check_analytic_jacobian(kw[:optimizers])
    if method == "GMM" && order > 1
        # the solver of the pruned state space has MATLAB's default tolerances built in
        doubling_tol == 1e-16 || error("method_of_moments: lyapunov_doubling_tol = $doubling_tol is not supported by Dynare.jl at order $order (only 1e-16)")
        get(kw, :lyapunov_complex_threshold, 1e-15) == 1e-15 ||
            error("method_of_moments: lyapunov_complex_threshold = $(kw[:lyapunov_complex_threshold]) is not supported by Dynare.jl at order $order (only 1e-15)")
    end
    get!(solution, "qz_criterium", 1 - 1e-6)
    kw[:solution] = mom_messages(() -> (o = StochSimulOptions(solution); check_stoch_simul_options(o); o))
    if get(kw, :simulation_multiple, 7.0) < 1
        println("The simulation horizon is shorter than the data. Dynare resets the simulation_multiple to 7.")
        kw[:simulation_multiple] = 7.0
    end
    haskey(kw, :bandpass_passband) && (kw[:bandpass_filter] = true)
    o = MomOptions(; kw...)
    count((o.hp_filter > 0, o.one_sided_hp_filter > 0, o.bandpass_filter)) > 1 &&
        error("method_of_moments: You cannot use more than one filter at the same time")
    o.bartlett_kernel_lag >= 0 || error("method_of_moments: bartlett_kernel_lag must not be negative")
    o.weighting_matrix_scaling_factor > 0 || error("method_of_moments: weighting_matrix_scaling_factor must be positive")
    o.se_tolx > 0 || error("method_of_moments: se_tolx must be positive")
    o.burnin >= 0 || error("method_of_moments: burnin must not be negative")
    0 <= o.seed < 2^32 || error("method_of_moments: seed must be an integer between 0 and 2^32 - 1")
    isempty(o.weighting_matrix) && error("method_of_moments: weighting_matrix is empty")
    return check_mom_options(o)
end
