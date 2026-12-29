# method_of_moments(mom_method = irf_matching): the estimation. Ported from matlab/+mom/run.m, mode_compute_irf_matching.m,
# set_correct_bounds_for_stderr_corr.m and print_info_on_estimation_settings.m (Dynare 7.2).

"""
    MomModeStep

The end of one mode search: the optimizer (its number in `mode_compute`), the parameters `x`, the value `fval` of the objective, the
optimizer's counts, return code and message, and, with the option `verbose`, the standard deviations there (`NaN` without `cova_compute`).
"""
struct MomModeStep
    optimizer::Int
    x::Vector{Float64}
    fval::Float64
    iterations::Int
    fcount::Int
    exitflag::Int
    message::String
    std::Vector{Float64}
end

"""
    IRFMatchingResults

The results of `method_of_moments(mom_method = irf_matching)` (MATLAB's `oo_.mom`), with the parameters in Dynare.jl's order (`names`):
- `data::IRFMatchingData`: the matched IRFs (`oo_.mom.data_moments`) and their weighting matrix (`oo_.mom.weighting_info`);
- `bayesian`: whether the parameters have priors;
- `mode`, `std_at_mode`, `hessian`, `covariance`, `fval`: the end of the mode search (`oo_.mom.posterior_mode` or `irf_matching_mode`, ..._std_at_mode,
  `oo_.mom.posterior.optimization.Variance`, minus `log_density`); `hessian` and `covariance` are empty without `cova_compute`;
- `steps`: each mode search ([`MomModeStep`](@ref); `oo_.mom.verbose`);
- `marginal_density`: `"LaplaceApproximation"` and, after an MCMC, `"ModifiedHarmonicMean"`;
- `parameters`: the values that the model is left with, the mode or, after an MCMC, the posterior mean;
- `Q`, `model_moments`, `irf_model_varobs`: the distance, the model's matched IRFs and the IRFs of the observed variables (periods × observed variables
  × shocks) at `parameters`;
- `chains`, `statistics`, `metropolis_mean`, `metropolis_covariance`, `convergence`: the MCMC ([`MHChains`](@ref), [`MHPosteriorStatistics`](@ref), the
  mean and the covariance of the kept draws, the convergence diagnostics), `nothing` or empty without one;
- `mode_check`: the [`ModeCheckResults`](@ref) of the option `mode_check`, or `nothing`; `files`: the graph files written.
"""
Base.@kwdef mutable struct IRFMatchingResults
    names::Vector{String}
    data::IRFMatchingData
    bayesian::Bool
    mode::Vector{Float64} = Float64[]
    std_at_mode::Vector{Float64} = Float64[]
    hessian::Matrix{Float64} = zeros(0, 0)
    covariance::Matrix{Float64} = zeros(0, 0)
    fval::Float64 = NaN
    steps::Vector{MomModeStep} = MomModeStep[]
    marginal_density::Dict{String, Float64} = Dict{String, Float64}()
    parameters::Vector{Float64} = Float64[]
    Q::Float64 = NaN
    model_moments::Vector{Float64} = Float64[]
    irf_model_varobs::Array{Float64, 3} = zeros(0, 0, 0)
    chains::Union{Nothing, MHChains} = nothing
    statistics::Union{Nothing, MHPosteriorStatistics} = nothing
    metropolis_mean::Vector{Float64} = Float64[]
    metropolis_covariance::Matrix{Float64} = zeros(0, 0)
    convergence = nothing
    mode_check = nothing
    files::Vector{String} = String[]
end

"""
    method_of_moments_results(context = context)

The results of the last `method_of_moments` command ([`IRFMatchingResults`](@ref), or [`MomentsResults`](@ref) for GMM and SMM), `nothing` if there is
none.
"""
method_of_moments_results(context::Context = context) = get(context.workspaces, :method_of_moments, nothing)

# the bounds of the estimated parameters: those of the priors with prior_trunc cut by those of estimated_params (run.m), 0 at least for a
# standard deviation, [-1, 1] for a correlation (set_correct_bounds_for_stderr_corr.m, and set_prior.m)
function irf_matching_bounds(ep::EstimatedParameters, prior_trunc::Float64, bayesian::Bool)
    lb, ub = copy(ep.lower_bound), copy(ep.upper_bound)
    if bayesian
        plb, pub = prior_bounds(ep, prior_trunc)
        lb, ub = max.(lb, plb), min.(ub, pub)
    end
    for (k, t) in enumerate(ep.parametertype)
        t in (EstSDShock, EstVarShock, EstSDMeasurement, EstVarMeasurement) && (lb[k] = max(lb[k], 0.0))
        t in (EstCorrShock, EstCorrMeasurement) && ((lb[k], ub[k]) = (max(lb[k], -1.0), min(ub[k], 1.0)))
    end
    return lb, ub
end

# get_all_parameters.m: the calibrated values of the estimated parameters
function calibrated_estimated_parameters(context::Context)
    work = context.work
    ep = work.estimated_parameters
    return map(eachindex(ep.index)) do k
        i, t = ep.index[k], ep.parametertype[k]
        t == EstParameter && return Float64(work.params[i])
        t in (EstSDShock, EstVarShock) && return sqrt(context.models[1].Sigma_e[i[1], i[2]])
        t in (EstSDMeasurement, EstVarMeasurement) && return sqrt(work.Sigma_m[i[1], i[2]])
        t == EstCorrShock && return Float64(work.Correlation_matrix[i[1], i[2]])
        return Float64(work.Correlation_matrix_ME[i[1], i[2]])
    end
end

# the checks of run.m that all the methods share: the priors (returns whether there are any), varobs, loglinear, trends
function check_mom_inputs(context::Context, method::AbstractString)
    varobs = context.work.observed_variables
    without_prior = [p isa NoPrior for p in context.work.estimated_parameters.prior]
    bayesian = !any(without_prior)
    bayesian || all(without_prior) ||
        error("method_of_moments: Estimation must be either fully Frequentist or fully Bayesian. Maybe you forgot to specify a prior distribution!")
    isempty(varobs) && error("method_of_moments: VAROBS statement is missing!")
    for v in varobs
        is_endogenous(v, context.symboltable) || error("method_of_moments: $v (varobs) is not an endogenous variable")
    end
    allunique(varobs) || error("method_of_moments: a variable is declared more than once in varobs")
    context.work.likelihood.loglinear &&
        error("method_of_moments: The loglinear option is not supported. Please append the required logged variables as auxiliary equations.")
    trends = context.modfileinfo.has_trends || !isempty(get(context.workspaces, :observation_trends, []))
    trends && error("method_of_moments: $method does not allow for trend in data")
    return bayesian
end

# the starting values with those of the option mode_file (Dynare.jl's order)
function mom_mode_file(context::Context, options, names::Vector{String}, perm::Vector{Int}, x0::Vector{Float64})
    path = mom_messages(() -> resolve_mode_file(options.mode_file, model_folder(context)))
    x, _ = mom_messages(() -> check_mode_file(x0[perm], matlab_parameter_name.(names)[perm], read_mode_file(path), options.optimizers[1]))
    return x[invperm(perm)]
end

# the starting values: estimated_params or estimated_params_init, then with use_calibration the calibrated values
# (do_parameter_initialization.m; not a zero for an inverse gamma prior), then the prior means
function irf_matching_initial_values(context::Context, use_calibration::Bool, bayesian::Bool, method::AbstractString = "IRF_MATCHING")
    ep = context.work.estimated_parameters
    x0 = [ismissing(v) ? NaN : Float64(v) for v in ep.initialvalue]
    if use_calibration
        calibrated = calibrated_estimated_parameters(context)
        for k in findall(isnan, x0)
            zero_ig1 = bayesian && calibrated[k] == 0 && prior_hyperparameters(ep, k)[1] == 4
            zero_ig1 || (x0[k] = calibrated[k])
        end
    end
    bayesian && (x0 = [isnan(v) ? μ : v for (v, μ) in zip(x0, declared_prior_means(ep))])
    any(isnan, x0) &&
        error("method_of_moments: Frequentist $method requires all estimated parameters to be initialized, either in an estimated_params or estimated_params_init-block!")
    return x0
end

# check_prior_bounds.m, and the prior density at the starting values (run.m)
function check_irf_matching_start(ep::EstimatedParameters, x0, lb, ub, bayesian::Bool)
    name(k) = check_prior_bounds_name(ep.parametertype[k], ep.name[k])
    out = filter(k -> x0[k] < lb[k] || x0[k] > ub[k], matlab_parameter_order(ep))
    if !isempty(out)
        names = join(name.(out), ", ")
        advice = occursin("CC_", names) ? "\n- correlations to be within theoretical bound of [-1;1]\n- prior_trunc = 0\n" : " prior_trunc = 0. "
        error("Initial value(s) of $names are outside parameter bounds.\nPotentially, you should set$advice" *
              "If you used the mode_file-option, check whether your mode-file is consistent with the priors.")
    end
    bayesian || return nothing
    zero_ig1 = filter(k -> x0[k] == 0 && prior_hyperparameters(ep, k)[1] == 4, eachindex(x0))
    isempty(zero_ig1) ||
        error("Initial value(s) of $(join(name.(zero_ig1), ", ")) is zero. This is not allowed when using an inverse gamma prior.")
    inf_density = filter(k -> isinf(prior_logpdf(ep.prior[k], x0[k])), eachindex(x0))
    if !isempty(inf_density)
        println("The prior density evaluated at the initial values is Inf for the following parameters: " *
                join(matlab_parameter_name.(get_parameter_names(ep)[inf_density]), ", "))
        error("The initial value of the prior is -Inf!")
    end
    return nothing
end

"""
    IRFMatchingProblem

What the mode search and the MCMC evaluate, with the parameters in MATLAB's order: `perm` and `iperm` (`x_matlab = x[perm]`), the bounds `lb`,
`ub`, and one objective per parallel task (each on its own copy of the context, the first on the context itself):
`values[k](x)` is an [`IRFMatchingValue`](@ref). `gradient`: `x -> (gradient, bad)`, for the optimizers that take one (GMM with `analytic_jacobian`), or `nothing`.
"""
struct IRFMatchingProblem
    perm::Vector{Int}
    iperm::Vector{Int}
    lb::Vector{Float64}
    ub::Vector{Float64}
    values::Vector{Function}
    gradient::Union{Nothing, Function}
end
IRFMatchingProblem(perm, iperm, lb, ub, values) = IRFMatchingProblem(perm, iperm, lb, ub, values, nothing)

function IRFMatchingProblem(context::Context, data::IRFMatchingData, options::MomOptions, lb, ub; ntasks::Integer = 1, irf_draws = nothing)
    perm = matlab_parameter_order(context.work.estimated_parameters)
    iperm = invperm(perm)
    # at order 2 each evaluation draws random numbers: one task, in order
    options.solution.order > 1 && (ntasks = 1)
    ensure_model_functions!(context)
    contexts = vcat([context], [deepcopy(context) for _ in 2:ntasks])
    values = Function[(f = irf_matching_objective(c, data, options, lb, ub; irf_draws = irf_draws); x -> f(x[iperm])) for c in contexts]
    return IRFMatchingProblem(perm, iperm, lb[perm], ub[perm], values)
end

# the objective as the optimizers of src/estimation see it: (value, info(1), info(4), no contributions of the periods)
irf_matching_optimizer_objective(f) = x -> (v = f(x); (v.fval, v.info1, v.info4, Float64[]))

"""
    irf_matching_optimize(context, problem, optimizer, x0, options, names; cmaes_rng = Random.default_rng()) -> result

One mode search (matlab/optimization/dynare_minimize_objective.m, Dynare 7.2) from `x0` (MATLAB's order), by the routines of the
`estimation` command: newrat (5), csminwel (4), simulated annealing (2), the simplex (8), CMA-ES (9), SolvOpt (101). The finite differences of
newrat and csminwel run in parallel on the objectives of `problem`; csminwel and SolvOpt take `problem.gradient` instead if there is one. The iterations are printed only with `'verbosity'` in `optim`, as in
the `estimation` command.
"""
function irf_matching_optimize(context::Context, problem::IRFMatchingProblem, optimizer::Int, x0::Vector{Float64}, options::MomOptions,
                               names::Vector{String}; cmaes_rng = Random.default_rng())
    objectives = irf_matching_optimizer_objective.(problem.values)
    f = objectives[1]
    workers = length(objectives) > 1 ? FDWorkers(objectives) : nothing
    bounds = hcat(problem.lb, problem.ub)
    optim = options.optim
    asked = !isempty(optim) && any(p -> p.first == "verbosity" && p.second != 0, read_key_value_string(optim))
    silent = options.silent_optimizer || !asked
    stream = matlab_uniform_stream!(context)
    if optimizer == 5
        o = mom_messages(() -> newrat_options_from_optim(optim))
        fields = fieldnames(NewratOptions)
        o = NewratOptions(; NamedTuple{fields}(Tuple(k == :verbose ? !silent : getfield(o, k) for k in fields))...)
        return newrat(f, x0, bounds, o; workers = workers)
    elseif optimizer == 4
        o = mom_messages(() -> csminwel_options_from_optim(optim, length(x0)))
        fields = fieldnames(CsminwelOptions)
        o = CsminwelOptions(; NamedTuple{fields}(Tuple(k == :verbose ? !silent : getfield(o, k) for k in fields))...)
        return csminwel1(f, x0, o; rng = stream, workers = workers, gradient = problem.gradient)
    elseif optimizer == 8
        o = mom_messages(() -> simplex_options_from_optim(optim))
        fields = fieldnames(SimplexOptions)
        o = SimplexOptions(; NamedTuple{fields}(Tuple(k == :verbose ? !silent : getfield(o, k) for k in fields))...)
        return simplex_optimization_routine(simplex_objective(f), x0, o; rng = stream)
    elseif optimizer == 9
        return cmaes(f, x0, bounds, cmaes_options_from_optim(optim; silent_optimizer = silent, command = "method_of_moments"); rng = cmaes_rng)
    elseif optimizer == 2
        lb, ub = annealing_bounds(bounds, length(x0), options.huge_number)
        return simulated_annealing(f, x0, lb, ub, annealing_options_from_optim(optim; silent_optimizer = silent, command = "method_of_moments");
                                   rng = stream, names = names)
    else
        return solvopt(f, x0, solvopt_options_from_optim(optim; silent_optimizer = silent, command = "method_of_moments"); gradient = problem.gradient)
    end
end

# the Hessian of the objective at x (hessian.m), its inverse and the standard deviations (run.m); NaN where a variance is negative
# (MATLAB goes on with complex numbers)
function irf_matching_hessian(problem::IRFMatchingProblem, x::Vector{Float64})
    values = [y -> f(y).fval for f in problem.values]
    H = dynare_hessian(values[1], x; workers = length(values) > 1 ? FDWorkers(values) : nothing)
    invhess = try
        all(>(0), diag(H)) ? dynare_inverse_hessian(H) : inv(H)
    catch e
        e isa Union{SingularException, LinearAlgebra.LAPACKException} || rethrow()
        fill(NaN, size(H))
    end
    return H, invhess, [v >= 0 ? sqrt(v) : NaN for v in diag(invhess)]
end

"""
    irf_matching_mode!(results, context, problem, x0, options; optimize = irf_matching_optimize, cmaes_rng = Random.default_rng())

The mode searches of `mode_compute` and `additional_optimizer_steps`, each from the end of the one before, then the Hessian at the end
(unless `cova_compute = 0`), its inverse and the Laplace approximation; ported from
matlab/+mom/mode_compute_irf_matching.m and run.m (Dynare 7.2). `x0` is in MATLAB's order. MATLAB saves the mode in
`<model>/method_of_moments/<model>_mode.mat`; Dynare.jl writes no such file.
"""
function irf_matching_mode!(results::IRFMatchingResults, context::Context, problem::IRFMatchingProblem, x0::Vector{Float64},
                            options::MomOptions; optimize = irf_matching_optimize, cmaes_rng = Random.default_rng())
    perm, iperm = problem.perm, problem.iperm
    names = matlab_parameter_name.(results.names)[perm]
    f = problem.values[1]
    x = copy(x0)
    fval = NaN
    H, invhess, std = zeros(0, 0), zeros(0, 0), fill(NaN, length(x))
    for (k, optimizer) in enumerate(options.optimizers)
        if optimizer == 0
            fval = f(x).fval
            iterations, fcount, exitflag, message = 0, 1, 0, "no minimization"
        else
            r = optimize(context, problem, optimizer, x, options, names; cmaes_rng = cmaes_rng)
            x, fval = collect(Float64, r.x), r.fval
            iterations, fcount, message = r.iterations, r.fcount, r.message
            exitflag = r isa NewratResult ? r.exitflag : r.retcode
        end
        @printf("\nMode Compute Iteration %d: Value of minimized moment distance objective function: %12.10f.\n", k, fval)
        std = fill(NaN, length(x))
        if options.verbose
            options.cova_compute && ((H, invhess, std) = irf_matching_hessian(problem, x))
            title = "$(results.bayesian ? "BAYESIAN" : "FREQUENTIST") IRF MATCHING (OPTIM ITERATION $k) VERBOSE"
            estimation_result_table(results.names, x[iperm], std[iperm], title)
        end
        push!(results.steps, MomModeStep(optimizer, x[iperm], fval, iterations, fcount, exitflag, String(message), std[iperm]))
    end
    if options.cova_compute && !options.verbose
        println("\nComputing Hessian at the mode.")
        H, invhess, std = irf_matching_hessian(problem, x)
    end
    results.mode, results.std_at_mode, results.fval = x[iperm], std[iperm], fval
    estimation_result_table(results.names, results.mode, results.std_at_mode, results.bayesian ? "Posterior mode" : "IRF_MATCHING")
    if options.cova_compute
        results.hessian, results.covariance = H[iperm, iperm], invhess[iperm, iperm]
        if results.bayesian
            results.marginal_density["LaplaceApproximation"] = laplace_approximation(results.covariance, f(x).fval)
            @printf("\nLog data density [Laplace approximation] is %f.\n", results.marginal_density["LaplaceApproximation"])
        end
        # check_hessian_at_the_mode.m
        if !(all(isfinite, H) && isposdef(Symmetric(H, :U)))
            at_bound = findall(k -> abs(x[k] - problem.ub[k]) < 1e-10 || abs(x[k] - problem.lb[k]) < 1e-10, eachindex(x))
            @warn "method_of_moments: (minus) the Hessian matrix at the \"mode\" is not positive definite: the variances of the estimated parameters are " *
                  "not positive. You should try to change the initial values of the parameters using the estimated_params_init block, or use " *
                  "another optimization routine." * (isempty(at_bound) ? "" : " The following parameters are at the bound: $(join(names[at_bound], ", ")).")
        end
    end
    return results
end

"""
    irf_matching_mcmc!(results, context, data, options, lb, ub; rng = MHDefaultRandom(), threaded = nothing)

The random-walk Metropolis-Hastings chains after the mode search and the statistics of their draws (the MCMC part of matlab/+mom/run.m,
Dynare 7.2), by the functions of the `estimation` command (`src/estimation/mcmc.jl`): the proposal covariance (`mcmc_jumping_covariance`), the scale
(`mh_jscale` or `mh_tune_jscale`), the chains from points drawn around the mode within the bounds of the priors, proposals outside the bounds
`lb`, `ub` of the mode search rejected, the posterior moments, the modified harmonic mean and the convergence diagnostics. `rng` gives the
normal and uniform draws (MATLAB's, in the parity test). As for `estimation`, each chain has its own random stream and the
chains run in parallel when Julia has several threads.
"""
function irf_matching_mcmc!(results::IRFMatchingResults, context::Context, data::IRFMatchingData, options::MomOptions, lb, ub;
                            rng::MHRandomSource = MHDefaultRandom(), threaded::Union{Nothing, Bool} = nothing)
    ep = context.work.estimated_parameters
    npar = length(ep)
    mode = results.mode
    covariance = mom_messages(() -> mcmc_jumping_covariance(results.covariance, ep, options.mcmc_jumping_covariance))
    isempty(covariance) &&
        error("method_of_moments: the MCMC with mcmc_jumping_covariance = hessian needs the Hessian at the mode (cova_compute = 1)")
    # set_mcmc_prior_bounds.m
    prior_lb, prior_ub = prior_bounds(ep, options.prior_trunc)
    outside = filter(k -> mode[k] < prior_lb[k] || mode[k] > prior_ub[k], eachindex(mode))
    isempty(outside) ||
        error("method_of_moments: Mode value(s) of $(join(results.names[outside], ", ")) are outside parameter bounds" *
              (options.prior_trunc > 0 ? ". Potentially, you should set prior_trunc=0!" : "!"))
    nblck = options.mcmc_chains
    serial = rng isa MHReplayRandom || options.solution.order > 1 || nblck == 1
    threaded = something(threaded, Threads.nthreads() > 1) && !serial
    problem = IRFMatchingProblem(context, data, options, prior_lb, prior_ub; ntasks = threaded ? nblck : 1)
    perm, iperm = problem.perm, problem.iperm
    logposts = [x -> -f(x).fval for f in problem.values]
    jscale = options.mcmc_jscale
    if options.mh_tune_jscale
        jscale = calibrate_mh_scale_parameter(logposts[1], covariance[perm, perm], mode[perm], problem.lb, problem.ub,
                                              MHTuneOptions(target = options.mh_tune_target, guess = options.mh_tune_guess), rng)
        @printf("mh_tune_jscale: mh_jscale has been set equal to %.5g.\n", jscale)
    end
    mh_options = MHOptions(replic = options.mcmc_replic, nblck = nblck, jscale = jscale, init_scale_factor = options.mcmc_init_scale,
                           drop = options.mcmc_drop, conf_sig = options.mcmc_conf_sig)
    own_streams = rng isa MHDefaultRandom && nblck > 1
    chains = with_one_blas_thread(threaded) do
        rwmh_sampler(logposts[1], mode[perm], covariance[perm, perm], problem.lb, problem.ub; proposal_bounds = (lb[perm], ub[perm]),
                     options = mh_options, rng = rng, chain_logposts = threaded ? logposts : nothing,
                     chain_rngs = own_streams ? (() -> MHDefaultRandom(Xoshiro(rand(rng.rng, UInt64)))) : nothing, threaded = threaded)
    end
    # as run.m: the diagnostics first
    names = [check_prior_bounds_name(ep.parametertype[k], ep.name[k]) for k in perm]
    if !options.nodiagnostic
        d = mcmc_convergence_diagnostics(chains.draws, chains.logpost; names = names, mh_drop = options.mcmc_drop, taper_steps = options.taper_steps,
                                         geweke_interval = options.geweke_interval, raftery_lewis = options.raftery_lewis_diagnostics,
                                         raftery_lewis_qrs = options.raftery_lewis_qrs, max_nruns = mh_max_nruns(npar, MHOptions()), order = perm,
                                         display = true, tables = !options.noprint)
        results.convergence = d
        append!(results.files, plot_mcmc_diagnostics(d, estimation_graph_path(context), results_fname(context);
                                                     plotrows = options.brooks_gelman_plotrows, formats = options.graph_format,
                                                     display = GRAPH_DISPLAY[] && !options.nodisplay))
    end
    statistics = mh_posterior_statistics(chains, mh_options)
    results.marginal_density["ModifiedHarmonicMean"] = statistics.log_marginal_density_mhm
    μ, Σ, _, _ = mh_covariance_matrix(chains, mh_options)
    results.metropolis_mean, results.metropolis_covariance = μ[iperm], Σ[iperm, iperm]
    # back to Dynare.jl's order
    results.chains = MHChains(chains.draws[:, iperm, :], chains.logpost, chains.initial[:, iperm], chains.initial_logpost, chains.accepted,
                              chains.jscale, chains.session_replic)
    results.statistics = MHPosteriorStatistics(statistics.mean[iperm], statistics.median[iperm], statistics.var[iperm],
                                               statistics.hpd_lb[iperm], statistics.hpd_ub[iperm], statistics.deciles[iperm, :],
                                               statistics.log_marginal_density_mhm, statistics.acceptance_ratio)
    display_irf_matching_mcmc(results, ep, options)
    options.nograph || append!(results.files, plot_irf_matching_posterior(context, results, options))
    options.sub_draws == 0 && println("'sub_draws' was set to 0. Skipping posterior computations.")
    return results
end

"""
    method_of_moments!(context, field, statements = []; irf_draws = nothing, optimize = irf_matching_optimize,
                       cmaes_rng = Random.default_rng(), mh_rng = MHDefaultRandom(), smm_shocks = nothing, ntasks = mode_search_default_ntasks())

The command `method_of_moments`. With `mom_method = GMM` or `SMM`: [`gmm_smm_estimation!`](@ref). With `mom_method = irf_matching`: the parameters of `estimated_params` that bring the model's impulse responses
closest to those of the block `matched_irfs`, weighted by it and by `matched_irfs_weights`; with priors, the mode of the
posterior kernel and, with `mh_replic > 0`, its MCMC. Ported from matlab/+mom/run.m (Dynare 7.2). The results are an
[`IRFMatchingResults`](@ref) ([`method_of_moments_results`](@ref)); the parameters and the variances of the shocks are left at the mode, or at the
posterior mean after an MCMC. `statements`: all those of the `.mod` file, for the option `use_calibration` of `estimated_params_init`, which
MATLAB keeps in `options_`.

`irf_matching_file` and the options listed in `mom_options.jl` raise an error.

The other keywords are for the parity tests: MATLAB's shocks of the IRFs at order 2 ([`irf_matching_objective`](@ref)), its optimizer's
path, its draws of CMA-ES and of the MCMC; `smm_shocks`: the normal numbers of SMM ([`SMMShocks`](@ref)), for example MATLAB's; `ntasks`: the parallel tasks of the finite differences.
"""
function method_of_moments!(context::Context, field::AbstractDict, statements::AbstractVector = []; irf_draws = nothing,
                            optimize = irf_matching_optimize, cmaes_rng = Random.default_rng(), mh_rng::MHRandomSource = MHDefaultRandom(),
                            smm_shocks = nothing, ntasks::Integer = mode_search_default_ntasks())
    is_discretionary_policy(context) && error_with_discretionary_policy("method_of_moments")
    options = mom_options(field["options"])
    isempty(options.dirname) ||
        return with_results_folder(context, options.dirname) do
            command = merge(field, Dict{String, Any}("options" => filter(p -> p.first != "dirname", field["options"])))
            before = collect(Iterators.takewhile(s -> s !== field, statements))
            method_of_moments!(context, command, before; irf_draws = irf_draws, optimize = optimize, cmaes_rng = cmaes_rng, mh_rng = mh_rng,
                               smm_shocks = smm_shocks, ntasks = ntasks)
        end
    # estimated_params_init(use_calibration), which MATLAB keeps in options_
    before = collect(Iterators.takewhile(s -> s !== field, statements))
    use_calibration = any(s -> s["statementName"] == "estimated_params_init" && get(s, "use_calibration_initialization", false) in (true, 1), before)
    options.method == "IRF_MATCHING" ||
        return gmm_smm_estimation!(context, options, before, use_calibration; smm_shocks = smm_shocks, optimize = optimize, cmaes_rng = cmaes_rng, ntasks = ntasks)
    ep = context.work.estimated_parameters
    println("\n==== Method of Moments Estimation (IRF_MATCHING) ====\n")
    # the checks of run.m, in its order
    length(ep) == 0 && error("method_of_moments: You need to provide an 'estimated_params' block!")
    isempty(matched_irfs(context)) &&
        error("method_of_moments: You need to provide a 'matched_irfs' block for 'mom_method=IRF_MATCHING'!")
    bayesian = check_mom_inputs(context, "IRF_MATCHING")
    options.nodisplay && (GRAPH_DISPLAY[] = false)
    data = irf_matching_data(context)
    length(data.data) < length(ep) &&
        error("method_of_moments: There must be at least as many moments as parameters for a IRF_MATCHING estimation!")

    names = String.(get_parameter_names(ep))
    results = IRFMatchingResults(names = names, data = data, bayesian = bayesian)
    # the starting values
    x0 = irf_matching_initial_values(context, use_calibration, bayesian)
    perm = matlab_parameter_order(ep)
    if !isempty(options.mode_file)
        x0 = mom_mode_file(context, options, names, perm, x0)
    end
    if bayesian && options.plot_priors && !options.nograph
        append!(results.files, plot_priors(context = context, formats = options.graph_format).files)
    end
    lb, ub = irf_matching_bounds(ep, options.prior_trunc, bayesian)
    check_irf_matching_start(ep, x0, lb, ub, bayesian)
    bayesian || options.mcmc_replic == 0 || println("Setting 'mh_replic=0' as you did not declare priors.")

    start = mode_search_steady_state_start(context)
    problem = IRFMatchingProblem(context, data, options, lb, ub; ntasks = ntasks, irf_draws = irf_draws)
    # the objective at the starting values: an error there stops the command, as in MATLAB (print_info.m)
    first_value = problem.values[1](x0[perm])
    if first_value.info1 != 0
        println("method_of_moments: Error in computing the objective function for initial parameter values")
        error("method_of_moments: " * irf_matching_error_message(first_value.info1))
    end
    isnan(first_value.fval) && error("method_of_moments: The initial value of the objective function is NaN!")
    @printf("Initial value of the moment objective function: %6.4f \n\n", first_value.fval)
    print_irf_matching_settings(options, length(ep), length(data.data), bayesian)

    with_one_blas_thread(length(problem.values) > 1) do
        irf_matching_mode!(results, context, problem, x0[perm], options; optimize = optimize, cmaes_rng = cmaes_rng)
    end
    if options.mode_check
        results.mode_check = irf_matching_mode_check(problem, results, ep, options)
        options.nograph || append!(results.files, plot_mode_check(results.mode_check; context = context, formats = options.graph_format))
    end
    results.parameters = copy(results.mode)
    if bayesian && options.mcmc_replic > 0
        irf_matching_mcmc!(results, context, data, options, lb, ub; rng = mh_rng)
        results.parameters = copy(results.statistics.mean)
    end

    # the model at the estimated values, with the IRFs to all the shocks
    value = irf_matching_objective(context, data, options, lb, ub; irf_draws = irf_draws, all_shocks = true)(results.parameters)
    reset_steady_state_start!(context, start)
    if value.info1 != 0
        @warn "method_of_moments: the model has no solution at the estimated values of the parameters (MATLAB Dynare's error code $(value.info1): " *
              "$(irf_matching_error_message(value.info1)))"
    else
        results.Q, results.model_moments, results.irf_model_varobs = value.Q, value.model_moments, value.irf_model_varobs
        options.noprint || display_comparison_irfs(results)
        options.nograph || append!(results.files, graph_comparison_irfs(context, results, options))
    end
    context.workspaces[:method_of_moments] = results
    println("\n==== Method of Moments Estimation (IRF_MATCHING) Completed ====\n")
    return results
end
