# Options of the estimation command around the mode search and its results: additional_optimizer_steps, silent_optimizer, cova_compute,
# consider_only_observed (and its variants), selected_variables_only, dirname.
#
# Ported from MATLAB Dynare 7.2 (Dynare Team, GPL-3+): matlab/estimation/dynare_estimation_1.m (the loop over the optimizers, cova_compute),
# matlab/optimization/dynare_minimize_objective.m (silent_optimizer), matlab/check_list_of_variables.m,
# matlab/estimation/dynare_estimation_init.m and matlab/kalman/store_smoother_results.m (selected_variables_only),
# matlab/estimation/dynare_estimation.m (dirname).

const ESTIMATION_OPTIMIZERS = (0, 2, 4, 5, 8, 9, 101)

# an optimizer of mode_compute or additional_optimizer_steps: the number, or the error for one that Dynare.jl doesn't have
function estimation_optimizer(a, option::AbstractString)
    a isa Integer || error("estimation: $option = $a (a user-defined optimizer) is not supported yet")
    a in ESTIMATION_OPTIMIZERS ||
        error("estimation: $option = $a is not supported yet (only 0, 2 (simulated annealing), 4 (csminwel), " *
              "5 (newrat), 8 (simplex), 9 (CMA-ES) and 101 (SolvOpt))")
    option == "additional_optimizer_steps" && a == 0 && error("estimation: additional_optimizer_steps: Optimization algorithm 0 is unknown!")
    return Int(a)
end

# the options `o` of an optimizer with the fields of `changes`
function with_fields(o::T; changes...) where {T}
    names = fieldnames(T)
    return T(; NamedTuple{names}(Tuple(haskey(changes, n) ? changes[n] : getfield(o, n) for n in names))...)
end

"""
    estimation_optimizer_options(optimizer, options, npar) -> (optimizer, optimizer's options)

An optimizer of `mode_compute` or `additional_optimizer_steps` with its options (`npar` estimated parameters). As in MATLAB the keys of `optim` are those of every
optimizer (dynare_minimize_objective.m reads the same `options_.optim_opt` for each; a key that one doesn't know gives a warning), and
`silent_optimizer` wins over `'verbosity'`.
"""
function estimation_optimizer_options(optimizer::Int, options::EstimationOptions, npar::Int)
    optim, silent = options.optim, options.silent_optimizer
    o = if optimizer == 5
        newrat_options_from_optim(optim; analytic_derivation = options.analytic_derivation)
    elseif optimizer == 4
        csminwel_options_from_optim(optim, npar)
    elseif optimizer == 8
        simplex_options_from_optim(optim)
    elseif optimizer == 9
        estimation_cmaes_options(optim)
    elseif optimizer == 2
        estimation_annealing_options(optim)
    else
        estimation_solvopt_options(optim)
    end
    if silent
        o = optimizer in (4, 5, 8, 9) ? with_fields(o; verbose = false) :
            optimizer == 2 ? with_fields(o; verbosity = 0.0, summary = false) : with_fields(o; verbosity = -1.0)
    end
    return optimizer, o
end

"""
    check_estimation_steps(context, options, sampler; prior_start = false)

The checks of the options of this file and of mcmc_restart.jl before the estimation. MATLAB's errors: no MCMC with
`cova_compute = 0` and the proposal of the Hessian, nor the rotated slice sampler from the mode (check_posterior_sampler_options.m, there
after the mode search). `prior_start`: the MCMC starts from the prior, without a mode search.
"""
function check_estimation_steps(context::Context, options::EstimationOptions, sampler; prior_start::Bool = false)
    mcmc = (options.mcmc_replic > 0 || options.load_mh_file || options.mh_recover) &&
           (prior_start || options.mode_compute != 0 || !isempty(options.mode_file) || options.order > 1)
    if mcmc && !options.cova_compute
        previous = options.load_mh_file && sampler.use_mh_covariance_matrix
        if sampler isa SliceOptions
            sampler.slice_initialize_with_mode && sampler.rotated && isempty(sampler.mode_files) && !previous &&
                error("estimation: Rotated slice cannot start: the Hessian at the mode is not computed (cova_compute = 0)")
        elseif options.mcmc_jumping_covariance == "hessian" && !previous
            error("estimation: I cannot start the MCMC because the Hessian of the posterior kernel at the mode was not computed " *
                  "(cova_compute = 0) or there is no previous MCMC to load. MCMC cannot start")
        end
    end
    if options.mode_check && options.huge_number != HUGE_NUMBER && any(isinf, vcat(mode_search_bounds(context)...))
        # mode_check.m puts -1e-6*huge_number in the place of an infinite bound; mode_check_grid has MATLAB's default
        error("estimation: huge_number with mode_check and a parameter with an infinite bound is not supported yet")
    end
    previous_files = (options.mh_initialize_from_previous_mcmc_directory, options.mh_initialize_from_previous_mcmc_record,
                      options.mh_initialize_from_previous_mcmc_prior)
    if any(!isempty, previous_files) && !options.mh_initialize_from_previous_mcmc
        @warn "estimation: mh_initialize_from_previous_mcmc_directory, _record and _prior have no effect without mh_initialize_from_previous_mcmc (as in MATLAB Dynare)"
    end
    options.load_results_after_load_mh && !options.load_mh_file &&
        @info "estimation: load_results_after_load_mh has no effect without load_mh_file (as in MATLAB Dynare)"
    return nothing
end

const OPTIMIZER_LABELS = Dict(2 => "simulated annealing", 4 => "csminwel", 5 => "newrat", 8 => "simplex", 9 => "cmaes", 101 => "solvopt")

"""
    estimation_mode_search!(context, searches, x0, observations, varobs, options; cmaes_rng = Random.default_rng())

The mode searches of `mode_compute` and `additional_optimizer_steps` (`searches`: [`estimation_optimizer_options`](@ref)), each from the
end of the one before (dynare_estimation_1.m, lines 231-328, Dynare 7.2). MATLAB computes the Hessian after each search and uses the last one: here it
is computed after the last only, and not at all with `cova_compute = 0`. Every evaluation of every search starts the computation of the
steady state from the same point, MATLAB's `oo_.steady_state`. The random numbers of csminwel and simulated annealing go on from one
search to the next ([`matlab_uniform_stream!`](@ref)). What MATLAB stores in `oo_.posterior.optimization.optimization_info` is in
[`estimation_optimization_info`](@ref). Returns the mode, its standard deviations and its covariance.
"""
function estimation_mode_search!(context::Context, searches, x0, observations, varobs, options::EstimationOptions;
                                 cmaes_rng = Random.default_rng())
    steady_state = mode_search_steady_state_start(context)
    x = Float64.(collect(x0))
    infos = NamedTuple[]
    local std, covariance
    try
        for (k, (optimizer, o)) in enumerate(searches)
            reset_steady_state_start!(context, steady_state)
            context.workspaces[:hessian_after_search] = options.cova_compute && k == length(searches)
            t0 = time()
            res, x, std, covariance = if optimizer == 5
                posterior_mode_newrat!(context, x, observations, varobs; options = o)
            elseif optimizer == 8
                posterior_mode_simplex!(context, x, observations, varobs; options = o)
            elseif optimizer == 9
                posterior_mode_cmaes!(context, x, observations, varobs; options = o, rng = cmaes_rng)
            elseif optimizer == 2
                posterior_mode_annealing!(context, x, observations, varobs; options = o)
            elseif optimizer == 101
                posterior_mode_solvopt!(context, x, observations, varobs; options = o)
            else
                posterior_mode_csminwel!(context, x, observations, varobs; options = o, rng = matlab_uniform_stream!(context))
            end
            iterations = optimizer == 2 ? res.fcount : res.iterations
            push!(infos, (algorithm = optimizer, fval = res.fval, mode = copy(x), runtime = time() - t0, iterations = iterations,
                          funcCount = res.fcount, exitflag = res isa NewratResult ? res.exitflag : res.retcode, message = String(res.message)))
            options.display || continue
            if options.silent_optimizer
                @printf("\nFinal value of minus the log posterior (or likelihood):%f \n", res.fval)
            else
                println("$(OPTIMIZER_LABELS[optimizer]): $(res.message) (", optimizer == 2 ? "" : "$(res.iterations) iterations, ",
                        "$(res.fcount) evaluations; minus log posterior $(res.fval))")
            end
        end
    finally
        delete!(context.workspaces, :hessian_after_search)
    end
    context.workspaces[:optimization_info] = infos
    return x, std, covariance
end

"""
    estimation_optimization_info(context = context)

What the last mode search of `estimation` did, one element per optimizer (`mode_compute`, then `additional_optimizer_steps`), as MATLAB's
`oo_.posterior.optimization.optimization_info` (`.stage_<k>` with several): `runtime`, `iterations`, `funcCount`, `exitflag`, `message`,
with the optimizer (`algorithm`), the value `fval` (minus the log posterior) and the point `mode` where it stopped. Empty before one.
"""
estimation_optimization_info(context::Context = context) = get(context.workspaces, :optimization_info, NamedTuple[])

"""
    store_mode_without_hessian!(context, mode)

Stores the posterior mode with `cova_compute = 0`, as dynare_estimation_1.m: standard deviations `NaN`, no covariance and no Laplace approximation.
"""
function store_mode_without_hessian!(context::Context, mode)
    results = context.results.model_results[1].estimation
    set_estimated_parameters!(context, mode)
    delete!(results.marginal_density, "LaplaceApproximation")
    results.posterior_mode = collect(Float64, mode)
    results.posterior_mode_std = fill(NaN, length(mode))
    results.posterior_mode_covariance = zeros(0, 0)
    return results.posterior_mode, results.posterior_mode_std, results.posterior_mode_covariance
end

# no mode (mh_posterior_mode_estimation before its MCMC)
function clear_posterior_mode!(results)
    results.posterior_mode = Float64[]
    results.posterior_mode_std = Float64[]
    results.posterior_mode_covariance = zeros(0, 0)
    delete!(results.marginal_density, "LaplaceApproximation")
    return nothing
end

# the mode file, whose Hessian isn't needed with cova_compute = 0 (check_mode_file stops without one)
function estimation_mode_file(path::AbstractString, options::EstimationOptions)
    mf = read_mode_file(path)
    options.cova_compute || mf.hh !== nothing || mf.invhess !== nothing || return ModeFile(
        mf.xparam1, mf.parameter_names, Matrix{Float64}(I, length(mf.xparam1), length(mf.xparam1)), nothing, mf.path)
    return mf
end

"""
    estimation_variables(context, options, variables)

The variables of the posterior analyses and forecasts of `estimation` (`options_.varlist`; ported from
matlab/check_list_of_variables.m, Dynare 7.2): the list after the command, or that of `consider_all_endogenous` (without the
auxiliary variables), `consider_all_endogenous_and_auxiliary` or `consider_only_observed`; a list with one of these options is MATLAB's
error. Empty: no list (MATLAB then asks, or takes all the endogenous variables). With `dsge_var` and `bayesian_irf`, the observed
variables ([`dsge_var_variables`](@ref)).
"""
function estimation_variables(context::Context, options::EstimationOptions, variables::Vector{String})
    options.dsge_var && options.bayesian_irf && return dsge_var_variables(context, options, variables)
    isempty(options.endo_vars) && return unique(variables)
    isempty(variables) ||
        error("estimation: You cannot use the consider_all_endogenous, consider_all_endogenous_and_auxiliary or " *
              "consider_only_observed options when listing variables after the estimation command")
    options.endo_vars == "only_observed_variables" && return String.(context.work.observed_variables)
    endo = String.(get_endogenous(context.symboltable))
    return options.endo_vars == "all_endogenous_variables" ? endo[1:context.models[1].original_endogenous_nbr] : endo
end

"""
    select_smoother_variables!(context, options, variables, previous)

With `selected_variables_only`, the results of the classical smoother (`results.estimation.smoother`, [`SmootherResults`](@ref)) for `variables`
only, in declaration order; all the shocks stay. Ported from matlab/estimation/dynare_estimation_init.m (lines 380-394) and
matlab/kalman/store_smoother_results.m (Dynare 7.2). As in MATLAB, the option is ignored, with a message, with a forecast without MCMC; without a list, no
variable is kept, unless an option asks for one (`smoother`, `filter_step_ahead`, `forecast`, `bayesian_irf`, `moments_varendo`): all the
endogenous variables then (MATLAB without interaction). The k-step ahead variances and the decomposition by shock are restricted too; the
variances of the filter (`filter_covariance`) and `state_uncertainty` keep all the variables, as MATLAB's.
"""
function select_smoother_variables!(context::Context, options::EstimationOptions, variables::Vector{String}, previous)
    options.selected_variables_only || return nothing
    if options.forecast > 0 && options.mcmc_replic == 0 && !options.load_mh_file
        println("\nEstimation: The selected_variables_only option is incompatible with classical forecasts. It will be ignored.")
        return nothing
    end
    results = context.results.model_results[1].estimation
    s = results.smoother
    # no smoother ran (`previous`: the results before this estimation)
    (s isa SmootherResults && s !== previous) || return nothing
    asked = options.smoother || !isempty(options.filter_step_ahead) || options.forecast > 0 || options.bayesian_irf || options.moments_varendo
    if isempty(variables) && asked
        variables = String.(get_endogenous(context.symboltable))[1:context.models[1].original_endogenous_nbr]
    end
    missing_names = setdiff(variables, s.endogenous_names)
    isempty(missing_names) || error("estimation: $(join(missing_names, ", ")) is not an endogenous variable")
    k = findall(in(variables), s.endogenous_names)
    sub(m::AbstractMatrix) = isempty(m) ? m : m[:, k]
    selected = SmootherResults(s.endogenous_names[k], s.exogenous_names, s.observed_names, sub(s.smoothed_variables), sub(s.updated_variables),
                               sub(s.filtered_variables), s.filter_step_ahead,
                               isempty(s.filtered_variables_k_step_ahead) ? s.filtered_variables_k_step_ahead :
                               s.filtered_variables_k_step_ahead[:, k, :],
                               s.smoothed_shocks, s.smoothed_measurement_errors, s.state_uncertainty, s.initial_state[k])
    info = results.smoother_info
    if info isa CalibSmootherInfo
        names = fieldnames(CalibSmootherInfo)
        changed = Dict{Symbol, Any}()
        info.k_step_ahead_variances === nothing || (changed[:k_step_ahead_variances] = info.k_step_ahead_variances[:, k, k, :])
        info.filter_decomposition === nothing || (changed[:filter_decomposition] = info.filter_decomposition[:, k, :, :])
        isempty(changed) || (results.smoother_info = CalibSmootherInfo((get(changed, n, getfield(info, n)) for n in names)...))
    end
    store_smoother_results!(context, selected)
    return nothing
end

"""
    with_results_folder(f, context, dname)

`f()` with the folder `dname` (the option `dirname`) in the place of the model's, `<model>`, for what the estimation writes: `metropolis`,
`graphs` and `output` (matlab/estimation/dynare_estimation.m: `M_.dname`). A relative name is one of the folder of the `.mod` file. The other
commands and the saved context (`<model>/output/<model>.jls`) keep the model's folder, unlike MATLAB, where `M_.dname` stays for the commands after.
"""
function with_results_folder(f, context::Context, dname::AbstractString)
    isempty(dname) && return f()
    path = context.modfileinfo.modfilepath
    # what is read from the model's folder on demand
    equation_labels(context)
    steadystate_flag(context)
    context.modfileinfo.modfilepath = normpath(joinpath(Base.dirname(path), dname))
    context.workspaces[:results_fname] = basename(path)
    context.workspaces[:model_folder] = Base.dirname(path)
    context.workspaces[:model_path] = path
    try
        return f()
    finally
        context.modfileinfo.modfilepath = path
        delete!(context.workspaces, :results_fname)
        delete!(context.workspaces, :model_folder)
        delete!(context.workspaces, :model_path)
    end
end

# the name of the model in the names of the files of a results folder (M_.fname)
results_fname(context::Context) = get(context.workspaces, :results_fname, basename(context.modfileinfo.modfilepath))::String
# the folder of the .mod file, for the files that the options name
model_folder(context::Context) = get(context.workspaces, :model_folder, Base.dirname(context.modfileinfo.modfilepath))::String

# `f()` with the model's own folder, whatever `dirname`: the solution at order 2 and 3 reads the preprocessor's files there
function with_model_path(f, context::Context)
    path = context.modfileinfo.modfilepath
    context.modfileinfo.modfilepath = get(context.workspaces, :model_path, path)
    try
        return f()
    finally
        context.modfileinfo.modfilepath = path
    end
end
