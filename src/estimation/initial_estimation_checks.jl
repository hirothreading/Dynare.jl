# The checks of matlab/estimation/initial_estimation_checks.m (Dynare 7.2) that need no evaluation of the
# likelihood: the number of shocks against the number of observed variables, the options that OccBin
# excludes, mh_nblocks and mh_drop, and its warnings; and the likelihood that is a complex
# number (dsge_likelihood.m's info 46). Copyright (C) Dynare Team, GPL-3. Called by
# initial_estimation_checks (estimation.jl). Parity test: test/parity/initial_estimation_checks.

"""
    ComplexLikelihoodError()

The rejection of a point by the objective of the estimation because the likelihood is a complex number
(MATLAB's `info(1)` = 46, `info(4)` = 0.1 in matlab/estimation/dsge_likelihood.m, Dynare 7.2): the
forecast error variance of some period after the presample has a negative determinant (an indefinite
`Sigma_e` or `H` that no check rejects). Thrown by the likelihoods; the mode search's objective returns
the code and the penalty ([`newrat_objective`](@ref)), the posterior density `-Inf`.
"""
struct ComplexLikelihoodError <: Exception end

Base.showerror(io::IO, ::ComplexLikelihoodError) = print(io, estimation_error_message(46))

"""
    initial_estimation_option_checks(context, observations, options)

The checks of matlab/estimation/initial_estimation_checks.m (Dynare 7.2) that come before the
evaluation of the prior and of the likelihood (lines 40-191), with MATLAB's messages and in its order,
once the estimated parameters are set at the initial values:

- OccBin (lines 79-95): `prefilter = 1`, `kalman_algo` 2 and 4 with the piecewise Kalman filter,
  `bayesian_irf` and `moments_varendo` are errors (`fast_kalman_filter`, which Dynare.jl doesn't
  support, is rejected with MATLAB's message by [`occbin_fast_kalman_filter_check`](@ref));
  with the inversion filter (lines 97-108), messages when the number of shocks with a nonzero
  variance is not the number of observed variables, and for each variable with missing observations;
- with `heteroskedastic_filter`, [`heteroskedastic_shocks_check`](@ref) in place of the check of the shocks with a variance
  in the periods after the first;
- the number of declared shocks, then of shocks with a nonzero variance (any sign), each plus the
  number of measurement errors (calibrated or estimated), against the largest number of variables
  observed in a period after the first, and in the first period (lines 130-164); with
  `no_init_estimation_check_first_obs` the first period only gives a message;
- `mh_nblocks` below 1 with `mh_replic > 0`, and `mh_drop` outside [0, 1) (lines 166-172);
- warnings for priors that allow negative standard deviations or correlations above 1 in absolute
  value (line 190, matlab/utilities/estimation/check_prior_stderr_corr_skew.m), for a
  `steady_state_model` block that changes an estimated parameter (line 186) and for parameters without a
  value (line 194).

With `order > 1`, [`nonlinear_estimation_checks`](@ref) comes after those of OccBin. MATLAB's checks of features that Dynare.jl lacks are
left out: `mode_compute = 11`, the slice sampler with `estimate_initial_states_endogenous_prior`,
maximum likelihood.
"""
function initial_estimation_option_checks(context::Context, observations, options::EstimationOptions)
    prefix = "initial_estimation_checks:: "
    work = context.work
    ep = work.estimated_parameters
    Σ = context.models[1].Sigma_e
    exogenous_nbr = context.models[1].exogenous_nbr
    nonzero_shocks = findall(!iszero, diag(Σ))
    varobs = work.observed_variables
    if !isempty(work.occbin.constraints)
        ivf = work.occbin.inversion_filter
        options.prefilter == 1 &&
            error(prefix * "OccBin is incompatible with the prefilter option due to the sample mean generally not corresponding to the steady state with an occasionally binding constraint.")
        !ivf && options.kalman_algo in (2, 4) &&
            error(prefix * "OccBin is incompatible with the selected univariate Kalman filter.")
        options.bayesian_irf && error(prefix * "OccBin is incompatible with the bayesian_irf option.")
        options.moments_varendo && error(prefix * "OccBin is incompatible with the moments_varendo option.")
        if ivf
            length(nonzero_shocks) == length(varobs) ||
                println(prefix * "The IVF requires exactly as many shocks as observables.")
            incomplete = findall(i -> any(ismissing, view(observations, i, :)), axes(observations, 1))
            if !isempty(incomplete)
                println(prefix * "The IVF requires exactly as many shocks as observables.")
                shocks = get_exogenous(context.symboltable)
                for i in incomplete
                    # IVF_shock_observable_mapping: the i-th shock with a nonzero variance
                    # (dynare_estimation_init.m)
                    i <= length(nonzero_shocks) || continue
                    println(prefix * "The data series $(varobs[i]) contains NaN, I am therefore dropping shock " *
                            "$(shocks[nonzero_shocks[i]]) for these time points.")
                end
            end
        end
    end
    # order > 1 (nonlinear_filters/likelihood.jl)
    nonlinear_estimation_checks(context, observations, options)
    # get_matrix_entries_for_psd_check.m: the measurement errors that are calibrated or estimated
    nonzero_me = length(psd_check_entries(work.calibrated_Sigma_m, ep, (EstSDMeasurement, EstVarMeasurement)))
    observed = [count(!ismissing, view(observations, :, t)) for t in axes(observations, 2)]
    maximum_observed = maximum(view(observed, 2:length(observed)); init = 0)
    first_observed = observed[1]
    first_period_ignored = false
    maximum_observed > exogenous_nbr + nonzero_me &&
        error(prefix * "Estimation can't take place because there are less declared shocks than observed variables!")
    if first_observed > exogenous_nbr + nonzero_me
        options.no_init_estimation_check_first_obs ||
            error(prefix * "Estimation can't take place because there are less declared shocks than observed variables in first period!")
        first_period_ignored = true
    end
    # with heteroskedastic_filter, the shocks and the observed variables of each period (heteroskedastic.jl)
    if heteroskedastic_filter(context)
        heteroskedastic_shocks_check(context, observations, nonzero_me)
    elseif maximum_observed > length(nonzero_shocks) + nonzero_me
        error(prefix * "Estimation can't take place because too many shocks have been calibrated with a zero variance!")
    end
    if first_observed > length(nonzero_shocks) + nonzero_me
        options.no_init_estimation_check_first_obs ||
            error(prefix * "Estimation can't take place because too many shocks have been calibrated with a zero variance in first period!")
        first_period_ignored = true
    end
    if first_period_ignored
        println("ESTIMATION_CHECKS: You decided to ignore test of stochastic singularity in first_obs.")
        println("ESTIMATION_CHECKS: If this was not done on purpose (typically when observing a stock variable [capital] in first period, on top of its flow [investment]),")
        println("ESTIMATION_CHECKS: it may lead to a crash or provide undesired/wrong results later on!")
    end
    options.mcmc_replic != 0 && options.mcmc_chains < 1 &&
        error(prefix * "Bayesian estimation cannot be conducted with mh_nblocks=0.")
    0 <= options.mcmc_drop < 1 || error(prefix * "mh_drop must be in [0,1).")
    check_steady_state_changes_parameters(context)
    check_prior_stderr_corr(ep)
    test_for_deep_parameters_calibration(context)
    return nothing
end

# matlab/utilities/estimation/check_steady_state_changes_parameters.m (Dynare 7.2): a warning if the
# steady_state_model block changes the value of an estimated parameter, at the current parameters or with
# the estimated parameters 1% larger. Only such a block can change parameters. A steady state that can't be
# computed is left to the evaluation of the likelihood. The parameters and the steady state are restored.
function check_steady_state_changes_parameters(context::Context)
    (context.modfileinfo.has_steadystate_file && !context.modfileinfo.has_ramsey_model) || return nothing
    ep = context.work.estimated_parameters
    estimated = Int[ep.index[k] for (k, t) in enumerate(ep.parametertype) if t == EstParameter]
    isempty(estimated) && return nothing
    params = context.work.params
    trends = context.results.model_results[1].trends
    saved_params = copy(params)
    saved_steady_state = copy(trends.endogenous_steady_state)
    changed = falses(length(estimated))
    try
        for factor in (1.0, 1.01)
            params .= saved_params
            params[estimated] .*= factor
            before = params[estimated]
            compute_steady_state!(context)
            changed .|= params[estimated] .!= before
            trends.endogenous_steady_state = copy(saved_steady_state)
        end
    catch e
        e isa ModelFunctionsError && rethrow()
    finally
        params .= saved_params
        trends.endogenous_steady_state = saved_steady_state
    end
    if any(changed)
        names = get_parameter(context.symboltable)
        println("\nThe steady state file internally changed the values of the following estimated parameters:")
        foreach(i -> println(names[i]), estimated[changed])
        println("This will override the parameter values and may lead to wrong results.")
        println("Check whether this is really intended.")
        @warn "The steady state file internally changes the values of the estimated parameters."
    end
    return nothing
end

# matlab/test_for_deep_parameters_calibration.m (Dynare 7.2), as initial_estimation_checks.m calls it
function test_for_deep_parameters_calibration(context::Context)
    names = get_parameter(context.symboltable)[findall(isnan, context.work.params)]
    isempty(names) ||
        @warn "Some of the parameters have no value ($(join(names, ", "))) when using initial_estimation_checks. " *
              "If these parameters are not initialized in a steadystate file or a steady_state_model-block, Dynare may not be able to solve the model. " *
              "Note that simul, perfect_foresight_setup, and perfect_foresight_solver do not automatically call the steady state file."
    return nothing
end

# matlab/utilities/estimation/check_prior_stderr_corr_skew.m (Dynare 7.2), without the skewness: the bounds
# of the prior (MATLAB's bayestopt_.p3 and p4; p3 and p4 of a normal prior included)
function check_prior_stderr_corr(ep::EstimatedParameters)
    prior(types) = [prior_support(ep, k) for (k, t) in enumerate(ep.parametertype) if t in types]
    any(b -> b[1] < 0, prior((EstSDShock, EstVarShock))) &&
        @warn "Your prior allows for negative standard deviations for structural shocks. Due to working with variances, Dynare will be able to continue, but it is recommended to change your prior!"
    any(b -> b[1] < 0, prior((EstSDMeasurement, EstVarMeasurement))) &&
        @warn "Your prior allows for negative standard deviations for measurement error. Due to working with variances, Dynare will be able to continue, but it is recommended to change your prior!"
    outside(b) = b[1] < -1 || b[2] > 1
    any(outside, prior((EstCorrShock,))) &&
        @warn "Your prior allows for correlations between structural shocks larger than +-1 and will not integrate to 1 due to truncation. Please change your prior!"
    any(outside, prior((EstCorrMeasurement,))) &&
        @warn "Your prior allows for correlations between measurement errors larger than +-1 and will not integrate to 1 due to truncation. Please change your prior!"
    return nothing
end

# initial_estimation_checks.m:86-88. The option is not supported (translate_estimation_options raises an
# error for it), but with OccBin the message is MATLAB's.
function occbin_fast_kalman_filter_check(context::Context, options)
    !isempty(context.work.occbin.constraints) && get(options, "fast_kalman_filter", false) == true &&
        error("initial_estimation_checks:: OccBin is incompatible with the fast Kalman filter.")
    return nothing
end

# `f()` with the switch to the univariate filter turned off: initial_estimation_checks.m:226-241 makes the
# first evaluation of the likelihood without it, so that a singular forecast error variance (stochastic
# singularity) stops the estimation
function without_univariate_switch(f, context::Context)
    saved = context.work.likelihood
    names = fieldnames(LikelihoodOptions)
    off = :use_univariate_filters_if_singularity_is_detected
    context.work.likelihood =
        LikelihoodOptions(; NamedTuple{names}(Tuple(name == off ? false : getfield(saved, name) for name in names))...)
    try
        return f()
    finally
        context.work.likelihood = saved
    end
end
