# The posterior analyses of the estimation command after an MCMC: the choice of the parameter
# draws (sub_draws), posterior IRFs (bayesian_irf) and posterior theoretical moments
# (moments_varendo). Ported from Dynare 7.2 (Dynare Team, GPL-3+): matlab/estimation/
# set_number_of_subdraws.m, get_posterior_subsample.m, CutSample.m, prior_posterior_statistics.m
# (which draws), PosteriorIRF.m, PosteriorIRF_core1.m, matlab/moments/compute_moments_varendo.m,
# matlab/estimation/posterior_analysis.m, dsge_simulated_theoretical_covariance.m,
# dsge_simulated_theoretical_variance_decomposition.m,
# dsge_simulated_theoretical_conditional_variance_decomposition.m, covariance_mc_analysis.m,
# correlation_mc_analysis.m, variance_decomposition_mc_analysis.m,
# conditional_variance_decomposition_mc_analysis.m, posterior_moments.m.

"""
    posterior_number_of_subdraws(replic, nblck, drop, sub_draws, max_subsample_draws)
        -> (B, error_flag, per_chain)

MATLAB's set_number_of_subdraws.m (Dynare 7.2): the number of parameter draws of the posterior
analyses, `sub_draws` if given (`sub_draws < 0`: not given), otherwise
`min(posterior_max_subsample_draws, kept draws of all chains)`; `per_chain` the kept draws of each
chain (`replic` draws per chain, `drop` share dropped). `error_flag` is set when `sub_draws` exceeds
the kept draws times `nblck` (as MATLAB's code, which multiplies the number of draws of all
chains by the number of chains once more; the manual speaks of the available draws).
"""
function posterior_number_of_subdraws(replic::Integer, nblck::Integer, drop::Real, sub_draws::Integer,
                                      max_subsample_draws::Integer)
    per_chain = replic - floor(Int, drop * replic)
    number_of_draws = per_chain * nblck
    if sub_draws < 0
        return min(max_subsample_draws, number_of_draws), false, per_chain
    end
    return Int(sub_draws), sub_draws > number_of_draws * nblck, per_chain
end

"""
    posterior_subsample(chains, drop, B; uniform = () -> rand(), max_nruns = typemax(Int))
        -> (draws, chain, index)

MATLAB's get_posterior_subsample.m (Dynare 7.2): `B` parameter draws taken at random, with
replacement, from the kept draws (`drop` share of each chain dropped, CutSample.m): for each, a
chain `ceil(u1 * nblck)` and a kept draw `ceil(u2 * kept per chain)`, `u1`, `u2` from `uniform()`
in this order; then sorted (stably) by MATLAB's draw file (`max_nruns` draws per file, see
[`mh_max_nruns`](@ref)) and chain, as MATLAB reads them. Returns the draws (B × parameters, in the
order of the parameters of `chains`) and, for each, its chain and its index in the chain.
"""
function posterior_subsample(chains::MHChains, drop::Real, B::Integer; uniform = () -> rand(),
                             max_nruns::Integer = typemax(Int))
    replic, npar, nblck = size(chains.draws)
    first = mh_first_draw(replic, drop)
    number_of_draws = replic - floor(Int, drop * replic)
    first_file = cld(first, max_nruns)
    first_line = first - (first_file - 1) * max_nruns
    address = Vector{NTuple{3, Int}}(undef, B)     # (file, chain, draw)
    for k in 1:B
        c = ceil(Int, uniform() * nblck)
        d = ceil(Int, uniform() * number_of_draws)
        file = d <= max_nruns - first_line + 1 ? first_file :
               first_file + cld(d - (max_nruns - first_line + 1), max_nruns)
        address[k] = (file, c, d)
    end
    sort!(address; by = a -> (a[1], a[2]), alg = MergeSort)
    chain = [a[2] for a in address]
    index = [first + a[3] - 1 for a in address]
    draws = Matrix{Float64}(undef, B, npar)
    for k in 1:B
        draws[k, :] = chains.draws[index[k], :, chain[k]]
    end
    return draws, chain, index
end

"""
    posterior_statistics_draws(chains, drop, B; uniform = () -> rand(), max_nruns = typemax(Int))

The parameter draws of the smoother and forecasts after an MCMC (prior_posterior_statistics.m,
Dynare 7.2): when `B` equals the number of kept draws of one chain, the kept draws of all chains,
chain after chain, of which the first `B` are used (MATLAB compares `sub_draws` with the draws of
one chain, then loops over the first `B` rows of all the draws); otherwise
[`posterior_subsample`](@ref).
"""
function posterior_statistics_draws(chains::MHChains, drop::Real, B::Integer; uniform = () -> rand(),
                                    max_nruns::Integer = typemax(Int))
    replic, npar, nblck = size(chains.draws)
    per_chain = replic - floor(Int, drop * replic)
    if B == per_chain
        first = mh_first_draw(replic, drop)
        x = reduce(vcat, [chains.draws[first:end, :, b] for b in 1:nblck])
        return x[1:B, :]
    end
    return posterior_subsample(chains, drop, B; uniform = uniform, max_nruns = max_nruns)[1]
end

"""
    posterior_solve!(context, θ, problem; variance = false)

Solves the model at the parameter draw `θ` (Dynare.jl's order) for the posterior analyses: the
steady state, the first-order decision rule and, with `variance`, the unconditional variance (the
stationary variables), by evaluating the log posterior `problem` (a
[`DSGELogPosteriorDensity`](@ref)). Returns `false` if the model can't be solved there.
"""
function posterior_solve!(context::Context, θ, problem; variance::Bool = false)
    isfinite(problem(θ)) || return false
    results = context.results.model_results[1]
    # the unconditional variance (stationary variables) is computed by the likelihood with lik_init = 1 only
    if variance && context.work.likelihood.lik_init != 1
        LRE = LinearRationalExpectations
        compute_variance!(results.linearrationalexpectations, context.models[1].Sigma_e,
                          workspace(LRE.VarianceWs, context))
    end
    return true
end

"""
    posterior_solver(context, observations, varobs; variance = false) -> solve

`solve(θ)` gives the decision rule at the parameter draw `θ` (Dynare.jl's order), a [`StochSimulDecisionRule`](@ref), or `nothing` if the model can't be
solved there; every solution starts from the same steady state, as MATLAB's. The rule is of order 1 ([`posterior_solve!`](@ref)); with a
[`NonlinearSample`](@ref), of the order of the estimation (posterior_analysis_nonlinear.jl).
"""
function posterior_solver(context::Context, observations, varobs; variance::Bool = false)
    problem = DSGELogPosteriorDensity(context, observations, varobs)
    start = mode_search_steady_state_start(context)
    results = context.results.model_results[1]
    return function (θ)
        reset_steady_state_start!(context, start)
        posterior_solve!(context, θ, problem; variance = variance) || return nothing
        return StochSimulDecisionRule(context.models[1], [Matrix{Float64}(results.linearrationalexpectations.g1)], 1,
                                      copy(results.trends.endogenous_steady_state))
    end
end

# MATLAB's error message of PosteriorIRF_core1.m for a draw where the model can't be solved
posterior_unsolvable(what) = error("$what :: Dynare is unable to solve the model with sample posterior")

"""
    PosteriorIRFResults

The posterior IRFs of `estimation(bayesian_irf)` (MATLAB: `oo_.PosteriorIRF.dsge`): for each
period, variable of `variables` and shock of `shocks` (MATLAB's `irf_shocks`, all shocks by
default), the [`PosteriorMoments`](@ref) over the parameter draws `draws` (draws × estimated
parameters, Dynare.jl's order) of the response to a one-standard-deviation shock (orthogonalised
by the lower Cholesky factor of the shocks' covariance; with `relative_irf`, 100 times the response
divided by the shock's standard deviation). With `order` 2 or 3: the generalised impulse
responses, and with `relative_irf` those to a shock of 0.01 (not multiplied by 100). Arrays periods × variables × shocks; `deciles`
9 × periods × variables × shocks. MATLAB's field `<variable>_<shock>` is
`(variable index, shock index)` here.
"""
struct PosteriorIRFResults
    variables::Vector{String}
    shocks::Vector{String}
    irf::PosteriorMoments
    draws::Matrix{Float64}
end

"""
    posterior_irf(context, draws, observations, varobs; variables, irf = 40, irf_shocks = String[],
                  relative_irf = false, conf_sig = 0.9, display = true,
                  pruning = false, replic = 50, drop = 100, irf_draws = nothing) -> PosteriorIRFResults

The posterior IRFs, at the order of the estimation (ported from matlab/estimation/PosteriorIRF.m and
PosteriorIRF_core1.m, Dynare 7.2): at each parameter draw, the IRFs of `stoch_simul` (MATLAB's
irf.m: the decision rule from the steady state, a shock in the first period) to each shock of
`irf_shocks` whose standard deviation (diagonal of the lower Cholesky factor) exceeds 5e-7 (zero
otherwise); a response whose range over the periods is at most 1e-12 is stored as zero. A draw
where the model can't be solved stops with MATLAB's error. Then the posterior mean, median,
variance, HPD interval (`conf_sig`, MATLAB's `mh_conf_sig`) and deciles of each response.

At order 2 and 3 (`observations` a [`NonlinearSample`](@ref)) the responses are irf.m's generalised impulse responses, with or without `pruning`: the mean over
`replic` pairs of simulations with random shocks, after `drop` periods (options_.replic and options_.drop, which the estimation command doesn't have: MATLAB's
defaults here). `irf_draws(b, i, j)`: the shocks of the parameter draw `b`, shock `i` and replication `j`, for the parity tests. Simulations that explode
(without pruning) leave a response of NaN, which MATLAB stores as zero; Dynare.jl does the same with a warning.
"""
function posterior_irf(context::Context, draws::AbstractMatrix, observations, varobs; variables::Vector{String},
                       irf::Integer = 40, irf_shocks::Vector{String} = String[], relative_irf::Bool = false,
                       conf_sig::Real = 0.9, display::Bool = true, pruning::Bool = false, replic::Integer = 50,
                       drop::Integer = 100, irf_draws = nothing)
    model = context.models[1]
    endo = String.(get_endogenous(context.symboltable))
    exo = String.(get_exogenous(context.symboltable))
    irf > 0 || (irf = 40)          # PosteriorIRF.m: irf = 0 means 40
    ivar = [let k = findfirst(==(v), endo); k === nothing ? error("PosteriorIRF :: $v is not a declared endogenous variable!") : k end
            for v in variables]
    ishocks = isempty(irf_shocks) ? collect(1:length(exo)) :
              sort(unique([let k = findfirst(==(s), exo); k === nothing ? error("estimation: irf_shocks: $s is not an exogenous variable") : k end
                           for s in irf_shocks]))
    B = size(draws, 1)
    nvar = length(ivar)
    stock = zeros(irf, nvar, length(ishocks), B)
    solve = posterior_solver(context, observations, varobs)
    explosive = 0
    for b in 1:B
        dr = solve(collect(Float64, draws[b, :]))
        dr === nothing && posterior_unsolvable("PosteriorIRF")
        order = dr.order
        SS = lower_cholesky_covariance(model.Sigma_e)
        for (k, i) in enumerate(ishocks)
            SS[i, i] > 5e-7 || continue
            if order == 1
                y = Dynare.irf(dr, SS[:, i], irf, 0, 1, 1, false)
                relative_irf && (y .*= 100 / SS[i, i])
            else
                e1 = relative_irf ? SS[:, i] ./ SS[i, i] ./ 100 : SS[:, i]
                y = Dynare.irf(dr, e1, irf, drop, replic, order, pruning; Σ = model.Sigma_e,
                               draws = irf_draws === nothing ? nothing : j -> irf_draws(b, i, j))
                explosive += any(isnan, y)
            end
            for (j, iv) in enumerate(ivar)
                r = view(y, iv, :)
                # MATLAB's max and min leave NaN out (and give NaN when there is nothing else)
                lowest, highest = minimum(x -> isnan(x) ? Inf : x, r), maximum(x -> isnan(x) ? -Inf : x, r)
                highest - lowest > 1e-12 && (stock[:, j, k, b] .= r)
            end
        end
    end
    explosive == 0 ||
        @warn "PosteriorIRF: the simulations of $explosive responses (parameter draws times shocks) were explosive: as in MATLAB Dynare, a response without any finite value counts as zero in the " *
              "posterior statistics. Use pruning"
    display && println("Posterior IRFs: $B parameter draws")
    return PosteriorIRFResults(copy(variables), exo[ishocks], posterior_moments_array(stock, conf_sig), Matrix{Float64}(draws))
end

"""
    PosteriorTheoreticalMomentsResults

The posterior theoretical moments of `estimation(moments_varendo)` (MATLAB:
`oo_.PosteriorTheoreticalMoments.dsge`), [`PosteriorMoments`](@ref) over the parameter draws
`draws`:
- `covariance`: variables × variables (MATLAB stores the pairs `(i, j)`, `j >= i`);
- `contemporaneous_correlation` (with the `contemporaneous_correlation` option; MATLAB's field
  `contemporeaneous_correlation`): from the covariance of each draw, 0 where the covariance is 0;
- `correlation`: variables × variables × lags, the autocorrelation `corr(y_i(t), y_j(t-k))`
  (`ar` lags);
- `variance_decomposition` (more than one shock and no `nodecomposition`): variables × shocks, as a
  share (MATLAB displays it in percent);
- `conditional_variance_decomposition` (the `conditional_variance_decomposition` option):
  variables × `steps` × shocks.
"""
struct PosteriorTheoreticalMomentsResults
    variables::Vector{String}
    shocks::Vector{String}
    covariance::PosteriorMoments
    contemporaneous_correlation::Union{Nothing, PosteriorMoments}
    correlation::Union{Nothing, PosteriorMoments}
    variance_decomposition::Union{Nothing, PosteriorMoments}
    conditional_variance_decomposition::Union{Nothing, PosteriorMoments}
    steps::Vector{Int}
    draws::Matrix{Float64}
end

"""
    posterior_theoretical_moments(context, draws, observations, varobs; variables, ar = 5,
                                  conditional_variance_decomposition = Int[],
                                  contemporaneous_correlation = false, nodecomposition = false,
                                  conf_sig = 0.9, display = true)

The posterior theoretical moments at order 1 (ported from matlab/moments/compute_moments_varendo.m
and the posterior_analysis.m family, Dynare 7.2): at each parameter draw the theoretical moments
of `stoch_simul` (th_autocovariances.m, conditional_variance_decomposition.m), then the
posterior mean, median, variance, HPD interval (`conf_sig`) and deciles of each. Measurement
errors (MATLAB adds decompositions with them) raise an error.
"""
function posterior_theoretical_moments(context::Context, draws::AbstractMatrix, observations, varobs;
                                       variables::Vector{String}, ar::Integer = 5,
                                       conditional_variance_decomposition::Vector{Int} = Int[],
                                       contemporaneous_correlation::Bool = false, nodecomposition::Bool = false,
                                       conf_sig::Real = 0.9, display::Bool = true)
    model = context.models[1]
    endo = String.(get_endogenous(context.symboltable))
    exo = String.(get_exogenous(context.symboltable))
    any(!=(0), context.work.Sigma_m) &&
        error("estimation: moments_varendo with measurement errors is not supported yet")
    ivar = [let k = findfirst(==(v), endo); k === nothing ? error("estimation: $v is not an endogenous variable") : k end
            for v in variables]
    any(<=(0), conditional_variance_decomposition) &&
        error("Conditional variance decomposition: All periods must be strictly positive")
    steps = conditional_variance_decomposition
    nvar = length(ivar)
    nx = model.exogenous_nbr
    decomposition = nx > 1 && !nodecomposition
    B = size(draws, 1)
    cov = zeros(nvar, nvar, B)
    corr = zeros(nvar, nvar, ar, B)
    vd = decomposition ? zeros(nvar, nx, B) : zeros(0, 0, 0)
    cvd = isempty(steps) ? zeros(0, 0, 0, 0) : zeros(nvar, length(steps), nx, B)
    options = StochSimulOptions(nar = ar, nodecomposition = !decomposition, display = false)
    solve = posterior_solver(context, observations, varobs; variance = true)
    for b in 1:B
        dr = solve(collect(Float64, draws[b, :]))
        dr === nothing && posterior_unsolvable("compute_moments_varendo")
        mom = theoretical_moments(context, dr, ivar, copy(variables), options)
        cov[:, :, b] = mom.var
        for k in 1:ar
            corr[:, :, k, b] = isempty(mom.autocorr) ? fill(NaN, nvar, nvar) : mom.autocorr[k]
        end
        decomposition && (vd[:, :, b] = mom.variance_decomposition ./ 100)
        isempty(steps) || (cvd[:, :, :, b] = Dynare.conditional_variance_decomposition(dr, model.Sigma_e, steps, ivar))
    end
    ccorr = contemporaneous_correlation ? posterior_moments_array(contemporaneous_correlations(cov), conf_sig) : nothing
    display && println("Posterior theoretical moments: $B parameter draws")
    return PosteriorTheoreticalMomentsResults(
        copy(variables), exo, posterior_moments_array(cov, conf_sig), ccorr,
        ar > 0 ? posterior_moments_array(corr, conf_sig) : nothing,
        decomposition ? posterior_moments_array(vd, conf_sig) : nothing,
        isempty(steps) ? nothing : posterior_moments_array(cvd, conf_sig),
        copy(steps), Matrix{Float64}(draws))
end

# the correlation matrices of the covariance matrices cov[:, :, b] (covariance_mc_analysis.m): 0 where the covariance is 0
function contemporaneous_correlations(cov::AbstractArray{Float64, 3})
    c = similar(cov)
    for b in axes(cov, 3), j in axes(cov, 2), i in axes(cov, 1)
        c[i, j, b] = cov[i, j, b] == 0 ? 0.0 : cov[i, j, b] / (sqrt(cov[i, i, b]) * sqrt(cov[j, j, b]))
    end
    return c
end

"""
    posterior_irf_results(context = context)

The results of the last `estimation(bayesian_irf)` ([`PosteriorIRFResults`](@ref)), `nothing` if
there are none.
"""
posterior_irf_results(context::Context = context) = get(context.workspaces, :posterior_irf, nothing)

"""
    posterior_moments_results(context = context)

The results of the last `estimation(moments_varendo)`
([`PosteriorTheoreticalMomentsResults`](@ref)), `nothing` if there are none (at order 2 and 3 MATLAB and Dynare.jl compute them with
`pruning` only).
"""
posterior_moments_results(context::Context = context) = get(context.workspaces, :posterior_moments, nothing)

"""
    estimation_mcmc!(context, observations, varobs, mode, mode_covariance, options, var_list; mcmc_mode = false)

The MCMC part of the `estimation` command (matlab/estimation/dynare_estimation_1.m, Dynare 7.2,
lines 432-590): the tuning of the proposal's scale (`mh_tune_jscale`), the sampler (a new run, or
with `load_mh_file` the previous run's chains continued, with `mh_recover` an interrupted run
completed; the files are in `<model>/metropolis`), the posterior statistics, then, unless
`sub_draws = 0`, the posterior IRFs (`bayesian_irf`), the posterior theoretical moments
(`moments_varendo`) and the smoother and forecasts at the parameter draws (`smoother`,
`filter_step_ahead`, `forecast`). The IRFs and moments are stored in `context.workspaces`
(accessors [`posterior_irf_results`](@ref), [`posterior_moments_results`](@ref)); with OccBin
constraints MATLAB skips them with a message, as here.

With `mh_initialize_from_previous_mcmc` a new run starts from the last points of another ([`read_previous_mcmc`](@ref)). With
`load_results_after_load_mh` (`load_mh_file`, `mh_replic = 0`) the results of the previous estimation take the place of the statistics of its draws
([`read_mcmc_results`](@ref)): they are returned, `nothing` otherwise. `mcmc_mode`: with `mh_posterior_mode_estimation`, only the posterior mode
is computed from the draws ([`store_mcmc_mode!`](@ref)).
"""
function estimation_mcmc!(context::Context, observations, varobs, mode, mode_covariance, options::EstimationOptions,
                          var_list::Vector{String}; mcmc_mode::Bool = false)
    results = context.results.model_results[1]
    ep = context.work.estimated_parameters
    mh_kw = (replic = options.mcmc_replic, nblck = options.mcmc_chains, init_scale_factor = options.mcmc_init_scale,
             drop = options.mcmc_drop, conf_sig = options.mcmc_conf_sig)
    mh_options = MHOptions(; jscale = options.mcmc_jscale, mh_kw...)
    proposal_covariance = mcmc_jumping_covariance(mode_covariance, ep, options.mcmc_jumping_covariance)
    recover = options.mh_recover
    load = options.load_mh_file && !recover
    if options.mh_tune_jscale
        if load || recover
            # the proposal of the loaded chains is used (MATLAB tunes, then
            # set_proposal_density_to_previous_value replaces the scale)
            options.display && println("mh_tune_jscale: the proposal of the previous MCMC is used")
        else
            jscale = tune_mh_jscale(context, observations, varobs, mode, proposal_covariance;
                                    options = MHTuneOptions(target = options.mh_tune_target, guess = options.mh_tune_guess),
                                    display = options.display)
            mh_options = MHOptions(; jscale = jscale, mh_kw...)
        end
    end
    previous = options.mh_initialize_from_previous_mcmc && !load && !recover ?
               read_previous_mcmc(options, model_folder(context)) : nothing
    previous === nothing || !options.display || println("Initializing from past Metropolis-Hastings simulations ($(previous.path))")
    # the results of the previous estimation, before the files of this one
    loaded = load && options.load_results_after_load_mh && options.mcmc_replic == 0 && !mcmc_mode ? read_mcmc_results(context) : nothing
    chain = posterior_sampler!(context, observations, varobs, mode, proposal_covariance; options = mh_options,
                               storage = MHStorage(context), load = load, recover = recover, display = options.display,
                               previous = previous, statistics = !mcmc_mode)
    if mcmc_mode
        output_MCMCChains(context, chain, options.display, options.display && !options.nograph)
        store_mcmc_mode!(context, mh_options; display = options.display)
        return nothing
    end
    loaded === nothing || apply_mcmc_results!(context, loaded)
    options.display && display_mh_results(context, mh_options)
    output_MCMCChains(context, chain, options.display, options.display && !options.nograph)
    # oo_.posterior_density and, unless nograph, PlotPosteriorDistributions (posterior_graphs.jl)
    loaded === nothing && posterior_distributions!(context, options)

    posterior_analyses!(context, observations, varobs, options, var_list)
    return loaded
end

"""
    posterior_analyses!(context, observations, varobs, options, var_list)

The posterior analyses of the `estimation` command at `sub_draws` of the draws in `results.estimation.mh_chains` (set_number_of_subdraws.m,
dynare_estimation_1.m, Dynare 7.2): see [`estimation_mcmc!`](@ref).
"""
function posterior_analyses!(context::Context, observations, varobs, options::EstimationOptions, var_list::Vector{String})
    results = context.results.model_results[1]
    chains = results.estimation.mh_chains
    replic, npar, nblck = size(chains.draws)
    B, error_flag, _ = posterior_number_of_subdraws(replic, nblck, options.mcmc_drop, options.sub_draws,
                                                    options.posterior_max_subsample_draws)
    if error_flag && options.display
        println("The value of option sub_draws ($(options.sub_draws)) is greater than the number of available draws in the MCMC ($((replic - floor(Int, options.mcmc_drop * replic)) * nblck * nblck))!")
    end
    pps = options.smoother || !isempty(options.filter_step_ahead) || options.forecast > 0
    results.estimation.posterior_smoother = nothing
    if B == 0
        options.display && (options.bayesian_irf || options.moments_varendo || pps) &&
            println("Estimation::mcmc: sub_draws was set to 0. Skipping posterior computations.")
        return nothing
    end
    occbin = !isempty(context.work.occbin.constraints)
    endo = String.(get_endogenous(context.symboltable))
    # check_list_of_variables.m (MATLAB without interaction): all the original endogenous variables
    variables = isempty(var_list) ? endo[1:context.models[1].original_endogenous_nbr] : var_list
    max_nruns = mh_max_nruns(npar, MHOptions())
    nonlinear = options.order > 1 ? (pruning = options.pruning,) : NamedTuple()
    if options.bayesian_irf
        error_flag && error("Estimation::mcmc: I cannot compute the posterior IRFs!")
        if occbin
            println("Estimation::mcmc: the bayesian_irf option is not compatible with the use of OccBin.")
        else
            draws = posterior_subsample(chains, options.mcmc_drop, B; max_nruns = max_nruns)[1]
            context.workspaces[:posterior_irf] =
                posterior_irf(context, draws, observations, varobs; variables = variables, irf = options.irf,
                              irf_shocks = options.irf_shocks, relative_irf = options.relative_irf,
                              conf_sig = options.mcmc_conf_sig, display = options.display, nonlinear...)
            # PosteriorIRF.m's graphs (posterior_graphs2.jl)
            plot_posterior_irf!(context, context.workspaces[:posterior_irf], options)
        end
    end
    if options.moments_varendo
        error_flag && error("Estimation::mcmc: I cannot compute the posterior moments for the endogenous variables!")
        if occbin
            println("Estimation::mcmc: the moments_varendo option is not compatible with the use of OccBin.")
        else
            draws = posterior_subsample(chains, options.mcmc_drop, B; max_nruns = max_nruns)[1]
            context.workspaces[:posterior_moments] =
                posterior_theoretical_moments(context, draws, observations, varobs; variables = variables, ar = options.ar,
                                              conditional_variance_decomposition = options.conditional_variance_decomposition,
                                              contemporaneous_correlation = options.contemporaneous_correlation,
                                              nodecomposition = options.nodecomposition, conf_sig = options.mcmc_conf_sig,
                                              display = options.display, nonlinear...)
        end
    end
    if pps
        error_flag && error("Estimation::mcmc: I cannot compute the posterior statistics!")
        draws = posterior_statistics_draws(chains, options.mcmc_drop, B; max_nruns = max_nruns)
        options.display && println("Posterior smoother: $(size(draws, 1)) draws")
        # the variables of MATLAB's posterior smoothed variables (prior_posterior_statistics.m:118-120:
        # options_.varlist, else the original endogenous variables, no auxiliary variables), which
        # smoother2histval uses
        context.workspaces[:posterior_smoother_variables] = copy(variables)
        results.estimation.posterior_smoother =
            posterior_smoother(context, draws, observations, varobs; filter_step_ahead = options.filter_step_ahead,
                               state_uncertainty = options.smoothed_state_uncertainty, conf_sig = options.mcmc_conf_sig,
                               forecast = options.forecast, display = options.display)
        # pm3.m's graphs (posterior_graphs2.jl)
        plot_posterior_smoother!(context, results.estimation.posterior_smoother, variables, options)
        results.estimation.smoother = nothing
    end
    return nothing
end
