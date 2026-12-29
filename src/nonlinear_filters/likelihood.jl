"""
    NonlinearSample

The observations of an estimation at order 2 or 3 (observed variables x periods), an `AbstractMatrix`, with the options of the nonlinear filter (`options`) and
the sources of its random numbers: `filter_rng()` gives the source of each evaluation of the likelihood, and `simulation_rng()` that of the simulation of
`nonlinear_filter_initialization = 2`.

As in MATLAB the filters start each evaluation from the same seed (`set_dynare_seed_local_options([], false, 'default')`), so that the
likelihood is a function of the parameters only, and leave the global generator as it was. The simulation is made before, with the global generator, which it
moves: with `nonlinear_filter_initialization = 2` two evaluations at the same point differ. Dynare.jl's own generators: `Xoshiro(0)`, and `Random.default_rng()`. The
parity tests give MATLAB's numbers ([`ReplayedDraws`](@ref)).
"""
struct NonlinearSample{F, G} <: AbstractMatrix{Union{Missing, Float64}}
    data::Matrix{Union{Missing, Float64}}
    Y::Matrix{Float64}
    options::NonlinearFilterOptions
    filter_rng::F
    simulation_rng::G
end

function NonlinearSample(observations::AbstractMatrix, options::NonlinearFilterOptions; filter_rng = () -> Random.Xoshiro(0),
                         simulation_rng = () -> Random.default_rng())
    any(ismissing, observations) && error("initial_estimation_checks:: particle filtering does not support missing observations")
    return NonlinearSample(Matrix{Union{Missing, Float64}}(observations), Matrix{Float64}(observations), options, filter_rng, simulation_rng)
end

Base.size(s::NonlinearSample) = size(s.data)
Base.getindex(s::NonlinearSample, i::Int, j::Int) = s.data[i, j]

"""
    nonlinear_reduced_form(context, sample, ssws) -> ReducedForm

The approximation of the model at the parameters in `context` and the distribution of the initial states. Ported from the sections 2 and 3 of
matlab/estimation/non_linear_dsge_likelihood.m (Dynare 7.2). Throws a [`CovarianceMatrixError`](@ref) with MATLAB's codes 201 (the covariance matrix of
the initial states is not positive definite) and 202 (its simulation has values that are not finite).
"""
function nonlinear_reduced_form(context::Context, sample::NonlinearSample, ssws::SSWs)
    o = sample.options
    model = context.models[1]
    results = context.results.model_results[1]
    order = o.order
    hessian_eq_zero(model) &&
        error("estimation: order = $order: the model is linear (its second derivatives are zero): use order = 1 (MATLAB Dynare stops at a field that doesn't exist, ghs2)")
    compute_steady_state!(context)
    retry_with_matlab_qz_criterium(context, with_fields(ssws.stoch_simul_options; order = order)) do options
        with_model_path(context) do
            compute_stoch_simul!(context, ssws.dynamicws, ssws.cssws, context.work.params, options; variance_decomposition = false)
        end
    end
    # a unit root is MATLAB's error 3, but with nonlinear_filter_initialization = 3 (qz_criterium = 1 - 1e-6 otherwise), as in newrat_objective
    matlab_blanchard_kahn_holds(context) || occbin_check_unit_roots(context)
    G = results.solution_derivatives
    ys = Vector{Float64}(results.trends.endogenous_steady_state)
    # the state and observed variables in the order of the decision rules (dr.restrict_var_list, bayestopt_.mf0 and mf1)
    order_var, nstatic, npred, nboth, _ = dr_ordering(model)
    position = invperm(order_var)
    state_rows = nstatic .+ (1:(npred + nboth))
    restricted = sort(union(position[ssws.obs_idx], state_rows))
    mf0 = [searchsortedfirst(restricted, k) for k in state_rows]
    mf1 = [searchsortedfirst(restricted, position[k]) for k in ssws.obs_idx]
    rows = order_var[restricted]
    state_var = order_var[state_rows]
    states = [findfirst(==(v), model.i_bkwrd_b)::Int for v in state_var]
    nx = model.exogenous_nbr
    rules = reduced_form_rules(G, rows, states, order, ys, nx; pruning = o.pruning)
    measurement = without_shocks(PolynomialRule(rules.transition.C, rules.transition.n, order), mf1, nx)
    ns = length(mf0)
    N = size(G[1], 2)
    constant = ys[rows] .+ view(G[2], rows, size(G[2], 2)) ./ 2
    initial_mean = constant[mf0]
    Q = Matrix{Float64}(model.Sigma_e)
    local variance
    if o.initialization == 1
        # the unconditional variance of the first-order approximation
        A = zeros(length(rows), length(rows))
        A[:, mf0] .= rules.ghx
        variance = lyapunov_symmetric(A, rules.ghu*Q*rules.ghu'; qz_criterium = 1 - 1e-6)[mf0, mf0]
    elseif o.initialization == 2
        # the variance over the last 3000 of 5000 simulated periods
        dr = StochSimulDecisionRule(model, G, order, ys)
        active = findall(!iszero, diag(Q))
        U = cholesky(Symmetric(Q[active, active])).U
        z = zeros(length(active), 5000)
        filter_randn!(sample.simulation_rng(), z)
        ex = zeros(5000, nx)
        ex[:, active] = z'*U
        y = simult_(ys, dr, ex; order = order, pruning = o.pruning)[state_var, 2002:5001]
        any(isnan, y) || any(isinf, y) && !o.pruning ? throw(CovarianceMatrixError(202, 0.1)) : nothing
        variance = cov(y; dims = 2)
    else
        variance = Matrix{Float64}(o.initial_state_prior_std*I, ns, ns)
    end
    issuccess(cholesky(Symmetric(variance, :U); check = false)) || throw(CovarianceMatrixError(201, 0.1))
    pruned = o.pruning && order == 3 ? (second = rules.second, third = rules.third, ghxx = rules.ghxx, ghxu = rules.ghxu) : NamedTuple()
    return ReducedForm(; order = order, transition = rules.transition, measurement = measurement, mf0 = mf0, mf1 = mf1, steady_state = ys[rows],
                       state_steady_state = ys[state_var], Q = Q, H = Matrix{Float64}(context.work.Sigma_m), initial_mean = initial_mean,
                       initial_variance = Matrix{Float64}(variance), ghx = rules.ghx, ghu = rules.ghu, pruned...)
end

"""
    loglikelihood(θ, context, sample::NonlinearSample, ssws)

The log likelihood at order 2 or 3 with the nonlinear filter of `sample.options`. Ported from matlab/estimation/non_linear_dsge_likelihood.m (Dynare
7.2), without the prior density. `NaN` for MATLAB's code 45, `-Inf` for 50; the exceptions are those of the other likelihoods. The log density of the
observations of each period (the second output of MATLAB's filters) is in `ssws.lik`, the presample included.
"""
function loglikelihood(θ, context::Context, sample::NonlinearSample, ssws::SSWs{T, I})::T where {T<:Real, I<:Integer}
    empty!(ssws.lik)
    set_estimated_parameters!(context, collect(θ))
    check_definiteness_estimation!(context)
    rf = nonlinear_reduced_form(context, sample, ssws)
    lik = fill(NaN, size(sample, 2))
    status = FILTER_FUNCTIONS[sample.options.algorithm](lik, rf, sample.Y, sample.options, sample.filter_rng())::Float64
    append!(ssws.lik, lik)
    status == 0 || return status
    s = 0.0
    for t in context.work.likelihood.presample+1:length(lik)
        s += lik[t]
    end
    return isfinite(s) ? s : isnan(s) ? NaN : -Inf
end

"""
    newrat_objective(context, sample::NonlinearSample, varobs; ...)

The objective of the mode searches at order 2 or 3: that of the estimation at order 1 ([`newrat_objective`](@ref)) with the nonlinear likelihood,
without contributions per period (non_linear_dsge_likelihood.m returns an empty fourth output): newrat then uses no outer product of
the gradients.
"""
function newrat_objective(context::Context, sample::NonlinearSample, varobs; kwargs...)
    f = invoke(newrat_objective, Tuple{Context, Any, Any}, context, sample, varobs; kwargs...)
    return function (x)
        fval, code, penalty, _ = f(x)
        return fval, code, penalty, Float64[]
    end
end

"""
    NonlinearLogPosteriorDensity

The log posterior density of the parameters at order 2 or 3, `θ -> ` log prior + log likelihood, `-Inf` where the likelihood can't be computed: what
`DSGELogPosteriorDensity(context, sample, varobs)` gives for a [`NonlinearSample`](@ref).
"""
struct NonlinearLogPosteriorDensity{S <: NonlinearSample}
    dimension::Int
    context::Context
    sample::S
    ssws::SSWs{Float64, Int}
end

DSGELogPosteriorDensity(context, sample::NonlinearSample, obsvarnames) =
    NonlinearLogPosteriorDensity(length(context.work.estimated_parameters), context, sample, SSWs(context, sample.data, obsvarnames))

LogDensityProblems.capabilities(::Type{<:NonlinearLogPosteriorDensity}) = LogDensityProblems.LogDensityOrder{0}()
LogDensityProblems.dimension(p::NonlinearLogPosteriorDensity) = p.dimension
LogDensityProblems.logdensity(p::NonlinearLogPosteriorDensity, θ) = p(θ)

function (problem::NonlinearLogPosteriorDensity)(θ)
    context = problem.context
    # outside the try: a ModelFunctionsError is not a failure of the model at θ
    ensure_model_functions!(context)
    try
        lpd = logpriordensity(θ, context.work.estimated_parameters) + loglikelihood(θ, context, problem.sample, problem.ssws)
        return isnan(lpd) ? -Inf : lpd
    catch e
        e isa Union{ModelFunctionsError, InterruptException} && rethrow()
        @debug e
        return -Inf
    end
end

#
# The estimation command
#

const PARTICLE_OPTION_NAMES = Dict(
    "particle.filter_algorithm" => "filter_algorithm", "particle.number_of_particles" => "number_of_particles",
    "particle.initialization" => "nonlinear_filter_initialization", "particle.particle_filter_options" => "particle_filter_options",
    "particle.resampling.threshold" => "resampling_threshold", "particle.resampling.status" => "resampling",
    "particle.resampling.method" => "resampling_method", "particle.proposal_approximation" => "proposal_approximation",
    "particle.distribution_approximation" => "distribution_approximation", "particle.cpf_weights_method" => "cpf_weights")

# the manual's name of an option particle.*
particle_option_name(k::AbstractString) = get(PARTICLE_OPTION_NAMES, k, get(PARTICLE_OPTION_NAMES, join(split(k, '.')[1:end-1], '.'), k))

"""
    nonlinear_estimation_options(context, options::EstimationOptions; prior_start = false) -> EstimationOptions

The options of an estimation at order 2 or 3 (`options` itself at order 1), after the checks that don't need the data. MATLAB's errors (dynare_estimation_1.m,
non_linear_dsge_likelihood.m, initial_estimation_checks.m, Dynare 7.2): `loglinear`, `heteroskedastic_filter`, `smoother` with an MCMC or without a mode search,
`filter_step_ahead` and `forecast` with an MCMC (unless `sub_draws = 0`); and errors for what Dynare.jl doesn't support. The options of the Kalman filter have no
effect, as in MATLAB: `lik_init` only gives the criterion for the unit roots, 1 + 1e-6 with `nonlinear_filter_initialization = 3` and 1 - 1e-6 otherwise
(select_qz_criterium_value.m). `prior_start`: the MCMC starts without a mode search.
"""
function nonlinear_estimation_options(context::Context, options::EstimationOptions; prior_start::Bool = false)
    if options.order == 1
        ignored = unique(particle_option_name.(sort(collect(keys(options.particle)))))
        # (the online filter reads these two at order 1 too: online_filter_settings)
        options.posterior_sampling_method == "online" && setdiff!(ignored, ["nonlinear_filter_initialization", "resampling_threshold"])
        isempty(ignored) || @info "estimation: $(join(ignored, ", ")): no effect with order = 1 (as in MATLAB Dynare)"
        return options
    end
    o = nonlinear_filter_options(options.particle, options.order; pruning = options.pruning)
    options.loglinear &&
        error("non_linear_dsge_likelihood: It is not possible to use a non linear filter with the option loglinear!")
    options.heteroskedastic_filter &&
        error("initial_estimation_checks:: heteroskedastic shocks are only supported with the Kalman filter/smoother")
    isempty(context.work.occbin.constraints) || error("estimation: order = $(o.order) with OccBin constraints is not supported")
    options.dsge_var && error("estimation: order = $(o.order) with dsge_var is not supported")
    options.analytic_derivation && error("estimation: analytic_derivation is not available with order > 1")
    options.endogenous_prior && error("estimation: endogenous_prior has no effect with order > 1")
    no_search = options.mode_compute == 0 && isempty(options.mode_file) && !prior_start
    mcmc = options.mcmc_replic > 0 || options.load_mh_file || options.mh_recover
    no_search && options.smoother && error("Estimation:: Particle Smoothers are not yet implemented.")
    no_search && options.cova_compute &&
        error("estimation: with order > 1, mode_compute = 0 and no mode_file there is no Hessian at the mode: cova_compute = 0 is needed " *
              "(MATLAB Dynare stops with \"Arrays have incompatible sizes for this operation.\")")
    asked = options.smoother || !isempty(options.filter_step_ahead) || options.forecast > 0
    if mcmc && !options.mh_posterior_mode_estimation
        # with sub_draws = 0 MATLAB skips the posterior analyses, and doesn't stop
        asked && options.sub_draws != 0 && error("Estimation::mcmc: Particle Smoothers are not yet implemented.")
    elseif asked
        @info "estimation: no smoother and no forecast with order > 1 (as in MATLAB Dynare)"
    end
    # options of the smoother alone
    smoother = filter(f -> getfield(options, f), [:filter_covariance, :filter_decomposition, :smoothed_state_uncertainty, :smoother_redux])
    if !isempty(smoother)
        @info "estimation: $(join(smoother, ", ")): no effect with order > 1 (as in MATLAB Dynare)"
        options = with_fields(options; (f => false for f in smoother)...)
    end
    options.mode_compute == 4 && !prior_start && o.algorithm != :gf &&
        @warn "You are using a gradient-based mode-finder. Particle filtering introduces discontinuities in the objective function w.r.t the parameters. " *
              "Thus, should use a non-gradient based optimizer (mode_compute = 8 or 9)."
    default = EstimationOptions()
    kalman = (:lik_init, :kalman_algo, :diffuse_filter, :kalman_tol, :diffuse_kalman_tol, :use_univariate_filters_if_singularity_is_detected)
    changed = filter(f -> getfield(options, f) != getfield(default, f), collect(kalman))
    isempty(changed) || @info "estimation: $(join(changed, ", ")): no effect with order > 1 (as in MATLAB Dynare)"
    return with_fields(options; (f => getfield(default, f) for f in kalman)..., lik_init = o.initialization == 3 ? 2 : 1)
end

"""
    nonlinear_sample(context, options, observations) -> NonlinearSample or observations

The [`NonlinearSample`](@ref) of an estimation at order 2 or 3; `observations` at order 1.
"""
function nonlinear_sample(context::Context, options::EstimationOptions, observations)
    options.order == 1 && return observations
    println("\nEstimation using a non linear filter!\n")
    o = nonlinear_filter_options_quietly(options)
    size(observations, 1) == 1 && o.algorithm in (:nlkf, :gf, :gmf) &&
        @warn "filter_algorithm = $(o.algorithm) with one observed variable: as in MATLAB Dynare 7.2 (probability2.m), the densities of the observation at the nodes are " *
              "replaced by that of the sum of squares over the nodes: the likelihood is not that of the model"
    return NonlinearSample(observations, o)
end

# the options again, without the warnings given by nonlinear_estimation_options
nonlinear_filter_options_quietly(options::EstimationOptions) =
    Logging.with_logger(() -> nonlinear_filter_options(options.particle, options.order; pruning = options.pruning), Logging.NullLogger())

"""
    nonlinear_estimation_checks(context, observations, options)

The checks of matlab/estimation/initial_estimation_checks.m (Dynare 7.2) for `order > 1`: no missing observation, no `prefilter`, and a positive definite covariance
matrix of the measurement errors, one for each observed variable. A warning when the pruning of the filter differs from that of the command.
"""
function nonlinear_estimation_checks(context::Context, observations, options::EstimationOptions)
    options.order > 1 || return nothing
    prefix = "initial_estimation_checks:: "
    any(ismissing, observations) && error(prefix * "particle filtering does not support missing observations")
    options.prefilter == 1 && error(prefix * "particle filtering does not support the prefilter option")
    observations isa NonlinearSample && observations.options.pruning != options.pruning &&
        @warn prefix * "the pruning settings differ between the particle filter and the one used for IRFs/simulations. Make sure this is intended."
    H = context.work.Sigma_m
    all(iszero, H) && error(prefix * "particle filtering requires measurement error on the observables")
    count(>(0), diag(H)) < size(observations, 1) &&
        error(prefix * "particle filtering requires as many measurement errors as observed variables")
    ispd(H)[1] || error(prefix * "the measurement error matrix must be positive definite")
    return nothing
end

# initial_estimation_checks.m: the failures at the initial values that are reported in another way with order > 1; nothing for the others
function nonlinear_initial_error(context::Context, observations, code::Integer)
    observations isa NonlinearSample || return nothing
    code in (201, 202) && error("initial_estimation_checks:: $(estimation_error_message(code)).")
    code == 50 && return nothing
    eigenvalues = context.results.model_results[1].linearrationalexpectations.eigenvalues
    any(x -> abs(1 - abs(x)) < 1e-6, eigenvalues) &&
        error("Your model has at least one unit root and you are using a nonlinear filter. Please set nonlinear_filter_initialization=3.")
    return nothing
end
