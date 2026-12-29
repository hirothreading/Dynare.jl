# The online filter, estimation(posterior_sampling_method = 'online'): Liu and West's (2001) auxiliary particle filter over the states and the parameters.
#
# Ported from MATLAB Dynare 7.2 (Dynare Team, GPL-3+): matlab/estimation/online/online_auxiliary_filter.m, matlab/nonlinear-filters/solve_model_for_online_filter.m, the case
# 'online' of matlab/estimation/check_posterior_sampler_options.m, and what matlab/estimation/dynare_estimation_1.m, GetPosteriorParametersStatistics.m,
# PlotPosteriorDistributions.m, GetPosteriorMeanVariance.m, GetAllPosteriorDraws.m and set_number_of_subdraws.m do with this sampler.
# Reference: Liu, Jane and Mike West (2001), "Combined parameter and state estimation in simulation-based filtering", in Doucet, Freitas and Gordon (eds.),
# Sequential Monte Carlo Methods in Practice, Springer, chapter 10.
#
# Each particle is a vector of parameters, drawn from the prior, and a state. There is no mode search, no MCMC and no likelihood of the sample: the results are the
# distribution of the parameters after each observation, and the particles after the last one, which stand for the posterior distribution.
# Parity test: test/parity/online_filter.

#
# The options
#

"""
    OnlineOptions

The options of the online filter (`posterior_sampler_options = (...)` with `posterior_sampling_method = 'online'`), with MATLAB Dynare 7.2's defaults
(`options_.posterior_sampler_options.online`, matlab/default_option_values.m):
- `particles`: the number of particles (`number_of_particles` is that of the filter that computes the likelihood at the initial values);
- `liu_west_delta`: the discount factor `δ` of the kernel: with `a = (3δ - 1)/(2δ)` the parameters are drawn around `a` times the particle plus `1 - a` times
  the mean, with `1 - a^2` times the variance of the particles;
- `liu_west_max_resampling_tries`: the filter stops with an error when a particle needs that many draws to find parameters where the model has a solution;
- `second_resampling`: the particles are resampled again at the end of each period.
"""
Base.@kwdef struct OnlineOptions
    particles::Int = 5000
    liu_west_delta::Float64 = 0.99
    liu_west_max_resampling_tries::Int = 5000
    second_resampling::Bool = false
end

"""
    online_options(list) -> OnlineOptions

The case 'online' of matlab/estimation/check_posterior_sampler_options.m (Dynare 7.2). MATLAB checks no value; those with which it stops later, in the filter, are
errors here: `liu_west_delta` of 1 or more, where the variance of the kernel isn't positive, or below 1/3, where `a` is negative and the centres of
the kernels leave the bounds of the priors; `liu_west_max_resampling_tries = 1` (the filter stops
when the last try is reached, whether or not it succeeds); and, with `second_resampling`, a number of particles whose product by 0.025, 0.5 or 0.975
is not an integer (they are the ranks of the quantiles).
"""
function online_options(list)
    kw = Dict{Symbol, Any}()
    integer(key, v) = (x = sampler_number(key, v); isinteger(x) && x > 0 ? Int(x) : error("estimation: posterior_sampler_options: $key must be a positive integer"))
    for (key, v) in list
        if key in ("particles", "liu_west_max_resampling_tries")
            kw[Symbol(key)] = integer(key, v)
        elseif key == "liu_west_delta"
            kw[:liu_west_delta] = sampler_number(key, v)
        elseif key == "second_resampling"
            kw[:second_resampling] = sampler_flag(key, v)
        else
            @warn "online: Unknown option ($key)!"
        end
    end
    o = OnlineOptions(; kw...)
    1/3 <= o.liu_west_delta < 1 ||
        error("estimation: posterior_sampler_options: liu_west_delta must be at least 1/3 and below 1 (MATLAB Dynare stops with an error in the filter otherwise)")
    o.liu_west_max_resampling_tries > 1 ||
        error("estimation: posterior_sampler_options: liu_west_max_resampling_tries must be at least 2 (MATLAB Dynare stops when the last try is reached, also if it succeeds)")
    o.second_resampling && !all(p -> isinteger(p*o.particles), (0.025, 0.5, 0.975)) &&
        error("estimation: posterior_sampler_options: with second_resampling, particles must be a multiple of 40 (MATLAB Dynare stops at an index that is not an integer)")
    return o
end

"""
    online_estimation_options(context, options::EstimationOptions, sampler) -> EstimationOptions

The options of an estimation with the online filter (`options` itself with another sampler): as check_posterior_sampler_options.m (Dynare 7.2), no mode
search, no Hessian and no MCMC. Errors for what MATLAB can't do either after this filter, unless `sub_draws = 0`: `bayesian_irf` and `moments_varendo`
(get_posterior_subsample.m and posterior_analysis.m have no case for it), `smoother`, `filter_step_ahead` and `forecast` (the same, or GetAllPosteriorDraws.m stops at the draws of all the parameters; at order > 1
there is no particle smoother); and for what its filter ignores in silence, so that its results are not those of the model asked for: OccBin constraints, `loglinear`, `dsge_var`,
`heteroskedastic_filter`, `endogenous_prior`.
"""
function online_estimation_options(context::Context, options::EstimationOptions, sampler)
    sampler isa OnlineOptions || return options
    name = "posterior_sampling_method = 'online'"
    options.order in 1:3 || error("estimation: order = $(options.order) with $name is not supported: the online filter works at order 1 to 3 (MATLAB Dynare 7.2 stops above " *
                                  "order 3, at an undefined variable of non_linear_dsge_likelihood.m)")
    for (used, what) in ((!isempty(context.work.occbin.constraints), "OccBin constraints"), (options.loglinear, "loglinear"), (options.dsge_var, "dsge_var"),
                         (options.heteroskedastic_filter, "heteroskedastic_filter"), (options.endogenous_prior, "endogenous_prior"))
        used && error("estimation: $what with $name is not supported (the online filter of MATLAB Dynare ignores it)")
    end
    options.load_mh_file && error("estimation: SMC does not yet support the load_mh_file option.")
    for (used, what) in ((options.bayesian_irf, "bayesian_irf"), (options.moments_varendo, "moments_varendo"))
        used && options.sub_draws != 0 &&
            error("estimation: $what with $name is not supported (MATLAB Dynare 7.2 stops with an error in get_posterior_subsample.m or posterior_analysis.m)")
    end
    if (options.smoother || !isempty(options.filter_step_ahead) || options.forecast > 0) && options.sub_draws != 0
        options.order > 1 && error("Estimation::mcmc: Particle Smoothers are not yet implemented.")
        error("estimation: smoother, filter_step_ahead and forecast with $name are not supported (MATLAB Dynare 7.2 stops with an error in GetAllPosteriorDraws.m or " *
              "get_posterior_subsample.m). With sub_draws = 0 they give the classical smoother and the forecast at the posterior mean")
    end
    default = EstimationOptions()
    unused = filter(f -> getfield(options, f) != getfield(default, f),
                    [:mode_compute, :mcmc_replic, :mcmc_chains, :mcmc_jscale, :mcmc_drop, :mcmc_init_scale, :mcmc_jumping_covariance, :mh_tune_jscale, :mh_recover, :mode_check,
                     :mh_posterior_mode_estimation, :mh_initialize_from_previous_mcmc, :additional_optimizer_steps, :optim, :presample])
    # (NaN, the default of mh_jscale, differs from itself)
    isnan(options.mcmc_jscale) && filter!(!=(:mcmc_jscale), unused)
    names = [get(ESTIMATION_OPTION_NAMES, k, k) for f in unused for k in sort(collect(keys(ESTIMATION_OPTIONS))) if ESTIMATION_OPTIONS[k] == f]
    # (they change the filter that computes the likelihood at the initial values)
    options.order > 1 && append!(names, unique(particle_option_name.(filter(k -> occursin(r"^particle\.(number_of_particles|resampling\.(status|method))", k), sort(collect(keys(options.particle)))))))
    isempty(names) || @info "estimation: $(join(names, ", ")): no effect on the online filter (as in MATLAB Dynare)"
    return with_fields(options; mode_compute = 0, additional_optimizer_steps = Int[], mode_file = options.mh_posterior_mode_estimation ? "" : options.mode_file, cova_compute = false,
                       mcmc_replic = 0, mh_recover = false, mh_tune_jscale = false, mh_posterior_mode_estimation = false, mh_initialize_from_previous_mcmc = false, mode_check = false)
end

check_posterior_sampler(::OnlineOptions, options) = nothing

# what the filter reads of the options of the nonlinear filters: at order 1 MATLAB doesn't read particle_filter_options (options_.particle.status is false)
function online_filter_settings(options::EstimationOptions)
    options.order > 1 && return nonlinear_filter_options_quietly(options)
    initialization = Int(get(options.particle, "particle.initialization", 1))
    initialization in 1:3 || error("estimation: nonlinear_filter_initialization = $initialization: Unknown initialization option!")
    return NonlinearFilterOptions(order = 1, initialization = initialization, resampling_threshold = Float64(get(options.particle, "particle.resampling.threshold", 0.5)))
end

#
# The random numbers
#

"""
    OnlineReplay(numbers, prior)

MATLAB's random numbers for the online filter (the parity tests): the normal and uniform `numbers` in order, and the draws from the prior (parameters in MATLAB's order x draws).
The other source is any `AbstractRNG`.
"""
mutable struct OnlineReplay
    numbers::ReplayedDraws
    prior::Matrix{Float64}
    position::Int
end
OnlineReplay(numbers::AbstractVector{<:Real}, prior::AbstractMatrix) = OnlineReplay(ReplayedDraws(numbers), Matrix{Float64}(prior), 0)
filter_randn!(r::OnlineReplay, A) = filter_randn!(r.numbers, A)
filter_rand!(r::OnlineReplay, A) = filter_rand!(r.numbers, A)
filter_rand(r::OnlineReplay) = filter_rand(r.numbers)

# the random numbers of each particle: a generator of its own, whose seed comes from `rng`, so that the results don't depend on the number of threads; MATLAB's in their order
particle_sources(rng::Random.AbstractRNG, n::Int) = [Random.Xoshiro(s) for s in rand(rng, UInt64, n)]
particle_sources(r::OnlineReplay, n::Int) = fill(r, n)

# a draw from the prior within the bounds lb and ub (matlab/@dprior/draw.m); x, lb, ub and perm: MATLAB's order
function online_prior_draw!(x, rng::Random.AbstractRNG, ep::EstimatedParameters, perm, lb, ub)
    for k in eachindex(x)
        x[k] = prior_draw(rng, ep, perm[k])
        while !(lb[k] <= x[k] <= ub[k])
            x[k] = prior_draw(rng, ep, perm[k])
        end
    end
    return x
end
function online_prior_draw!(x, r::OnlineReplay, ep::EstimatedParameters, perm, lb, ub)
    r.position < size(r.prior, 2) || error("OnlineReplay: $(size(r.prior, 2)) draws from the prior, more are needed")
    r.position += 1
    return copyto!(x, view(r.prior, :, r.position))
end

#
# The model at the parameters of a particle
#

"""
    OnlineModel(context, observations, varobs, settings)

The model of the online filter on `context`, which [`solve_online_model!`](@ref) solves at the parameters of a particle (MATLAB's `ReducedForm` of
solve_model_for_online_filter.m, Dynare 7.2). The rows of the decision rules are the state and observed variables, as in [`ReducedForm`](@ref). Each task has its own.
"""
mutable struct OnlineModel
    context::Context
    ssws::SSWs{Float64, Int}
    start::Vector{Float64}          # where the computation of the steady state starts, for every particle (MATLAB's oo_.steady_state)
    settings::NonlinearFilterOptions
    perm::Vector{Int}
    iperm::Vector{Int}
    lb::Vector{Float64}
    ub::Vector{Float64}
    rows::Vector{Int}
    mf0::Vector{Int}
    mf1::Vector{Int}
    states::Vector{Int}             # the positions of the states in the solution
    state_var::Vector{Int}
    # at the last parameters
    steady_state::Vector{Float64}
    state_steady_state::Vector{Float64}
    ghx::Matrix{Float64}
    ghu::Matrix{Float64}
    transition::PolynomialRule      # order 2 and 3
    Q_factor::Matrix{Float64}       # the lower Cholesky factor of the covariance matrix of the shocks
    H::Cholesky{Float64, Matrix{Float64}}
    log_det_H::Float64
    failure::Any                    # the exception of the last parameters without a solution, nothing outside the bounds
    # buffers
    buffer::PolynomialBuffer
    y::Matrix{Float64}
    error::Vector{Float64}
    candidate::Vector{Float64}
    z::Vector{Float64}
    shocks::Matrix{Float64}
end

function OnlineModel(context::Context, observations, varobs, settings::NonlinearFilterOptions; start = mode_search_steady_state_start(context))
    model = context.models[1]
    ep = context.work.estimated_parameters
    perm = matlab_parameter_order(ep)
    lb, ub = mcmc_prior_bounds(context)       # prior_bounds.m, without the bounds of estimated_params
    ssws = SSWs(context, observations, varobs)
    # the state and observed variables in the order of the decision rules (dr.restrict_var_list, bayestopt_.mf0 and mf1)
    order_var, nstatic, npred, nboth, _ = dr_ordering(model)
    position = invperm(order_var)
    state_rows = nstatic .+ (1:(npred + nboth))
    restricted = sort(union(position[ssws.obs_idx], state_rows))
    mf0 = [searchsortedfirst(restricted, k) for k in state_rows]
    mf1 = [searchsortedfirst(restricted, position[k]) for k in ssws.obs_idx]
    state_var = order_var[state_rows]
    states = [findfirst(==(v), model.i_bkwrd_b)::Int for v in state_var]
    nx, ny, np = model.exogenous_nbr, length(mf1), length(ep)
    n = length(mf0) + nx
    return OnlineModel(context, ssws, start, settings, perm, invperm(perm), lb[perm], ub[perm], order_var[restricted], mf0, mf1, states, state_var, zeros(0), zeros(0), zeros(0, 0),
                       zeros(0, 0), PolynomialRule(zeros(0, 0), n, settings.order), zeros(nx, nx), cholesky(Matrix(1.0I, ny, ny)), 0.0, nothing,
                       PolynomialBuffer(n, max(settings.order, 2)), zeros(length(restricted), 1), zeros(ny), zeros(np), zeros(np), zeros(nx, 1))
end

"""
    solve_online_model!(m::OnlineModel, x) -> Bool

Solves the model at the parameters `x` (MATLAB's order). `false` where MATLAB's `info` is not zero: `x` outside the bounds of the prior, covariance matrices that are not positive
definite (in the filter MATLAB stops there, at an output of this function that isn't set), no steady state, no unique stable solution. Ported from matlab/nonlinear-filters/solve_model_for_online_filter.m (Dynare 7.2).
"""
function solve_online_model!(m::OnlineModel, x::AbstractVector{Float64})
    m.failure = nothing
    all(k -> m.lb[k] <= x[k] <= m.ub[k], eachindex(x)) || return false
    context, order = m.context, m.settings.order
    model, results = context.models[1], context.results.model_results[1]
    try
        reset_steady_state_start!(context, m.start)
        set_estimated_parameters!(context, x[m.iperm])
        check_definiteness_estimation!(context)
        compute_steady_state!(context)
        retry_with_matlab_qz_criterium(context, with_fields(m.ssws.stoch_simul_options; order = order)) do options
            with_model_path(context) do
                compute_stoch_simul!(context, m.ssws.dynamicws, m.ssws.cssws, context.work.params, options; variance_decomposition = false)
            end
        end
        # a unit root is MATLAB's error 3 (qz_criterium = 1 - 1e-6), but with the options for models that have one
        matlab_blanchard_kahn_holds(context) || occbin_check_unit_roots(context)
    catch e
        e isa Union{ModelFunctionsError, InterruptException} && rethrow()
        @debug e
        m.failure = e
        return false
    end
    ys = results.trends.endogenous_steady_state
    m.steady_state = ys[m.rows]
    m.state_steady_state = ys[m.state_var]
    if order == 1
        G = results.linearrationalexpectations.g1
        m.ghx = G[m.rows, m.states]
        m.ghu = G[m.rows, length(m.states) .+ (1:model.exogenous_nbr)]
    else
        rules = reduced_form_rules(results.solution_derivatives, m.rows, m.states, order, Vector{Float64}(ys), model.exogenous_nbr)
        m.ghx, m.ghu, m.transition = rules.ghx, rules.ghu, rules.transition
    end
    Q = cholesky(Symmetric(Matrix{Float64}(model.Sigma_e), :U); check = false)
    issuccess(Q) || throw(NonlinearFilterError("online filter: the covariance matrix of the shocks is not positive definite: every shock needs a variance"))
    m.Q_factor = Matrix(Q.L)
    m.H = cholesky(Symmetric(Matrix{Float64}(context.work.Sigma_m), :U); check = false)
    issuccess(m.H) || throw(NonlinearFilterError("online filter: the covariance matrix of the measurement errors is not positive definite"))
    m.log_det_H = logdet(m.H)
    return true
end

# the next period of the state `s` with the shocks `e` (columns), in m.y; `s_`: the first-order state of the quadratic terms with pruning at order 2
function next_online_state!(m::OnlineModel, s::AbstractMatrix{Float64}, s_::AbstractMatrix{Float64}, e::Matrix{Float64})
    if m.settings.order == 1
        m.y .= m.steady_state
        mul!(m.y, m.ghx, view(s, :, 1) .- m.state_steady_state, 1.0, 1.0)
        mul!(m.y, m.ghu, view(e, :, 1), 1.0, 1.0)
    else
        evaluate!(m.y, m.transition, m.buffer, s, m.state_steady_state, e; S2 = s_)
    end
    return m.y
end

# e'*inv(H)*e, e the error of the prediction m.y of the observations `y`
function online_prediction_distance!(m::OnlineModel, y::AbstractVector{Float64})
    for (i, k) in enumerate(m.mf1)
        m.error[i] = y[i] - m.y[k, 1]
    end
    ldiv!(m.H.L, m.error)
    return sum(abs2, m.error)
end

"""
    online_initial_states(m::OnlineModel, x0, N, rng) -> Matrix

`N` draws of the state before the first period: normal around the steady state at the parameters `x0`, with the variance of `nonlinear_filter_initialization`. Ported from
matlab/nonlinear-filters/solve_model_for_online_filter.m (its last part) and online_auxiliary_filter.m (Dynare 7.2).
"""
function online_initial_states(m::OnlineModel, x0::Vector{Float64}, N::Int, rng)
    solve_online_model!(m, x0) || throw(NonlinearFilterError("online filter: the model has no solution at the initial values of the parameters" *
                                                             (m.failure === nothing ? "" : " (" * sprint(showerror, m.failure) * ")")))
    context, o = m.context, m.settings
    model = context.models[1]
    ns, nx = length(m.mf0), model.exogenous_nbr
    Q = Matrix{Float64}(model.Sigma_e)
    variance = if o.initialization == 1
        A = zeros(length(m.rows), length(m.rows))
        A[:, m.mf0] .= m.ghx
        lyapunov_symmetric(A, m.ghu*Q*m.ghu'; qz_criterium = context.work.likelihood.lik_init == 1 ? 1 - 1e-6 : 1 + 1e-6)[m.mf0, m.mf0]
    elseif o.initialization == 2
        results = context.results.model_results[1]
        ys = Vector{Float64}(results.trends.endogenous_steady_state)
        G = o.order == 1 ? [Matrix{Float64}(results.linearrationalexpectations.g1)] : results.solution_derivatives
        z = zeros(nx, 5000)
        filter_randn!(rng, z)
        y = simult_(ys, StochSimulDecisionRule(model, G, o.order, ys), z'*m.Q_factor'; order = o.order, pruning = o.pruning)[m.state_var, 2002:5001]
        cov(y; dims = 2)
    else
        Matrix{Float64}(o.initial_state_prior_std*I, ns, ns)
    end
    F = all(isfinite, variance) ? cholesky(Symmetric(variance, :U); check = false) : nothing
    F !== nothing && issuccess(F) ||
        throw(NonlinearFilterError("online filter: the covariance matrix of the initial states is not positive definite. Try a different nonlinear_filter_initialization"))
    Z = zeros(ns, N)
    filter_randn!(rng, Z)
    return F.L*Z .+ m.state_steady_state
end

#
# The filter
#

"""
    OnlineFilterResults

The results of the online filter ([`online_filter_results`](@ref)). The parameters are in Dynare.jl's order (`names`, those of `get_parameter_names`):

- `mean`, `median`, `std`, `lb95`, `ub95` (parameters x periods): the mean, the median, the standard deviation and the bounds of the 95% interval of the particles after each
  observation (MATLAB prints the mean and the bounds and draws them; it doesn't store them);
- `parameters` (parameters x particles): the particles after the last observation, with equal weights (`param` in MATLAB's `<model>/online/parameters_particles_final.mat`), from
  which the posterior statistics are computed; `particle_mean` and `particle_variance`: their mean and their covariance matrix (`oo_.posterior.metropolis.mean`, `.Variance`);
- `effective_particles` and `variance_updated`, for each period: the effective number of particles, and whether the variance of the kernel is still updated after it;
- `figure`: the graph of the trajectories ([`GraphFigure`](@ref)), whose `files` are empty with `nograph`.
"""
mutable struct OnlineFilterResults
    names::Vector{String}
    mean::Matrix{Float64}
    median::Matrix{Float64}
    std::Matrix{Float64}
    lb95::Matrix{Float64}
    ub95::Matrix{Float64}
    parameters::Matrix{Float64}
    particle_mean::Vector{Float64}
    particle_variance::Matrix{Float64}
    effective_particles::Vector{Float64}
    variance_updated::Vector{Bool}
    figure::Any        # a GraphFigure (posterior_graphs2.jl, included later)
end

"""
    online_filter_results(context = context)

The results of the last `estimation(posterior_sampling_method = 'online')` ([`OnlineFilterResults`](@ref)), `nothing` if there are none.
"""
online_filter_results(context::Context = context) = get(context.workspaces, :online_filter, nothing)

# the lower Cholesky factor of the variance of the kernel; MATLAB's `chol` reads the upper triangle
function online_kernel_factor(xparam::Matrix{Float64}, weights::Vector{Float64}, average::Vector{Float64}, b_square::Float64)
    d = xparam .- average
    F = cholesky(Symmetric(b_square .* ((d .* weights')*d'), :U); check = false)
    issuccess(F) || throw(NonlinearFilterError("online filter: the variance of the particles of the parameters is not positive definite. Use more particles"))
    return Matrix(F.L)
end

# the smallest value of `x` whose cumulated weight is at least each of the `levels`
function weighted_quantiles(x::AbstractVector{Float64}, weights::Vector{Float64}, levels)
    order = sortperm(x; alg = MergeSort)
    cumulated = cumsum(weights[order])
    return map(levels) do p
        j = findfirst(>=(p), cumulated)
        # (none: the sum of the weights is below p by its rounding only; MATLAB leaves 0)
        x[order[j === nothing ? length(x) : j]]
    end
end

function online_normalize!(w::Vector{Float64}, t::Int)
    s = sum(w)
    isfinite(s) && s > 0 || throw(NonlinearFilterError("online filter: no particle has a positive weight in period $t. Use more particles, or larger measurement errors"))
    w ./= s
    return w
end

"""
    online_auxiliary_filter(models, x0, Y, o::OnlineOptions; rng = Random.Xoshiro(0), after_period = nothing) -> NamedTuple

The auxiliary particle filter of Liu and West (2001) on the observations `Y` (observed variables x periods), with the particles of the first state drawn at the parameters `x0`. Ported
from matlab/estimation/online/online_auxiliary_filter.m (Dynare 7.2). The parameters are in MATLAB's order, in `x0` and in the results. `models`: one
[`OnlineModel`](@ref) for each task; the results are the same for any number of them. `after_period(t, particles)` is called after each period, with a named tuple.

What MATLAB's code does and the paper or the manual don't say (reproduced):
- the density of the first stage is that of a Student distribution with three degrees of freedom, evaluated at the squared distance, not at the distance;
- the variance of the kernel is no longer updated once the effective number of particles has been below `resampling_threshold` times the number of
  observations (not of particles);
- with pruning at order 2 the first-order states never move: they are those drawn before the first period, resampled; at order 3 pruning has no effect;
- a particle that finds a solution with its last try stops the filter all the same.
"""
function online_auxiliary_filter(models::Vector{OnlineModel}, x0::Vector{Float64}, Y::Matrix{Float64}, o::OnlineOptions; rng = Random.Xoshiro(0), after_period = nothing)
    m1 = models[1]
    settings = m1.settings
    N, np, T = o.particles, length(x0), size(Y, 2)
    ny, ns, nx = size(Y, 1), length(m1.mf0), size(m1.shocks, 1)
    N > np || throw(NonlinearFilterError("online filter: $N particles for $np estimated parameters: their variance is singular. Use more particles"))
    # one task with MATLAB's numbers, which are in the order of its loops
    workers = FDWorkers(rng isa OnlineReplay ? models[1:1] : models)
    S = online_initial_states(m1, x0, N, rng)
    pruning = settings.pruning && settings.order == 2
    S_ = pruning ? copy(S) : S
    a = (3*o.liu_west_delta - 1)/(2*o.liu_west_delta)
    b_square = 1 - a*a
    # the particles of the parameters
    ep = m1.context.work.estimated_parameters
    xparam = zeros(np, N)
    sources = particle_sources(rng, N)
    fd_run!(N, workers) do i, m
        x = view(xparam, :, i)
        while true
            online_prior_draw!(m.candidate, sources[i], ep, m.perm, m.lb, m.ub)
            solve_online_model!(m, m.candidate) && break
        end
        x .= m.candidate
    end
    weights = fill(1/N, N)
    constant = log(2*pi)*ny
    student = 2/sqrt(pi)/sqrt(3*pi)      # gamma(2)/gamma(3/2)/sqrt(3 pi)
    average, middle, deviation, lower, upper = (zeros(np, T) for _ in 1:5)
    effective, updated = zeros(T), fill(true, T)
    update = true
    kernel = zeros(np, np)
    tau, new_weights, cdf = zeros(N), zeros(N), zeros(N)
    indx, tries = zeros(Int, N), zeros(Int, N)
    param = xparam
    for t in 1:T
        y = view(Y, :, t)
        # the moments of the particles, and the centres of their kernels
        center = xparam*weights
        update && (kernel = online_kernel_factor(xparam, weights, center, b_square))
        forecast = (1 - a) .* center .+ a .* xparam
        # first stage: the weights from the prediction without shocks
        fd_run!(N, workers) do i, m
            tau[i] = 0.0
            solve_online_model!(m, forecast[:, i]) || return nothing
            fill!(m.shocks, 0.0)
            next_online_state!(m, view(S, :, i:i), view(S_, :, i:i), m.shocks)
            z = online_prediction_distance!(m, y)
            tau[i] = weights[i]*(student/(1 + z^2/3)^2 + 1e-99)
            return nothing
        end
        online_normalize!(tau, t)
        resample_indices!(indx, tau, :kitagawa, rng, cdf, cdf)
        stage1 = copy(tau)
        S = S[:, indx]
        S_ = pruning ? S_[:, indx] : S
        xparam = forecast[:, indx]
        w1 = weights[indx] ./ tau[indx]
        # second stage: new parameters and states
        sources = particle_sources(rng, N)
        new_states = similar(S)
        fd_run!(N, workers) do i, m
            source = sources[i]
            count, solved = 0, false
            while !solved
                count += 1
                filter_randn!(source, m.z)
                mul!(m.candidate, kernel, m.z)
                m.candidate .+= view(xparam, :, i)
                solved = solve_online_model!(m, m.candidate)
                if solved
                    filter_randn!(source, m.shocks)
                    next_online_state!(m, view(S, :, i:i), view(S_, :, i:i), m.Q_factor*m.shocks)
                    new_states[:, i] .= view(m.y, m.mf0, 1)
                    new_weights[i] = w1[i]*exp(-0.5*(constant + m.log_det_H + online_prediction_distance!(m, y)))
                end
                count == o.liu_west_max_resampling_tries &&
                    throw(NonlinearFilterError("Liu & West online filter: unable to solve the model: a particle needed $count tries in period $t. You can try to increase " *
                                               "liu_west_max_resampling_tries, but most likely there is an issue with the model."))
            end
            xparam[:, i] .= m.candidate
            tries[i] = count
            return nothing
        end
        S = new_states
        pruning || (S_ = S)
        online_normalize!(new_weights, t)
        weights = copy(new_weights)
        effective[t] = effective_particles(weights)
        update = update && !(effective[t] < settings.resampling_threshold*T)
        updated[t] = update
        # the distribution of the parameters
        if o.second_resampling
            resample_indices!(indx, weights, :kitagawa, rng, cdf, cdf)
            S = S[:, indx]
            S_ = pruning ? S_[:, indx] : S
            xparam = xparam[:, indx]
            weights = fill(1/N, N)
            for k in 1:np
                x = sort(xparam[k, :])
                average[k, t], deviation[k, t] = mean(x), std(x)
                lower[k, t], middle[k, t], upper[k, t] = x[Int(0.025*N)], x[Int(0.5*N)], x[Int(0.975*N)]
            end
            param = xparam
        else
            average[:, t] = xparam*weights
            for k in 1:np
                x = xparam[k, :]
                deviation[k, t] = sqrt(sum(weights .* (x .- average[k, t]).^2))
                lower[k, t], middle[k, t], upper[k, t] = weighted_quantiles(x, weights, (0.025, 0.5, 0.975))
            end
            t == T && (param = xparam[:, resample_indices!(indx, weights, :kitagawa, rng, cdf, cdf)])
        end
        after_period === nothing || after_period(t, (xparam = xparam, states = S, weights = weights, tau = stage1, tries = copy(tries), mean = average[:, t], lb95 = lower[:, t],
                                                     ub95 = upper[:, t], updated = update))
    end
    return (mean = average, median = middle, std = deviation, lb95 = lower, ub95 = upper, parameters = param, effective_particles = effective, variance_updated = updated)
end

#
# The estimation command
#

online_folder(context::Context) = joinpath(context.modfileinfo.modfilepath, "online")

"""
    online_figure(names, r, T) -> GraphFigure

The graph of matlab/estimation/online/online_auxiliary_filter.m (Dynare 7.2), "Parameters Trajectories": for each parameter the mean of the particles after each observation, on
the area of the 95% interval. MATLAB's grid is `ceil(sqrt(n))` x `floor(sqrt(n))`, too small for 3, 7, 8, 13, 14, 15, ... parameters, where MATLAB stops with an error at
the first panel outside it, after the filter and before the posterior statistics; the grid has a column more here.
"""
function online_figure(names::Vector{String}, average::Matrix{Float64}, lower::Matrix{Float64}, upper::Matrix{Float64})
    np, T = size(average)
    nr = ceil(Int, sqrt(np))
    nc = cld(np, nr)
    panels = map(1:np) do k
        base, top = minimum(lower[k, :]), maximum(upper[k, :])
        GraphPanel(k, names[k], [graph_area(1:T, upper[k, :], base; color = (0.9, 0.9, 0.9)), graph_area(1:T, lower[k, :], base; color = (1.0, 1.0, 1.0)),
                                 GraphSeries(1:T, average[k, :]; width = 2)], (1.0, Float64(T)), (base, top))
    end
    return GraphFigure("Parameters Trajectories", "param_traj_1", "online/<model>_param_traj1", nr, nc, panels, String[])
end

# the table of MATLAB's dyntable after each period
function print_online_period(names::Vector{String}, t::Int, r)
    println(t == 1 ? "\nSubsample with only the first observation.\n" : "\nSubsample with $t first observations.\n")
    width = max(maximum(length, names), length("Parameter")) + 2
    println(rpad("Parameter", width), lpad("Lower Bound (95%)", 20), lpad("Mean", 14), lpad("Upper Bound (95%)", 20))
    for k in eachindex(names)
        println(rpad(names[k], width), @sprintf("%20.6f%14.6f%20.6f", r.lb95[k], r.mean[k], r.ub95[k]))
    end
    return nothing
end

"""
    run_online_filter!(context, x0, observations, varobs, sampler::OnlineOptions, options; rng = Random.Xoshiro(0), threaded = Threads.nthreads() > 1, after_period = nothing)
        -> OnlineFilterResults

The online filter from the parameters `x0` (Dynare.jl's order), its results in `context` ([`online_filter_results`](@ref)) and in `<model>/online`: MATLAB's files
`parameters_particles-<t>.mat` (`xparam`, the particles after each period) and `parameters_particles_final.mat` (`param`), the parameters in MATLAB's order. As in MATLAB the
filter starts from the same seed at each run and leaves the global generator alone. With several Julia threads the particles are shared between them.
"""
function run_online_filter!(context::Context, x0, observations, varobs, sampler::OnlineOptions, options::EstimationOptions; rng = Random.Xoshiro(0),
                            threaded::Bool = Threads.nthreads() > 1, after_period = nothing)
    ep = context.work.estimated_parameters
    settings = online_filter_settings(options)
    data = Matrix{Union{Missing, Float64}}(observations)
    ensure_model_functions!(context)
    start = mode_search_steady_state_start(context)
    models = [OnlineModel(context, data, varobs, settings; start = start)]
    ntasks = threaded && !(rng isa OnlineReplay) ? min(Threads.nthreads(), sampler.particles) : 1
    append!(models, [OnlineModel(deepcopy(context), data, varobs, settings; start = start) for _ in 2:ntasks])
    perm, iperm = models[1].perm, models[1].iperm
    names = matlab_parameter_name.(get_parameter_names(ep))[perm]
    folder = mkpath(online_folder(context))
    r = online_auxiliary_filter(models, collect(Float64, x0)[perm], Matrix{Float64}(observations), sampler; rng = rng, after_period = function (t, p)
        MAT.matwrite(joinpath(folder, "parameters_particles-$t.mat"), Dict("xparam" => p.xparam))
        options.display && print_online_period(names, t, p)
        after_period === nothing || after_period(t, p)
        return nothing
    end)
    MAT.matwrite(joinpath(folder, "parameters_particles_final.mat"), Dict("param" => r.parameters))
    param = r.parameters[iperm, :]
    average = vec(mean(param; dims = 2))
    figure = online_figure([matlab_plot_name(ep, k) for k in perm], r.mean, r.lb95, r.ub95)
    options.nograph || draw_graph_figure!(figure, folder, options.graph_format)
    results = OnlineFilterResults(get_parameter_names(ep), r.mean[iperm, :], r.median[iperm, :], r.std[iperm, :], r.lb95[iperm, :], r.ub95[iperm, :], param, average,
                                  (param .- average)*(param .- average)' ./ size(param, 2), r.effective_particles, r.variance_updated, figure)
    context.workspaces[:online_filter] = results
    return results
end

"""
    store_online_posterior!(context, options)

The posterior statistics, the densities and their graph from the particles after the last observation, which all count the same: matlab/estimation/GetPosteriorParametersStatistics.m
and PlotPosteriorDistributions.m (Dynare 7.2) for the online filter. No log data density, no posterior mode.
"""
function store_online_posterior!(context::Context, options::EstimationOptions)
    ep = context.work.estimated_parameters
    estimation = context.results.model_results[1].estimation
    param = online_filter_results(context).parameters
    npar = size(param, 1)
    s = [mh_posterior_moments(param[k, :], options.mcmc_conf_sig) for k in 1:npar]
    stats = MHPosteriorStatistics([x.mean for x in s], [x.median for x in s], [x.var for x in s], [x.hpd_interval[1] for x in s], [x.hpd_interval[2] for x in s],
                                  reduce(vcat, [transpose(x.deciles) for x in s]), NaN, Float64[])
    store_mh_parameter_statistics!(ep, stats)
    estimation.mh_chains = nothing
    estimation.mh_statistics = stats
    delete!(estimation.marginal_density, "ModifiedHarmonicMean")
    if options.display
        println("\nESTIMATION RESULTS\n")
        table = Matrix{Any}(undef, npar + 1, 5)
        table[1, :] .= ["Parameter", "Prior mean", "Post. mean", "$(round(Int, 100*options.mcmc_conf_sig))% HPD interval", "Prior stdev"]
        for (k, name) in enumerate(get_parameter_names(ep))
            p1, p2 = declared_prior_moments(ep, k)
            table[k+1, :] .= [name, p1, stats.mean[k], ClosedInterval(stats.hpd_lb[k], stats.hpd_ub[k]), p2]
        end
        dynare_table(table, "Posterior statistics")
    end
    names = [matlab_plot_name(ep, k) for k in 1:npar]
    densities = [posterior_kernel_density(param[k, :]) for k in 1:npar]
    dens, no_mode = first.(densities), fill(NaN, npar)
    prior, files = nothing, String[]
    if !options.nograph
        prior = [hcat(draw_prior_density(ep, k)[1:2]...) for k in 1:npar]
        files = plot_posterior_distributions(context, names, dens, prior, no_mode, options.graph_format)
    end
    context.workspaces[:posterior_densities] = PosteriorDensityResults(names, dens, last.(densities), prior, no_mode, files)
    return nothing
end

# What the filter needs at order 1 too, where initial_estimation_checks.m tests neither (MATLAB goes on with NaN or infinite weights and stops at a Cholesky decomposition)
function online_data_checks(context::Context, observations)
    any(ismissing, observations) && error("estimation: the online filter does not support missing observations")
    H = context.work.Sigma_m
    count(>(0), diag(H)) < size(observations, 1) && error("estimation: the online filter requires as many measurement errors as observed variables")
    (context.modfileinfo.has_trends || !isempty(get(context.workspaces, :observation_trends, ()))) &&
        error("estimation: the online filter does not support trends (that of MATLAB Dynare ignores them)")
    return nothing
end

"""
    online_estimation!(context, x0, observations, varobs, sampler::OnlineOptions, options, var_list; observed_constant = nothing, kwargs...)

The estimation command with the online filter, after its checks (matlab/estimation/dynare_estimation_1.m, Dynare 7.2): the filter from the parameters `x0`, the posterior statistics, at
order 1 the classical smoother at their mean (`frequentist_smoother`, with `filter_step_ahead`) and its `forecast`. The parameters stay at their posterior mean. `kwargs`: those of [`run_online_filter!`](@ref).
"""
function online_estimation!(context::Context, x0, observations, varobs, sampler::OnlineOptions, options::EstimationOptions, var_list::Vector{String}; observed_constant = nothing, kwargs...)
    results = context.results.model_results[1]
    estimation = results.estimation
    online_data_checks(context, observations)
    clear_posterior_mode!(estimation)
    estimation.convergence = nothing
    estimation.posterior_smoother = nothing
    run_online_filter!(context, x0, observations, varobs, sampler, options; kwargs...)
    store_online_posterior!(context, options)
    options.sub_draws == 0 && options.display && println("Estimation::mcmc: sub_draws was set to 0. Skipping posterior computations.")
    posterior_mean = collect(Float64, context.work.estimated_parameters.posterior_mean)
    if options.order > 1
        set_estimated_parameters!(context, posterior_mean)
        return nothing
    end
    previous = estimation.smoother
    set_estimated_parameters!(context, posterior_mean)
    if !options.frequentist_smoother
        options.forecast > 0 && error("estimation: the forecast option needs the smoother, which frequentist_smoother = false turns off")
        return nothing
    end
    s0 = estimation.smoother
    estimation_smoother!(context, posterior_mean, observations, varobs, options; observed_constant = observed_constant)
    estimation.smoother !== s0 && plot_classical_smoother_results!(context, observations, observed_constant, options)
    options.forecast > 0 && estimation_forecast!(context, options.forecast, options.conf_sig, var_list)
    select_smoother_variables!(context, options, var_list, previous)
    return nothing
end
