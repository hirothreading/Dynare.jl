# The samplers of the estimation command that start from draws of the prior: 'hssmc' (hssmc.jl), 'dsmh' (dsmh.jl) and 'dime_mcmc' (dime.jl),
# what they share and what the command does with their draws.
#
# Ported from MATLAB Dynare 7.2 (Dynare Team, GPL-3+): matlab/estimation/smc/smc_samplers_initialization.m, tempered_likelihood.m,
# matlab/utilities/general/kitagawa.m, matlab/estimation/check_posterior_sampler_options.m (the cases of these samplers), and what
# dynare_estimation_1.m, GetPosteriorParametersStatistics.m, GetPosteriorMeanVariance.m, GetAllPosteriorDraws.m, get_posterior_subsample.m,
# set_number_of_subdraws.m and compute_posterior_covariance_matrix.m do for them.
#
# The samplers work on the parameters in MATLAB's order. MATLAB evaluates the posterior of the particles in a loop; here several tasks do, each on its own
# copy of the context. The random numbers are drawn before each loop, so that the results don't depend on the number of threads.

"""
    SMCSamplerOptions

The options of a sampler that starts from draws of the prior: [`HSSMCOptions`](@ref), [`DSMHOptions`](@ref) or [`DIMEOptions`](@ref).
"""
abstract type SMCSamplerOptions end

#############################################################################################
# The random numbers
#############################################################################################

"""
    SMCRandomSource

The random numbers of a sampler: `smc_uniform!(source)`, one uniform number (resampling); `smc_uniforms!(source, U)` and
`smc_normals!(source, Z)`, which fill arrays before the particles are moved; `smc_integer!(source, n)`, an integer between 1 and `n`. The parity tests
replay MATLAB's.
"""
abstract type SMCRandomSource end

struct SMCDefaultRandom{R<:AbstractRNG} <: SMCRandomSource
    rng::R
end
smc_uniform!(s::SMCDefaultRandom) = rand(s.rng)
smc_uniforms!(s::SMCDefaultRandom, U) = rand!(s.rng, U)
smc_normals!(s::SMCDefaultRandom, Z) = randn!(s.rng, Z)
smc_integer!(s::SMCDefaultRandom, n::Integer) = rand(s.rng, 1:n)

#############################################################################################
# The posterior of the particles
#############################################################################################

"""
    SMCTarget(kernels, logprior, lb, ub)

What the samplers need of the posterior, the parameters in MATLAB's order: `kernels`, functions that give the log posterior kernel, one for each task that
evaluates particles (they must not share a workspace); `logprior`, the log density of the prior; `lb` and `ub`, the bounds of the parameters
(those of the priors with `prior_trunc`, cut by those of `estimated_params`), outside which there is no posterior; `prior_lb` and `prior_ub`, those of
the priors alone; `prior_mean`, the declared prior means.
"""
struct SMCTarget{F}
    kernels::Vector{Any}
    logprior::F
    lb::Vector{Float64}
    ub::Vector{Float64}
    prior_lb::Vector{Float64}
    prior_ub::Vector{Float64}
    prior_mean::Vector{Float64}
end
SMCTarget(kernels, logprior, lb, ub; prior_lb = lb, prior_ub = ub, prior_mean = (lb .+ ub) ./ 2) =
    SMCTarget(collect(Any, kernels), logprior, lb, ub, prior_lb, prior_ub, prior_mean)

smc_inside(x, lb, ub) = all(k -> lb[k] <= x[k] <= ub[k], eachindex(x))

# the log posterior kernel, -Inf where there is none (dsge_likelihood.m: an infinite value)
function smc_kernel(t::SMCTarget, kernel, x)
    smc_inside(x, t.lb, t.ub) || return -Inf
    v = try
        kernel(x)
    catch e
        e isa Union{OccbinUnsupportedError, ModelFunctionsError, InterruptException} && rethrow()
        -Inf
    end
    return isnan(v) ? -Inf : Float64(v)
end

"""
    tempered_likelihood(target, kernel, x, lambda) -> (tempered log posterior kernel, log likelihood)

The log likelihood is the log posterior kernel less the log prior, and the tempered kernel `lambda * log likelihood + log prior` (ported from
matlab/estimation/smc/tempered_likelihood.m, Dynare 7.2). `(-Inf, -Inf)` where there is no posterior.
"""
function tempered_likelihood(t::SMCTarget, kernel, x, lambda::Real)
    logpost = smc_kernel(t, kernel, x)
    isfinite(logpost) || return -Inf, -Inf
    logprior = t.logprior(x)
    loglik = logpost - logprior
    isfinite(loglik) || return -Inf, -Inf
    return lambda * loglik + logprior, loglik
end

"""
    smc_foreach(f, target, n)

Calls `f(j, kernel)` for `j = 1, ..., n`, on as many tasks as `target` has kernels, each with its own. What `f(j, kernel)` does must depend on `j` only.
"""
function smc_foreach(f, t::SMCTarget, n::Integer)
    ntasks = min(length(t.kernels), n)
    if ntasks <= 1
        foreach(j -> f(j, t.kernels[1]), 1:n)
        return nothing
    end
    next = Threads.Atomic{Int}(1)
    tasks = map(1:ntasks) do k
        kernel = t.kernels[k]
        Threads.@spawn while true
            j = Threads.atomic_add!(next, 1)
            j > n && break
            f(j, kernel)
        end
    end
    failure = nothing
    for task in tasks
        try
            fetch(task)
        catch e
            failure = something(failure, e isa TaskFailedException ? e.task.exception : e)
        end
    end
    failure === nothing || throw(failure)
    return nothing
end

"""
    smc_initial_particles(target, n, draw; max_draws = 100_000) -> (particles, tlogpost, loglik)

`n` draws of the prior with a finite likelihood, in columns (ported from matlab/estimation/smc/smc_samplers_initialization.m, Dynare 7.2). `draw(j)` gives a
new draw for particle `j`, from a random stream of its own. The tempered kernel is that of a weight 0 on the likelihood: the log prior. MATLAB
looks for a valid draw without end; here the search stops with an error after `max_draws` draws.
"""
function smc_initial_particles(t::SMCTarget, n::Integer, draw; max_draws::Integer = 100_000)
    particles = zeros(length(t.lb), n)
    tlogpost, loglik = zeros(n), zeros(n)
    smc_foreach(t, n) do j, kernel
        for k in 1:max_draws
            x = draw(j)
            if smc_inside(x, t.prior_lb, t.prior_ub)
                tlogpost[j], loglik[j] = tempered_likelihood(t, kernel, x, 0.0)
                if isfinite(loglik[j])
                    particles[:, j] = x
                    return nothing
                end
            end
        end
        error("estimation: no draw of the prior with a finite likelihood in $max_draws draws (particle $j)")
    end
    return particles, tlogpost, loglik
end

"""
    kitagawa(weights, noise, m = length(weights)) -> indices

Systematic resampling (Kitagawa, 1996): `m` indices of `weights` (which sum to 1) with one uniform number `noise` (ported from
matlab/utilities/general/kitagawa.m, Dynare 7.2). When rounding leaves the sum of the weights below the last point, MATLAB stops with an index out of range; here the
last particle is taken.
"""
function kitagawa(weights::AbstractVector, noise::Real, m::Integer = length(weights))
    c = cumsum(weights)
    indices = zeros(Int, m)
    j = 1
    for i in 1:m
        w = (i - 1 + noise) * (1.0 / m)
        while j < length(c) && w > c[j]
            j += 1
        end
        indices[i] = j
    end
    return indices
end

"""
    smc_reweight(weights, increments) -> (weights, log of the sum, effective sample size)

The importance weights `weights .* exp.(increments)`, normalized. MATLAB (hssmc.m, dsmh.m) takes the exponentials of the increments: where the largest is above 709, or
all of them are below -745, its weights are `NaN` (hssmc stops in `chol`, dsmh never ends). Here the largest increment is taken out first.
"""
function smc_reweight(weights::AbstractVector, increments::AbstractVector)
    top = maximum(increments)
    w = weights .* exp.(increments .- top)
    total = sum(w)
    w ./= total
    return w, log(total) + top, 1 / sum(abs2, w)
end

# the lower Cholesky factor of the weighted covariance of the particles
function smc_covariance_factor(particles::AbstractMatrix, weights::AbstractVector, sampler::AbstractString)
    z = particles .- particles * weights
    R = z * (transpose(z) .* weights)
    R = 0.5 .* (R .+ transpose(R))
    F = cholesky(Symmetric(R, :L); check = false)
    issuccess(F) || error("estimation: $sampler: the covariance matrix of the particles is not positive definite. " *
                          "There may be too few particles for $(size(particles, 1)) parameters.")
    return Matrix(F.L)
end

#############################################################################################
# The options
#############################################################################################

"""
    smc_sampler_options(method, list) -> SMCSamplerOptions or nothing

The options of `posterior_sampler_options = (...)` (`list`: pairs) of the samplers of this file, `nothing` for another method. An option
MATLAB doesn't know gives its warning.
"""
function smc_sampler_options(method::AbstractString, list)
    method == "hssmc" && return smc_read_options(HSSMCOptions, "hssmc", list)
    method == "dsmh" && return smc_read_options(DSMHOptions, "dsmh", list)
    method == "dime_mcmc" && return smc_read_options(DIMEOptions, "dime", list)
    return nothing
end

# the fields of T are the options; integer fields take whole numbers
function smc_read_options(::Type{T}, name::AbstractString, list) where {T<:SMCSamplerOptions}
    kw = Dict{Symbol, Any}()
    for (key, v) in list
        k = findfirst(f -> String(f) == key, fieldnames(T))
        if k === nothing
            @warn "$name: Unknown option ($key)!"
            continue
        end
        x = sampler_number(key, v)
        if fieldtype(T, k) == Int
            isinteger(x) || error("estimation: posterior_sampler_options: $name: $key must be an integer (got $v)")
            x = Int(x)
        end
        kw[Symbol(key)] = x
    end
    return T(; kw...)
end

smc_check(condition::Bool, name, what) =
    condition ? nothing : error("estimation: posterior_sampler_options: $name: $what")

# dynare_estimation_1.m: no mode search and no Metropolis-Hastings, whatever the command asks for. In Dynare.jl `mcmc_replic > 0` says that posterior
# draws come next; `cova_compute` has no effect.
function smc_estimation_options!(context::Context, opt::Dict{String, Any}, sampler::SMCSamplerOptions)
    if sampler isa DIMEOptions
        get(opt, "mh_posterior_mode_estimation", false) &&
            error("estimation: mh_posterior_mode_estimation with posterior_sampling_method = 'dime_mcmc' is not supported yet")
        # as options_.prior_trunc, the change stays for the commands after
        if opt["prior_trunc"] != 0
            println("Estimation::mcmc: DIME requires no prior truncation. Resetting options_.prior_trunc=0.")
            opt["prior_trunc"] = context.workspaces[:prior_trunc] = 0.0
        end
    end
    merge!(opt, Dict{String, Any}("mode_compute" => 0, "mcmc_replic" => 1, "mh_recover" => false, "load_mh_file" => false,
                                  "load_results_after_load_mh" => false, "mh_tune_jscale" => false, "cova_compute" => true,
                                  "mh_posterior_mode_estimation" => false))
    return nothing
end

check_posterior_sampler(::SMCSamplerOptions, options) = nothing
# these samplers start from the prior
slice_runs_alone(::SMCSamplerOptions, options) = true

#############################################################################################
# The command
#############################################################################################

"""
    SMCResults

What a sampler of the `estimation` command that starts from the prior gives (accessor [`smc_sampler_results`](@ref)):
- `method`, `options`;
- `particles` (draws × parameters, Dynare.jl's order), the draws of the posterior, with their `logpost` (log posterior kernel) and
  `loglikelihood`;
- `mean` and `covariance` of the draws (MATLAB: `oo_.posterior.metropolis.mean` and `Variance`, divided by the number of draws);
- `log_marginal_density` (MATLAB: `oo_.MarginalDensity.hssmc`, `.dsmh`; `NaN` with 'dime_mcmc', which gives none);
- `details`, what the sampler did: see [`hssmc_sampler`](@ref), [`dsmh_sampler`](@ref) and [`dime_sampler`](@ref).
"""
struct SMCResults
    method::String
    options::SMCSamplerOptions
    particles::Matrix{Float64}
    logpost::Vector{Float64}
    loglikelihood::Vector{Float64}
    mean::Vector{Float64}
    covariance::Matrix{Float64}
    log_marginal_density::Float64
    details::Any
end

"""
    smc_sampler_results(context = context)

The results of the last `estimation` with `posterior_sampling_method = 'hssmc'`, `'dsmh'` or `'dime_mcmc'` ([`SMCResults`](@ref)), `nothing` before one.
"""
smc_sampler_results(context::Context = context) = get(context.workspaces, :smc_sampler, nothing)

"""
    smc_target(context, observations, varobs; threaded = Threads.nthreads() > 1) -> (target, setup)

The [`SMCTarget`](@ref) of the estimated model, with [`mh_setup`](@ref)'s output. With `threaded`, one kernel per Julia thread, each on its own copy of `context`.
"""
function smc_target(context::Context, observations, varobs; threaded::Bool = Threads.nthreads() > 1)
    s = mh_setup(context, observations, varobs)
    ep = context.work.estimated_parameters
    kernels = Any[s.logpost]
    if threaded
        ensure_model_functions!(context)
        for _ in 2:Threads.nthreads()
            c = deepcopy(context)
            push!(kernels, mh_log_posterior(DSGELogPosteriorDensity(c, observations, varobs), c, s.start, s.iperm))
        end
    end
    iperm = s.iperm
    return SMCTarget(kernels, x -> logpriordensity(x[iperm], ep), s.proposal_bounds...; prior_lb = s.lb, prior_ub = s.ub,
                     prior_mean = collect(Float64, declared_prior_means(ep)[s.perm])), s
end

# The draws of the prior of each particle: the uniform numbers are those of MATLAB's stream of the particle (seed + j,
# smc_samplers_initialization.m), which gives MATLAB's particles where all the priors are uniform; the others come from a Julia stream.
function smc_prior_draws(context::Context, perm, n::Integer, rng::AbstractRNG)
    draw = slice_prior_draw(context, perm)
    seed = slice_seed(context)
    streams = [SliceRandom(slice_twister(seed + j), Xoshiro(rand(rng, UInt64))) for j in 1:n]
    return j -> draw(streams[j])
end

"""
    smc_posterior_statistics(draws, conf_sig) -> MHPosteriorStatistics

The posterior statistics of each parameter (columns of `draws`), as GetPosteriorParametersStatistics.m (Dynare 7.2). The modified harmonic
mean, which MATLAB doesn't compute with these samplers, is `NaN`.
"""
function smc_posterior_statistics(draws::AbstractMatrix, conf_sig::Real)
    m = [mh_posterior_moments(view(draws, :, k), conf_sig) for k in axes(draws, 2)]
    return MHPosteriorStatistics([s.mean for s in m], [s.median for s in m], [s.var for s in m], [s.hpd_interval[1] for s in m],
                                 [s.hpd_interval[2] for s in m], reduce(vcat, [transpose(s.deciles) for s in m]), NaN, Float64[])
end

"""
    estimation_smc!(context, observations, varobs, sampler, options, var_list; rng = Random.default_rng(),
                    threaded = Threads.nthreads() > 1)

The `estimation` command from the sampler to the posterior analyses with a sampler that starts from the prior (matlab/estimation/dynare_estimation_1.m, Dynare 7.2):
the draws, the statistics of each parameter, their densities, then [`posterior_analyses!`](@ref) (posterior IRFs, moments, smoother and
forecasts). The draws are stored as one chain without draws to drop (`results.estimation.mh_chains`) and in [`smc_sampler_results`](@ref).

As in MATLAB there is no posterior mode (with 'dime_mcmc': the draw with the largest posterior kernel), no convergence diagnostics (with 'dime_mcmc': [`trace_plot_dime`](@ref)) and no modified harmonic mean; `mh_replic`, `mh_drop`, `mh_nblocks`, `mode_compute`,
`load_mh_file` and `mh_recover` have no effect. What an estimation before left of these results is erased (MATLAB keeps it, and displays the
previous statistics of the standard deviations of the shocks in the place of the new ones: DYNARE_BUGS.md #372).
"""
function estimation_smc!(context::Context, observations, varobs, sampler::SMCSamplerOptions, options::EstimationOptions,
                         var_list::Vector{String}; rng::AbstractRNG = Random.default_rng(), threaded::Bool = Threads.nthreads() > 1)
    target, s = smc_target(context, observations, varobs; threaded = threaded)
    master = Xoshiro(rand(rng, UInt64))
    # BLAS on one thread, whatever the number of Julia threads: the results don't depend on it
    blas_threads = BLAS.get_num_threads()
    BLAS.set_num_threads(1)
    out = try
        with_model_functions_frozen() do
            smc_sample(sampler, target, n -> smc_prior_draws(context, s.perm, n, master), SMCDefaultRandom(master); display = options.display,
                       nobs = size(observations, 2))
        end
    finally
        BLAS.set_num_threads(blas_threads)
    end
    store_smc_results!(context, sampler, out, s.iperm, options)
    # trace_plot_dime.m, whatever nograph
    sampler isa DIMEOptions && !options.nodiagnostic && trace_plot_dime(context, out.lprobs, size(out.particles, 2) ÷ size(out.lprobs, 2) - 1; formats = options.graph_format)
    # no draw is dropped
    all_draws = with_fields(options; mcmc_drop = 0.0)
    posterior_distributions!(context, all_draws)
    posterior_analyses!(context, observations, varobs, all_draws, var_list)
    plot_dsge_var_irf!(context, observations, options)
    return nothing
end

"""
    store_smc_results!(context, sampler, out, iperm, options) -> SMCResults

Stores what `sampler` gives (`out`, the parameters in MATLAB's order; `iperm` back to Dynare.jl's) and the posterior statistics, and displays them, as
[`estimation_smc!`](@ref) describes.
"""
function store_smc_results!(context::Context, sampler::SMCSamplerOptions, out, iperm, options::EstimationOptions)
    results = context.results.model_results[1].estimation
    ep = context.work.estimated_parameters
    clear_posterior_mode!(results)
    delete!(results.marginal_density, "ModifiedHarmonicMean")
    # back to Dynare.jl's order
    draws = Matrix{Float64}(transpose(out.particles[iperm, :]))
    n = size(draws, 1)
    mu = vec(sum(draws; dims = 1)) ./ n
    z = draws .- transpose(mu)
    r = SMCResults(smc_method(sampler), sampler, draws, out.logpost, out.loglikelihood, mu, transpose(z) * z ./ n, out.log_marginal_density, out)
    context.workspaces[:smc_sampler] = r
    results.mh_chains = MHChains(reshape(draws, n, :, 1), reshape(r.logpost, :, 1), zeros(0, size(draws, 2)), Float64[], [0], NaN)
    if sampler isa DIMEOptions
        # fill_mh_mode in dynare_estimation_1.m
        results.posterior_mode = dime_mode(out.chains, out.lprobs)[iperm]
        results.posterior_mode_std = fill(NaN, length(iperm))
    end
    isnan(r.log_marginal_density) || (results.marginal_density[r.method] = r.log_marginal_density)
    stats = smc_posterior_statistics(draws, options.mcmc_conf_sig)
    store_mh_parameter_statistics!(ep, stats)
    results.mh_statistics = stats
    if options.display
        println("\nESTIMATION RESULTS\n")
        isnan(r.log_marginal_density) || @printf("Log data density is %f.\n", r.log_marginal_density)
        display_posterior_statistics(context, stats, options.mcmc_conf_sig)
    end
    return r
end
