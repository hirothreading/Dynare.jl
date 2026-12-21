# Random-walk Metropolis-Hastings as MATLAB Dynare 7.2 runs it for the `estimation` command, and
# the posterior statistics computed from its draws.
#
# Ported from (Dynare 7.2):
#   matlab/estimation/posterior_sampler.m, posterior_sampler_core.m (computeMHBlock),
#   posterior_sampler_initialization.m, posterior_sampler_iteration.m
#   (random_walk_metropolis_hastings), matlab/distributions/rand_multivariate_normal.m,
#   matlab/estimation/CutSample.m, posterior_moments.m, compute_mh_covariance_matrix.m,
#   recursive_moments.m, marginal_density.m, GetPosteriorParametersStatistics.m,
#   matlab/estimation/dynare_estimation_init.m (default mh_jscale),
#   matlab/utilities/estimation/set_mcmc_prior_bounds.m.
#
# The sampler works on the parameters in MATLAB's order (`matlab_parameter_order`): the proposal
# is built from the Cholesky factor of the proposal covariance, which depends on the order.

"""
    MHOptions(; replic = 20000, nblck = 2, jscale = NaN, init_scale_factor = 2.0, drop = 0.5,
              conf_sig = 0.9, max_number_of_bytes = 1e8, harmonic_mean_tolerance = 0.01)

Options of the random-walk Metropolis-Hastings sampler, with MATLAB Dynare 7.2's defaults
(matlab/default_option_values.m): `mh_replic`, `mh_nblck`, `mh_jscale` (`NaN` means MATLAB's
default `2.38/sqrt(npar)`, dynare_estimation_init.m), `mh_init_scale_factor`, `mh_drop`,
`mh_conf_sig`, `MaxNumberOfBytes` (MATLAB stores the draws in files of at most this size, which
affects which draws `compute_mh_covariance_matrix.m` searches for the posterior kernel's maximum)
and `marginal_data_density.harmonic_mean.tolerance`.
"""
Base.@kwdef struct MHOptions
    replic::Int = 20000
    nblck::Int = 2
    jscale::Float64 = NaN
    init_scale_factor::Float64 = 2.0
    drop::Float64 = 0.5
    conf_sig::Float64 = 0.9
    max_number_of_bytes::Float64 = 1e8
    harmonic_mean_tolerance::Float64 = 0.01
end

mh_jscale(options::MHOptions, npar) = isnan(options.jscale) ? 2.38 / sqrt(npar) : options.jscale

# Sources of the random numbers. The replay source feeds the sampler the normal vectors and
# uniforms MATLAB drew, in the order MATLAB drew them, to check the sampler draw for draw.
abstract type MHRandomSource end

struct MHDefaultRandom{R<:AbstractRNG} <: MHRandomSource
    rng::R
end
MHDefaultRandom() = MHDefaultRandom(Random.default_rng())
mh_randn!(s::MHDefaultRandom, z) = randn!(s.rng, z)
mh_rand(s::MHDefaultRandom) = rand(s.rng)

mutable struct MHReplayRandom <: MHRandomSource
    normals::Matrix{Float64}   # one column per call of rand_multivariate_normal
    uniforms::Vector{Float64}  # one per acceptance test
    inormal::Int
    iuniform::Int
end
MHReplayRandom(normals, uniforms) = MHReplayRandom(normals, uniforms, 0, 0)
function mh_randn!(s::MHReplayRandom, z)
    s.inormal += 1
    s.inormal <= size(s.normals, 2) || error("MHReplayRandom: no normal draws left")
    z .= view(s.normals, :, s.inormal)
end
function mh_rand(s::MHReplayRandom)
    s.iuniform += 1
    s.iuniform <= length(s.uniforms) || error("MHReplayRandom: no uniform draws left")
    return s.uniforms[s.iuniform]
end

"""
    MHChains

Draws of the random-walk Metropolis-Hastings sampler. `draws[i, :, b]` is the `i`-th draw of
chain (MATLAB: block) `b` and `logpost[i, b]` its log posterior kernel; the initial points are not
draws (as in MATLAB). `accepted[b]` counts the accepted proposals of chain `b`.
"""
struct MHChains
    draws::Array{Float64,3}
    logpost::Matrix{Float64}
    initial::Matrix{Float64}          # nblck × npar
    initial_logpost::Vector{Float64}
    accepted::Vector{Int}
    jscale::Float64
end

"""
    mh_initial_values(logpost, mode, d, jscale, lb, ub, options, rng)

The initial point of each chain (matlab/estimation/posterior_sampler_initialization.m, Dynare
7.2). With one chain, the posterior `mode`. With several, a draw from a normal centred on the
mode, with Cholesky factor `d * mh_init_scale_factor * jscale`, accepted when it lies within the
bounds (inclusive) and its log posterior kernel is finite; after 100 failed draws, each further
failure reduces `mh_init_scale_factor` by 10% (MATLAB's `nointeractive` behaviour; interactive
MATLAB asks for a new value), and after 10 such reductions the search fails.
"""
function mh_initial_values(logpost, mode, d, jscale, lb, ub, options::MHOptions, rng::MHRandomSource)
    npar = length(mode)
    nblck = options.nblck
    ix2 = zeros(nblck, npar)
    ilogpo2 = zeros(nblck)
    if nblck == 1
        all(lb .<= mode .<= ub) || error("MCMC: the posterior mode lies outside the prior bounds")
        ix2[1, :] .= mode
        ilogpo2[1] = logpost(mode)
        return ix2, ilogpo2
    end
    init_scale_factor = options.init_scale_factor
    z = zeros(npar)
    for j in 1:nblck
        validate = false
        init_iter = 0
        trial = 1
        while !validate && trial <= 10
            mh_randn!(rng, z)
            # rand_multivariate_normal(xparam1', d*mh_init_scale_factor*mh_jscale, npar)
            candidate = mode .+ transpose(d * init_scale_factor * jscale) * z
            if all(candidate .>= lb) && all(candidate .<= ub)
                ix2[j, :] .= candidate
                ilogpo2[j] = logpost(candidate)
                isfinite(ilogpo2[j]) && (validate = true)
            end
            init_iter += 1
            if !validate && init_iter > 100
                init_scale_factor *= 0.9
                @warn "MCMC: no valid initial value in 100 trials; mh_init_scale_factor reduced to $init_scale_factor"
                trial += 1
            end
        end
        validate || error("MCMC: unable to find a starting value for chain $j")
    end
    return ix2, ilogpo2
end

"""
    mh_sample_chain!(draws, logpo2, logpost, x0, lp0, P, lb, ub, rng; trace = nothing)

Runs one random-walk Metropolis-Hastings chain from `x0` (log posterior kernel `lp0`), filling
`draws` (replic × npar) and `logpo2` (matlab/estimation/posterior_sampler_core.m and
posterior_sampler_iteration.m, Dynare 7.2). `P` is the transpose of the proposal's upper Cholesky
factor: the proposal is `last_draw + P * z` with `z` standard normal (MATLAB: `last_draw + z' *
chol`). A proposal outside the bounds (strict inequalities) or whose log posterior kernel isn't
finite is rejected without drawing the uniform of the acceptance test, as in MATLAB. Errors in the
log posterior give `-Inf`, except `OccbinUnsupportedError`. If `trace` is a vector, the log
posterior kernel of each proposal and the uniform of its acceptance test (`NaN` if none is drawn)
are pushed to it. Returns the number of accepted proposals.
"""
function mh_sample_chain!(draws, logpo2, logpost, x0, lp0, P, lb, ub, rng::MHRandomSource; trace = nothing)
    npar = length(x0)
    z = zeros(npar)
    par = zeros(npar)
    last_draw = collect(Float64, x0)
    last_posterior = lp0
    accepted = 0
    for i in axes(draws, 1)
        mh_randn!(rng, z)
        mul!(par, P, z)
        par .+= last_draw
        lp = -Inf
        if all(par .> lb) && all(par .< ub)
            lp = try
                logpost(par)
            catch e
                e isa OccbinUnsupportedError && rethrow()
                -Inf
            end
        end
        r = lp - last_posterior
        u = lp > -Inf ? mh_rand(rng) : NaN
        trace === nothing || push!(trace, (lp, u))
        if lp > -Inf && log(u) < r
            last_draw .= par
            last_posterior = lp
            accepted += 1
        end
        view(draws, i, :) .= last_draw
        logpo2[i] = last_posterior
    end
    return accepted
end

"""
    mh_sample(logposts, ix2, ilogpo2, proposal_chol, lb, ub, replic, rngs; threaded = false, trace = nothing)

Runs chain `b` from row `b` of `ix2` with log posterior `logposts[b]` and random numbers from
`rngs[b]` (see [`mh_sample_chain!`](@ref)); the same object may serve several chains, which then
run one after the other, as in MATLAB without a parallel pool. With `threaded = true`, the chains
run on separate Julia tasks: each needs its own log posterior (with its own workspace) and its
own random numbers.
"""
function mh_sample(logposts, ix2, ilogpo2, proposal_chol, lb, ub, replic, rngs; threaded = false, trace = nothing)
    nblck, npar = size(ix2)
    draws = Array{Float64}(undef, replic, npar, nblck)
    logpo2 = Matrix{Float64}(undef, replic, nblck)
    accepted = zeros(Int, nblck)
    P = Matrix(transpose(proposal_chol))
    run_chain(b) = mh_sample_chain!(view(draws, :, :, b), view(logpo2, :, b), logposts[b], ix2[b, :], ilogpo2[b],
                                    P, lb, ub, rngs[b]; trace = trace)
    if threaded
        (trace === nothing && allunique(logposts) && allunique(rngs)) ||
            error("mh_sample: threaded chains need their own log posterior and random numbers, and no trace")
        tasks = [Threads.@spawn(run_chain(b)) for b in 1:nblck]
        for b in 1:nblck
            accepted[b] = try
                fetch(tasks[b])
            catch e
                e isa TaskFailedException ? throw(e.task.exception) : rethrow()
            end
        end
    else
        for b in 1:nblck
            accepted[b] = run_chain(b)
        end
    end
    return draws, logpo2, accepted
end

"""
    rwmh_sampler(logpost, mode, invhess, lb, ub; options = MHOptions(), rng = MHDefaultRandom(),
                 chain_logposts = nothing, chain_rngs = nothing, threaded = false, trace = nothing)

The random-walk Metropolis-Hastings sampler of MATLAB Dynare 7.2's `estimation` command, on a
log posterior kernel `logpost` of a parameter vector. The proposal covariance is
`jscale^2 * invhess` (MATLAB: Cholesky factor `chol(invhess) * diag(jscale)`), `lb` and `ub` are
the prior bounds. The initial points are drawn with `logpost` and `rng`; the chains then use
`chain_logposts[b]` and `chain_rngs[b]` if given (else `logpost` and `rng`; `chain_rngs` may also
be a function returning a new random source, called for each chain after the initial points), on
separate tasks if `threaded` (see [`mh_sample`](@ref)). Returns an [`MHChains`](@ref). `trace`: see
[`mh_sample_chain!`](@ref).
"""
function rwmh_sampler(logpost, mode, invhess, lb, ub; options::MHOptions = MHOptions(),
                      rng::MHRandomSource = MHDefaultRandom(), chain_logposts = nothing,
                      chain_rngs = nothing, threaded = false, trace = nothing)
    npar = length(mode)
    all(isfinite, invhess) || error("MCMC: the proposal covariance (inverse Hessian at the mode) has non-finite entries")
    F = cholesky(Symmetric(Matrix{Float64}(invhess), :U); check = false)
    issuccess(F) || error("MCMC: the proposal covariance (inverse Hessian at the mode) is not positive definite")
    d = Matrix(F.U)
    jscale = mh_jscale(options, npar)
    ix2, ilogpo2 = mh_initial_values(logpost, mode, d, jscale, lb, ub, options, rng)
    logposts = chain_logposts === nothing ? fill(logpost, options.nblck) : chain_logposts
    rngs = chain_rngs === nothing ? fill(rng, options.nblck) :
           chain_rngs isa Function ? [chain_rngs() for _ in 1:options.nblck] : chain_rngs
    draws, logpo2, accepted = mh_sample(logposts, ix2, ilogpo2, d * jscale, lb, ub, options.replic, rngs;
                                        threaded = threaded, trace = trace)
    return MHChains(draws, logpo2, ix2, ilogpo2, accepted, jscale)
end

# ---------------------------------------------------------------------------------------------
# Posterior statistics from the draws

# MATLAB's round: halves away from zero
matlab_round(x) = round(Int, x, RoundNearestTiesAway)

"""
    mh_first_draw(replic, drop)

The first draw kept in each chain after dropping the first `drop` share of the draws
(matlab/estimation/CutSample.m, Dynare 7.2).
"""
mh_first_draw(replic, drop) = max(1, floor(Int, drop * replic) + 1)

mh_max_nruns(npar, options::MHOptions) = ceil(Int, options.max_number_of_bytes / (npar + 2) / 8)

"""
    mh_kept_draws(chains, options)

The draws kept after dropping the first `mh_drop` share of each chain, chain after chain, as
`GetAllPosteriorDraws.m` collects them, and their log posterior kernel.
"""
function mh_kept_draws(chains::MHChains, options::MHOptions)
    replic, npar, nblck = size(chains.draws)
    first = mh_first_draw(replic, options.drop)
    x = reduce(vcat, [chains.draws[first:end, :, b] for b in 1:nblck])
    lp = reduce(vcat, [chains.logpost[first:end, b] for b in 1:nblck])
    return x, lp
end

"""
    mh_posterior_moments(xx, conf_sig)

Posterior mean, median, variance, highest posterior density interval and deciles of the draws
`xx` of one parameter (matlab/estimation/posterior_moments.m, Dynare 7.2, without the kernel
density estimate).
"""
function mh_posterior_moments(xx::AbstractVector, conf_sig)
    xx = sort(xx)
    post_mean = mean(xx)
    post_median = median(xx)
    post_var = var(xx)
    number_of_draws = length(xx)
    hpd_draws = matlab_round((1 - conf_sig) * number_of_draws)
    if hpd_draws > 2
        kk = zeros(hpd_draws)
        jj = number_of_draws - hpd_draws
        for ii in 1:hpd_draws
            kk[ii] = xx[jj] - xx[ii]
            jj += 1
        end
        kmin, idx = findmin(kk)
        hpd_interval = [xx[idx], xx[idx] + kmin]
    else
        hpd_interval = [NaN, NaN]
    end
    if number_of_draws > 9
        post_deciles = xx[[matlab_round(q * number_of_draws) for q in 0.1:0.1:0.9]]
    else
        post_deciles = fill(NaN, 9)
    end
    return (mean = post_mean, median = post_median, var = post_var, hpd_interval = hpd_interval,
            deciles = post_deciles)
end

"""
    mh_recursive_moments(m0, s0, data, offset)

MATLAB's recursive update of the mean and (biased) covariance (matlab/estimation/
recursive_moments.m, Dynare 7.2).
"""
function mh_recursive_moments(m0, s0, data, offset)
    m1 = copy(m0)
    s1 = copy(s0)
    for t in axes(data, 1)
        tt = t + offset
        x = data[t, :]
        m1 = m0 + (x - m0) / tt
        qq = m1 * m1'
        s1 = s0 + ((x * x' - qq - s0) + (tt - 1) * (m0 * m0' - qq')) / tt
        m0 = m1
        s0 = s1
    end
    return m1, s1, offset + size(data, 1)
end

"""
    mh_covariance_matrix(chains, options)

Posterior mean and covariance of the kept draws and the draw with the largest posterior kernel
(matlab/estimation/compute_mh_covariance_matrix.m, Dynare 7.2). As in MATLAB, the largest kernel
is searched over whole draw files, from the file holding the first kept draw: with one file per
chain (fewer than `MaxNumberOfBytes/(npar+2)/8` draws) that includes the dropped draws.
"""
function mh_covariance_matrix(chains::MHChains, options::MHOptions)
    replic, npar, nblck = size(chains.draws)
    first = mh_first_draw(replic, options.drop)
    max_nruns = mh_max_nruns(npar, options)
    first_file_start = (cld(first, max_nruns) - 1) * max_nruns + 1
    kernel_at_the_mode = -Inf
    mode = fill(NaN, npar)
    mu = zeros(npar)
    sigma = zeros(npar, npar)
    offset = 0
    for b in 1:nblck
        # draw files of chain b, from the one holding the first kept draw
        for start in first_file_start:max_nruns:replic
            stop = min(start + max_nruns - 1, replic)
            tmp, idx = findmax(view(chains.logpost, start:stop, b))
            if tmp > kernel_at_the_mode
                kernel_at_the_mode = tmp
                mode = chains.draws[start + idx - 1, :, b]
            end
            mu, sigma, offset = mh_recursive_moments(mu, sigma, chains.draws[max(start, first):stop, :, b], offset)
        end
    end
    return mu, sigma, mode, kernel_at_the_mode
end

"""
    mh_marginal_density(chains, options)

Log marginal data density by Geweke's modified harmonic mean estimator
(matlab/estimation/marginal_density.m, Dynare 7.2): the mean over the truncation probabilities
0.1, ..., 0.9, with the variance of the weighting density increased by 20% steps while the
estimates at 0.1 and 0.9 differ by more than `harmonic_mean_tolerance` (relative).
"""
function mh_marginal_density(chains::MHChains, options::MHOptions)
    replic, npar, nblck = size(chains.draws)
    first = mh_first_draw(replic, options.drop)
    todrop = floor(Int, options.drop * replic)
    MU, SIGMA, _, lpost_mode = mh_covariance_matrix(chains, options)
    # MATLAB's inv returns a matrix of Inf for a singular covariance (e.g. when every proposal was
    # rejected) and goes on: no draw then falls in the coverage sets and the estimate is Inf
    invSIGMA = try
        inv(SIGMA)
    catch e
        e isa SingularException || rethrow()
        @warn "marginal density: the covariance of MCMC draws is singular"
        fill(Inf, npar, npar)
    end
    F = cholesky(Symmetric(SIGMA, :U); check = false)
    logdetSIGMA = issuccess(F) ? 2 * sum(log.(diag(F.U))) : NaN
    issuccess(F) || @warn "marginal density: the covariance of MCMC draws is not positive definite. You may have too few MCMC draws."
    ps = collect(0.1:0.1:0.9)
    marginal = zeros(9, 2)
    increase = 1.0
    ndraws = (replic - todrop) * nblck
    while true
        for (linee, p) in enumerate(ps)
            critval = quantile(Chisq(npar), p)
            tmp = 0.0
            tmp_coverage = Float64[]
            for b in 1:nblck
                for i in first:replic
                    x = view(chains.draws, i, :, b) .- MU
                    deviation = dot(x, invSIGMA * x) / increase
                    if deviation <= critval
                        lftheta = -log(p) - (npar * log(2π) + (npar * log(increase) + logdetSIGMA) + deviation) / 2
                        tmp += exp(lftheta - chains.logpost[i, b] + lpost_mode)
                        push!(tmp_coverage, lftheta - chains.logpost[i, b] + lpost_mode)
                    end
                end
            end
            if isinf(tmp)
                norm_proba = maximum(tmp_coverage)
                tmp = sum(exp.(tmp_coverage .- norm_proba))
            else
                norm_proba = 0.0
            end
            marginal[linee, :] .= (p, lpost_mode - log(tmp / ndraws) - norm_proba)
        end
        if abs((marginal[9, 2] - marginal[1, 2]) / marginal[9, 2]) > options.harmonic_mean_tolerance ||
           any(isinf, marginal[:, 2])
            increase *= 1.2
            if increase > 20
                @warn "marginal density: There's probably a problem with the modified harmonic mean estimator."
                break
            end
        else
            break
        end
    end
    return mean(marginal[:, 2])
end

"""
    MHPosteriorStatistics

Posterior statistics of each parameter (in the order of the sampler's parameter vector) from the
kept draws, as `GetPosteriorParametersStatistics.m` computes them, and the log marginal data
density by the modified harmonic mean.
"""
struct MHPosteriorStatistics
    mean::Vector{Float64}
    median::Vector{Float64}
    var::Vector{Float64}
    hpd_lb::Vector{Float64}
    hpd_ub::Vector{Float64}
    deciles::Matrix{Float64}   # npar × 9
    log_marginal_density_mhm::Float64
    acceptance_ratio::Vector{Float64}
end

function mh_posterior_statistics(chains::MHChains, options::MHOptions)
    x, _ = mh_kept_draws(chains, options)
    npar = size(x, 2)
    m = [mh_posterior_moments(view(x, :, k), options.conf_sig) for k in 1:npar]
    mhm = mh_marginal_density(chains, options)
    replic = size(chains.draws, 1)
    return MHPosteriorStatistics(
        [s.mean for s in m], [s.median for s in m], [s.var for s in m],
        [s.hpd_interval[1] for s in m], [s.hpd_interval[2] for s in m],
        reduce(vcat, [transpose(s.deciles) for s in m]), mhm, chains.accepted ./ replic)
end

"""
    mcmc_jumping_covariance(invhess, ep, choice)

The proposal covariance of the MCMC (before scaling by `mh_jscale²`), from the `estimation`
option `mcmc_jumping_covariance` (matlab/utilities/estimation/set_mcmc_jumping_covariance.m,
Dynare 7.2): `"hessian"` (the default), the inverse Hessian at the mode `invhess`;
`"prior_variance"`, the prior variances on the diagonal (an error if one is infinite, as in
MATLAB); `"identity_matrix"`. A file name (MATLAB loads a matrix from a `.mat` file) raises an
error.
"""
function mcmc_jumping_covariance(invhess, ep::EstimatedParameters, choice::AbstractString)
    n = length(ep)
    if choice == "hessian"
        return invhess
    elseif choice == "prior_variance"
        p2 = std.(ep.prior)
        any(isinf, p2) &&
            error("estimation: Infinite prior variances detected. You cannot use the prior variances as the proposal density, if some variances are Inf.")
        return dynare_inverse_hessian(Matrix(Diagonal(1 ./ p2 .^ 2)))
    elseif choice == "identity_matrix"
        return Matrix{Float64}(I, n, n)
    else
        error("estimation: mcmc_jumping_covariance = $choice (a covariance matrix from a file) is not supported yet")
    end
end

# ---------------------------------------------------------------------------------------------
# The estimation command

"""
    mh_log_posterior(problem, context, start, iperm)

The log posterior kernel the sampler evaluates, `x -> problem(x[iperm])` (`x` in MATLAB's order,
`problem` a [`DSGELogPosteriorDensity`](@ref) on `context`), each evaluation computing the
steady state from the same starting point `start`, as MATLAB's: posterior_sampler.m (Dynare 7.2,
line 110) hands `oo_.steady_state`, taken when the sampler starts, to every evaluation of the
objective (posterior_sampler_iteration.m, lines 95 and 203), and dsge_likelihood starts the
steady-state computation from it. Without the reset, Dynare.jl would start from the previous
draw's steady state, so that where the steady state is computed numerically the value at a draw
would depend, in its last bits, on the draws before (and parallel chains on their own copies of
the context would not give the serial chains' draws).
"""
mh_log_posterior(problem, context, start, iperm) =
    x -> (reset_steady_state_start!(context, start); problem(x[iperm]))

"""
    posterior_sampler!(context, observations, varobs, mode, invhess; options = MHOptions(),
                       rng = MHDefaultRandom(), threaded = nothing)

The MCMC of MATLAB Dynare 7.2's `estimation` command after the posterior mode search: random-walk
Metropolis-Hastings from the posterior `mode` (in Dynare.jl's order of the estimated parameters),
with proposal covariance `jscale^2 * invhess`, rejecting proposals outside the prior bounds
(set_mcmc_prior_bounds.m; the bounds of `estimated_params` only apply to the mode search), then
the posterior statistics of the kept draws. Stores the posterior mean, median, standard
deviation and HPD interval in `context.work.estimated_parameters`, and the chains, the
statistics and the log marginal density in `context.results.model_results[1].estimation`.
Returns the chains as an `MCMCChains.Chains` (all draws, with the log posterior kernel as `:lp`).

Each chain draws from its own random stream, seeded from `rng` after the initial points, so the
draws are the same with or without `threaded`. By default (`threaded = nothing`), the chains run
in parallel when Julia runs with several threads (`julia --threads=auto`, or the
`JULIA_NUM_THREADS` environment variable), each on its own copy of `context`, with BLAS on one
thread meanwhile; with a single thread, a message says how to start Julia with more.
`threaded = false` runs them one after the other. A replay source (`MHReplayRandom`) runs the
chains one after the other on a single stream, as MATLAB does without its parallel pool.
"""
function posterior_sampler!(context::Context, observations, varobs, mode, invhess;
                            options::MHOptions = MHOptions(), rng::MHRandomSource = MHDefaultRandom(),
                            threaded::Union{Nothing, Bool} = nothing)
    ep = context.work.estimated_parameters
    results = context.results.model_results[1].estimation
    problem = DSGELogPosteriorDensity(context, observations, varobs)
    perm = matlab_parameter_order(ep)
    iperm = invperm(perm)
    # the steady state when the sampler starts: every evaluation starts from it (MATLAB's
    # oo_.steady_state, see mh_log_posterior)
    start = mode_search_steady_state_start(context)
    logpost = mh_log_posterior(problem, context, start, iperm)
    lb = ep.prior_lower_bound[perm]
    ub = ep.prior_upper_bound[perm]
    any(mode .< ep.prior_lower_bound .|| mode .> ep.prior_upper_bound) &&
        error("MCMC: mode value(s) of $(join(get_parameter_names(ep)[(mode .< ep.prior_lower_bound) .|| (mode .> ep.prior_upper_bound)], ", ")) are outside the prior bounds")
    # Each chain draws from its own random stream, seeded from `rng` after the initial points (as
    # MATLAB gives each chain its own seed): the draws don't depend on the number of threads. With
    # several Julia threads, the chains run in parallel (as MATLAB's on its parallel pool), each on
    # its own copy of the context, which the posterior writes into.
    chain_rngs = nothing
    chain_logposts = nothing
    if threaded === nothing
        threaded = Threads.nthreads() > 1
        if !threaded && rng isa MHDefaultRandom && options.nblck > 1
            @info "MCMC: Julia runs on a single thread, so the $(options.nblck) chains run one after " *
                  "the other. Start Julia with several threads (julia --threads=auto, or set " *
                  "JULIA_NUM_THREADS) to run them in parallel."
        end
    end
    threaded = threaded && rng isa MHDefaultRandom && options.nblck > 1
    if rng isa MHDefaultRandom && options.nblck > 1
        chain_rngs = () -> MHDefaultRandom(Xoshiro(rand(rng.rng, UInt64)))
        if threaded
            chain_logposts = map(1:options.nblck) do _
                c = deepcopy(context)
                mh_log_posterior(DSGELogPosteriorDensity(c, observations, varobs), c, start, iperm)
            end
        end
    end
    old_blas_threads = BLAS.get_num_threads()
    threaded && BLAS.set_num_threads(1)
    chains_m = try
        rwmh_sampler(logpost, collect(Float64, mode)[perm], Matrix(invhess)[perm, perm], lb, ub;
                     options = options, rng = rng, chain_logposts = chain_logposts,
                     chain_rngs = chain_rngs, threaded = threaded)
    finally
        threaded && BLAS.set_num_threads(old_blas_threads)
    end
    stats_m = mh_posterior_statistics(chains_m, options)
    # back to Dynare.jl's order
    chains = MHChains(chains_m.draws[:, iperm, :], chains_m.logpost, chains_m.initial[:, iperm],
                      chains_m.initial_logpost, chains_m.accepted, chains_m.jscale)
    stats = MHPosteriorStatistics(stats_m.mean[iperm], stats_m.median[iperm], stats_m.var[iperm],
                                  stats_m.hpd_lb[iperm], stats_m.hpd_ub[iperm], stats_m.deciles[iperm, :],
                                  stats_m.log_marginal_density_mhm, stats_m.acceptance_ratio)
    for (field, value) in ((ep.posterior_mean, stats.mean), (ep.posterior_median, stats.median),
                           (ep.posterior_sd, sqrt.(stats.var)), (ep.posterior_hpdi_lb, stats.hpd_lb),
                           (ep.posterior_hpdi_ub, stats.hpd_ub))
        resize!(field, length(value))
        field .= value
    end
    results.mh_chains = chains
    results.mh_statistics = stats
    results.marginal_density["ModifiedHarmonicMean"] = stats.log_marginal_density_mhm
    names = vcat(Symbol.(get_parameter_names(ep)), :lp)
    data = cat([hcat(chains.draws[:, :, b], chains.logpost[:, b]) for b in 1:size(chains.draws, 3)]...; dims = 3)
    return Chains(data, names, Dict(:internals => [:lp]))
end

function display_mh_results(context::Context, options::MHOptions)
    ep = context.work.estimated_parameters
    stats = context.results.model_results[1].estimation.mh_statistics
    for (b, a) in enumerate(stats.acceptance_ratio)
        println("Acceptance ratio chain $b: $(round(a, digits = 4))")
    end
    println()
    println("ESTIMATION RESULTS")
    println()
    @printf("Log data density (Modified Harmonic Mean) is %f.\n", stats.log_marginal_density_mhm)
    names = get_parameter_names(ep)
    table = Matrix{Any}(undef, length(names) + 1, 5)
    table[1, :] .= ["Parameter", "Prior mean", "Post. mean",
                    "$(round(Int, 100 * options.conf_sig))% HPD interval", "Prior stdev"]
    for (i, n) in enumerate(names)
        prior = ep.prior[i]
        table[i+1, :] .= [n, mean(prior), stats.mean[i], ClosedInterval(stats.hpd_lb[i], stats.hpd_ub[i]), std(prior)]
    end
    dynare_table(table, "Posterior statistics")
end
