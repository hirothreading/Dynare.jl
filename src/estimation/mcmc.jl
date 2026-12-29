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
draws (as in MATLAB). With `load_mh_file`, the draws of every session, one after the other, and
`initial` the point the last session started from. `accepted[b]` counts the accepted proposals of
chain `b` in the last session, of `session_replic` draws (MATLAB's acceptance ratio is of the last
session).
"""
struct MHChains
    draws::Array{Float64,3}
    logpost::Matrix{Float64}
    initial::Matrix{Float64}          # nblck × npar
    initial_logpost::Vector{Float64}
    accepted::Vector{Int}
    jscale::Float64
    session_replic::Int
end
MHChains(draws, logpost, initial, initial_logpost, accepted, jscale) =
    MHChains(draws, logpost, initial, initial_logpost, accepted, jscale, size(draws, 1))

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
    mh_sample_chain!(draws, logpo2, logpost, x0, lp0, P, lb, ub, rng; trace = nothing, student_df = 0)

Runs one random-walk Metropolis-Hastings chain from `x0` (log posterior kernel `lp0`), filling
`draws` (replic × npar) and `logpo2` (matlab/estimation/posterior_sampler_core.m and
posterior_sampler_iteration.m, Dynare 7.2). `P` is the transpose of the proposal's upper Cholesky
factor: the proposal is `last_draw + P * z` with `z` standard normal (MATLAB: `last_draw + z' *
chol`), or, with `student_df > 0`, `last_draw + P * z * sqrt(student_df / sum(abs2, w))`, `w` having `student_df` standard
normals (matlab/distributions/rand_multivariate_student.m). A proposal outside the bounds (strict inequalities) or whose log posterior kernel isn't
finite is rejected without drawing the uniform of the acceptance test, as in MATLAB. Errors in the
log posterior give `-Inf`, except `OccbinUnsupportedError`. If `trace` is a vector, the log
posterior kernel of each proposal and the uniform of its acceptance test (`NaN` if none is drawn)
are pushed to it. `after_draw(i, accepted)`, if given, is called after draw `i` is stored
(`accepted`: the accepted proposals so far). Returns the number of accepted proposals.
"""
function mh_sample_chain!(draws, logpo2, logpost, x0, lp0, P, lb, ub, rng::MHRandomSource; trace = nothing,
                          after_draw = nothing, student_df::Int = 0)
    npar = length(x0)
    z = zeros(npar)
    w = zeros(student_df)
    par = zeros(npar)
    last_draw = collect(Float64, x0)
    last_posterior = lp0
    accepted = 0
    for i in axes(draws, 1)
        mh_randn!(rng, z)
        mul!(par, P, z)
        if student_df > 0
            mh_randn!(rng, w)
            par .*= sqrt(student_df / sum(abs2, w))
        end
        par .+= last_draw
        lp = -Inf
        if all(par .> lb) && all(par .< ub)
            lp = try
                logpost(par)
            catch e
                e isa Union{OccbinUnsupportedError, ModelFunctionsError} && rethrow()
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
        after_draw === nothing || after_draw(i, accepted)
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
        with_model_functions_frozen() do
            tasks = [Threads.@spawn(run_chain(b)) for b in 1:nblck]
            for b in 1:nblck
                accepted[b] = try
                    fetch(tasks[b])
                catch e
                    e isa TaskFailedException ? throw(e.task.exception) : rethrow()
                end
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
    rwmh_sampler(logpost, mode, invhess, lb, ub; proposal_bounds = (lb, ub),
                 options = MHOptions(), rng = MHDefaultRandom(),
                 chain_logposts = nothing, chain_rngs = nothing, threaded = false, trace = nothing)

The random-walk Metropolis-Hastings sampler of MATLAB Dynare 7.2's `estimation` command, on a
log posterior kernel `logpost` of a parameter vector. The proposal covariance is
`jscale^2 * invhess` (MATLAB: Cholesky factor `chol(invhess) * diag(jscale)`), `lb` and `ub` are
the prior bounds, `proposal_bounds` those outside which proposals are rejected (MATLAB's differ, see
[`mh_setup`](@ref)). The initial points are drawn with `logpost` and `rng`; the chains then use
`chain_logposts[b]` and `chain_rngs[b]` if given (else `logpost` and `rng`; `chain_rngs` may also
be a function returning a new random source, called for each chain after the initial points), on
separate tasks if `threaded` (see [`mh_sample`](@ref)). Returns an [`MHChains`](@ref). `trace`: see
[`mh_sample_chain!`](@ref).
"""
function rwmh_sampler(logpost, mode, invhess, lb, ub; proposal_bounds = (lb, ub), options::MHOptions = MHOptions(),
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
    draws, logpo2, accepted = mh_sample(logposts, ix2, ilogpo2, d * jscale, proposal_bounds..., options.replic, rngs;
                                        threaded = threaded, trace = trace)
    return MHChains(draws, logpo2, ix2, ilogpo2, accepted, jscale)
end

# ---------------------------------------------------------------------------------------------
# mh_tune_jscale: the scale of the proposal tuned to a target acceptance rate

"""
    MHTuneOptions(; target = 0.33, guess = NaN, maxiter = 200000, rho = 0.7, stepsize = 1000,
                  c1 = 0.02, c2 = 0.05, c3 = 4)

Options of the tuning of the proposal's scale (`estimation` options `mh_tune_jscale = target` and
`mh_tune_guess = guess`; the others are MATLAB's `options_.mh_tune_jscale` fields, which the `.mod`
file can't set), with MATLAB Dynare 7.2's defaults (matlab/default_option_values.m). `guess = NaN`
means `2.38/sqrt(npar)`.
"""
Base.@kwdef struct MHTuneOptions
    target::Float64 = 0.33
    guess::Float64 = NaN
    maxiter::Int = 200000
    rho::Float64 = 0.7
    stepsize::Int = 1000
    c1::Float64 = 0.02
    c2::Float64 = 0.05
    c3::Int = 4
end

"""
    calibrate_mh_scale_parameter(logpost, invhess, x0, lb, ub, options, rng; trace = nothing,
                                 steps = nothing) -> scale

The scale of the random-walk proposal tuned to the acceptance rate `options.target` (ported from
matlab/estimation/calibrate_mh_scale_parameter.m, Dynare 7.2; called by
matlab/utilities/estimation/tune_mcmc_mh_jscale_wrapper.m for the `mh_tune_jscale` option). A
random-walk Metropolis-Hastings chain from `x0` with proposal `x + scale * chol(invhess)' * z`
(bounds strict, as the sampler); every `stepsize` draws the scale is multiplied by a correction
from the acceptance rate of the last `stepsize` draws (`r1`): `c = r1/target`, the correction is
`c` if `|c - 1| <= 0.05` and `correction^rho * c^(1 - rho)` otherwise; the scale is divided by 10
if no draw was accepted. The search stops after `maxiter` draws, or when for more than `c3`
updates in a row the overall acceptance rate is within `c2` of the target and `r1` within `c1`.
As in MATLAB, a step without any accepted draw sets the correction to 0, which then stays 0 in
every later step with `|c - 1| > 0.05`, so that the scale becomes 0. The normals and uniforms come
from `rng` (MATLAB's `rand` is drawn only for a proposal with a finite posterior). If given,
`trace` gets `(log posterior, uniform)` of each proposal and `steps` `(draw, scale, correction, r1,
r2)` of each update.
"""
function calibrate_mh_scale_parameter(logpost, invhess, x0, lb, ub, options::MHTuneOptions,
                                      rng::MHRandomSource; trace = nothing, steps = nothing)
    n = length(x0)
    F = cholesky(Symmetric(Matrix{Float64}(invhess), :U); check = false)
    issuccess(F) || error("The covariance matrix has to be a symmetric positive definite matrix!")
    dd = Matrix(F.U)
    scale = isnan(options.guess) ? 2.38 / sqrt(n) : options.guess
    params = collect(Float64, x0)
    logpo1 = logpost(params)
    j = 1
    jj = 1
    isux = 0
    jsux = 0
    i = 0
    correction = 1.0
    z = zeros(n)
    proposal = zeros(n)
    while j <= options.maxiter
        mh_randn!(rng, z)
        # MATLAB: Parameters + randn(1,n) * (Scale*dd)
        mul!(proposal, transpose(scale * dd), z)
        proposal .+= params
        logpo0 = -Inf
        if all(proposal .> lb) && all(proposal .< ub)
            logpo0 = try
                logpost(proposal)
            catch e
                e isa Union{OccbinUnsupportedError, ModelFunctionsError} && rethrow()
                -Inf
            end
        end
        u = logpo0 > -Inf ? mh_rand(rng) : NaN
        trace === nothing || push!(trace, (logpo0, u))
        if logpo0 > -Inf && log(u) < logpo0 - logpo1
            params .= proposal
            logpo1 = logpo0
            isux += 1
            jsux += 1
        end
        if j % options.stepsize == 0
            r1 = jsux / jj     # acceptance rate of the last stepsize draws
            r2 = isux / j      # overall acceptance rate
            c = r1 / options.target
            correction = abs(c - 1) > 0.05 ? correction^options.rho * c^(1 - options.rho) : c
            scale = c > 0 ? scale * correction : scale / 10
            steps === nothing || push!(steps, (j, scale, correction, r1, r2))
            jsux = 0
            jj = 0
            i = (abs(r2 - options.target) < options.c2 && abs(r1 - options.target) < options.c1) ? i + 1 : 0
            i > options.c3 && break
        end
        j += 1
        jj += 1
    end
    return scale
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
        # MATLAB's min leaves NaN out (posterior IRFs at order > 1 without pruning can have some)
        all(isnan, kk) || replace!(kk, NaN => Inf)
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
        # Julia 1.10 raises a LAPACKException for a singular triangular matrix (a zero covariance is
        # one); later versions a SingularException or no exception
        e isa Union{SingularException, LinearAlgebra.LAPACKException} || rethrow()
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
    return MHPosteriorStatistics(
        [s.mean for s in m], [s.median for s in m], [s.var for s in m],
        [s.hpd_interval[1] for s in m], [s.hpd_interval[2] for s in m],
        reduce(vcat, [transpose(s.deciles) for s in m]), mhm, chains.accepted ./ chains.session_replic)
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
        p2 = declared_prior_stds(ep)
        any(isinf, p2) &&
            error("estimation: Infinite prior variances detected. You cannot use the prior variances as the proposal density, if some variances are Inf.")
        return dynare_inverse_hessian(Matrix(Diagonal(1 ./ p2 .^ 2)))
    elseif choice == "identity_matrix"
        return Matrix{Float64}(I, n, n)
    else
        error("estimation: mcmc_jumping_covariance = $choice (a covariance matrix from a file) is not supported yet")
    end
end

include("mh_files.jl")
include("slice_sampler.jl")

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
    mh_setup(context, observations, varobs)

The log posterior kernel the sampler evaluates, in MATLAB's order of the parameters (see
[`mh_log_posterior`](@ref)), with the permutation to MATLAB's order, the steady state the
evaluations start from and the bounds (MATLAB's order): `lb`, `ub`, those of the priors
([`mcmc_prior_bounds`](@ref), `mh_bounds` in MATLAB's posterior_sampler_initialization.m), for the initial points and
`mh_tune_jscale`; and `proposal_bounds`, those of the mode search ([`mode_search_bounds`](@ref)), outside which
proposals are rejected. posterior_sampler_iteration.m (Dynare 7.2) reads `sampler_options.bounds`, which
dynare_estimation_init.m (line 576, check_posterior_sampler_options.m) sets before set_mcmc_prior_bounds.m
replaces the bounds, and which stay: the bounds of `estimated_params` thus restrict the MCMC too, although
the manual and a comment of dynare_estimation_1.m say that they don't.
"""
function mh_setup(context::Context, observations, varobs)
    ep = context.work.estimated_parameters
    problem = DSGELogPosteriorDensity(context, observations, varobs)
    perm = matlab_parameter_order(ep)
    iperm = invperm(perm)
    # the steady state when the sampler starts: every evaluation starts from it (MATLAB's
    # oo_.steady_state, see mh_log_posterior)
    start = mode_search_steady_state_start(context)
    logpost = mh_log_posterior(problem, context, start, iperm)
    lb, ub = mcmc_prior_bounds(context)
    search_lb, search_ub = mode_search_bounds(context)
    return (logpost = logpost, perm = perm, iperm = iperm, start = start, lb = lb[perm], ub = ub[perm],
            proposal_bounds = (search_lb[perm], search_ub[perm]))
end

"""
    tune_mh_jscale(context, observations, varobs, mode, invhess; options = MHTuneOptions(),
                   rng = MHDefaultRandom(), display = true) -> jscale

The `mh_tune_jscale` option (matlab/utilities/estimation/tune_mcmc_mh_jscale_wrapper.m, Dynare
7.2): [`calibrate_mh_scale_parameter`](@ref) from the posterior `mode` with the proposal covariance
`invhess` (Dynare.jl's order of the parameters), within the prior bounds, on the log posterior
kernel of the sampler.
"""
function tune_mh_jscale(context::Context, observations, varobs, mode, invhess; options::MHTuneOptions = MHTuneOptions(),
                        rng::MHRandomSource = MHDefaultRandom(), display::Bool = true)
    s = mh_setup(context, observations, varobs)
    options.maxiter < options.stepsize &&
        @warn "You specified mh_tune_jscale, but the maximum number of iterations is smaller than the step size. No update will take place."
    jscale = calibrate_mh_scale_parameter(s.logpost, Matrix(invhess)[s.perm, s.perm], collect(Float64, mode)[s.perm],
                                          s.lb, s.ub, options, rng)
    display && println("mh_jscale has been set equal to $(@sprintf("%.5g", jscale))")
    return jscale
end

"""
    posterior_sampler!(context, observations, varobs, mode, invhess; options = MHOptions(),
                       rng = MHDefaultRandom(), threaded = nothing, storage = nothing,
                       load = false, recover = false, interrupt = nothing, display = true,
                       sampler = current_posterior_sampler(context), previous = nothing, statistics = true)

The MCMC of MATLAB Dynare 7.2's `estimation` command after the posterior mode search: random-walk
Metropolis-Hastings from the posterior `mode` (in Dynare.jl's order of the estimated parameters),
with proposal covariance `jscale^2 * invhess`, rejecting proposals outside the bounds of the mode
search (the priors', cut by those of `estimated_params`: see [`mh_setup`](@ref)), then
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

With `storage` (an [`MHStorage`](@ref): the `<model>/metropolis` folder) the run is saved there
(Dynare.jl's files, see `mh_files.jl`), and `load = true` (the `load_mh_file` option) continues
the chains of the previous run with `options.replic` more draws each (0: the previous draws only),
`recover = true` (`mh_recover`) completes a run that was interrupted ([`mh_load_state`](@ref));
`mode` and `invhess` are then not used. `interrupt(b, i)`, for tests, is called after draw `i` of
chain `b` is stored; if it returns `true` the run stops with an error (as a crash would).

`sampler`: the options of the sampler. With [`SliceOptions`](@ref) the slice sampler (slice_sampler.jl) runs in the
place of the random-walk Metropolis-Hastings: `mode` and `invhess` are then the point and the covariance that
[`slice_start`](@ref) or the mode search gives. Several chains start from draws of the prior, unless
`slice_initialize_with_mode` or `mode_files`. The random stream of each chain is MATLAB's (`set_dynare_seed`, seed 0 by default),
whatever `rng`, which gives the initial points and the draws from priors that aren't uniform.

`previous` (a [`PreviousMCMC`](@ref), `mh_initialize_from_previous_mcmc`): a new run whose chains, as many as the previous one's, start from the
last points of that MCMC ([`mh_previous_initial_values`](@ref)) and, with Dynare.jl's files, go on with its random streams.
`statistics = false` (`mh_posterior_mode_estimation`): only the chains are stored.
"""
function posterior_sampler!(context::Context, observations, varobs, mode, invhess;
                            options::MHOptions = MHOptions(), rng::MHRandomSource = MHDefaultRandom(),
                            threaded::Union{Nothing, Bool} = nothing, storage::Union{Nothing, MHStorage} = nothing,
                            load::Bool = false, recover::Bool = false, interrupt = nothing, display::Bool = true,
                            sampler::Union{SliceOptions, RWMHOptions} = current_posterior_sampler(context),
                            previous::Union{Nothing, PreviousMCMC} = nothing, statistics::Bool = true)
    slice = sampler isa SliceOptions
    ep = context.work.estimated_parameters
    results = context.results.model_results[1].estimation
    npar = length(ep)
    s = mh_setup(context, observations, varobs)
    perm, iperm, lb, ub = s.perm, s.iperm, s.lb, s.ub
    prior_draw = slice ? slice_prior_draw(context, perm) : nothing
    covariance = nothing     # the covariance matrix of the rotated slice sampler
    if load || recover
        storage === nothing && error("posterior_sampler!: load_mh_file and mh_recover need the MCMC files (storage)")
        state = mh_load_state(storage, npar, options.replic, options.nblck; recover = recover, display = display, slice = slice)
        nblck = state.record.nblck
        previous = sum(state.record.sessions) - (recover || options.replic > 0 ? state.record.sessions[end] : 0)
        if sampler.use_mh_covariance_matrix && previous > 0
            covariance = mh_previous_covariance(state.draws, mh_first_kept_draw(storage, previous, options.drop), previous)
            if !slice && load
                # posterior_sampler_initialization.m: the proposal is the previous draws' covariance with the current scale
                F = cholesky(Symmetric(covariance, :U); check = false)
                issuccess(F) || error("MCMC: the covariance of the previous draws (use_mh_covariance_matrix) is not positive definite")
                state.record.proposal_chol = Matrix(F.U)
                state.record.jscale = mh_jscale(options, npar)
            end
        elseif slice
            covariance = Matrix{Float64}(invhess)[perm, perm]
        end
        !slice && isempty(state.record.proposal_chol) && options.replic > 0 &&
            error("MCMC: the previous run (slice sampler) has no proposal density; use the option use_mh_covariance_matrix of posterior_sampler_options")
    else
        outside = (mode[perm] .< lb) .| (mode[perm] .> ub)
        any(outside) && error("MCMC: mode value(s) of $(join(get_parameter_names(ep)[perm][outside], ", ")) are outside the prior bounds")
        nblck = previous === nothing ? options.nblck : size(previous.last, 1)
        if nblck != options.nblck && display
            println("The specified number of blocks doesn't match with the previous number of blocks!")
            println("You declared $(options.nblck) blocks, but the previous number of blocks was $nblck.")
            println("I will run the Metropolis-Hastings with $nblck blocks.")
        end
        jscale = mh_jscale(options, npar)
        covariance = !slice ? invhess : isempty(invhess) ? nothing : slice_covariance(sampler, Matrix{Float64}(invhess)[perm, perm])
    end
    if load || recover
        # done
    elseif covariance === nothing
        # the slice sampler from the prior (posterior_sampler_initialization.m)
        previous === nothing || error("estimation: mh_initialize_from_previous_mcmc with the slice sampler from the prior is not supported yet")
        d = zeros(0, 0)
        if nblck == 1
            ix2 = Matrix(transpose(collect(Float64, mode)[perm]))
            ilogpo2 = [s.logpost(ix2[1, :])]
        else
            source = rng isa MHDefaultRandom ? SliceRandom(slice_twister(slice_seed(context)), Xoshiro(rand(rng.rng, UInt64))) : rng
            ix2, ilogpo2 = slice_initial_values(s.logpost, prior_draw, lb, ub, nblck, source)
        end
    else
        all(isfinite, invhess) || error("MCMC: the proposal covariance (inverse Hessian at the mode) has non-finite entries")
        F = cholesky(Symmetric(Matrix{Float64}(invhess)[perm, perm], :U); check = false)
        issuccess(F) || error("MCMC: the proposal covariance (inverse Hessian at the mode) is not positive definite")
        d = Matrix(F.U)
        x0 = collect(Float64, mode)[perm]
        ix2, ilogpo2 = previous === nothing ? mh_initial_values(s.logpost, x0, d, jscale, lb, ub, options, rng) :
                       mh_previous_initial_values(s.logpost, previous, estimated_matlab_names(ep)[perm], x0, d, jscale, lb, ub, options, rng)
    end
    if !(load || recover)
        record = MHRecord(npar, nblck, [options.replic], d, jscale, copy(ix2), copy(ilogpo2), Any[], zeros(Int, nblck), false)
        state = MHState([zeros(0, npar) for _ in 1:nblck], [Float64[] for _ in 1:nblck], ix2, ilogpo2,
                        previous === nothing || slice || !(rng isa MHDefaultRandom) ? Any[nothing for _ in 1:nblck] :
                        Any[r === nothing ? nothing : mh_copy_rng(r) for r in previous.rngs],
                        zeros(Int, nblck), fill(options.replic, nblck), options.replic, record)
    end
    # Each chain draws from its own random stream, seeded from `rng` after the initial points (as
    # MATLAB gives each chain its own seed): the draws don't depend on the number of threads. With
    # several Julia threads, the chains run in parallel (as MATLAB's on its parallel pool), each on
    # its own copy of the context, which the posterior writes into. A chain continued from
    # Dynare.jl's files goes on with its own stream.
    nrun = count(>(0), state.remaining)
    if threaded === nothing
        threaded = Threads.nthreads() > 1
        if !threaded && rng isa MHDefaultRandom && nrun > 1
            @info "MCMC: Julia runs on a single thread, so the $nrun chains run one after " *
                  "the other. Start Julia with several threads (julia --threads=auto, or set " *
                  "JULIA_NUM_THREADS) to run them in parallel."
        end
    end
    threaded = threaded && rng isa MHDefaultRandom && nrun > 1
    rngs = Vector{Any}(undef, nblck)
    for b in 1:nblck
        if slice && state.rngs[b] === nothing && rng isa MHDefaultRandom
            # MATLAB's stream
            seed = slice_chain_seeds(slice_seed(context), nblck)[b]
            rngs[b] = SliceRandom(slice_twister(seed), Xoshiro(rand(rng.rng, UInt64)))
            continue
        end
        rngs[b] = state.rngs[b] !== nothing ? state.rngs[b] :
                  (rng isa MHDefaultRandom && nblck > 1) ? MHDefaultRandom(Xoshiro(rand(rng.rng, UInt64))) : rng
        slice && (rngs[b] = slice_random(rngs[b]))
    end
    # each chain's random stream at the start of the session (for mh_recover)
    recover || (state.record.start_rngs = Any[mh_copy_rng(r) for r in rngs])
    if !(load || recover)
        storage === nothing || mh_new_files!(storage, state.record; slice = slice, names = estimated_matlab_names(ep)[perm])
    elseif storage !== nothing && load && !recover && options.replic > 0
        mh_save(mh_history_file(storage), slice ? SliceHistory(state.record, fill(NaN, nblck)) : state.record)    # the new session
        mh_save(mh_names_file(storage), estimated_matlab_names(ep)[perm])
    end
    setup = nothing
    if slice
        modes = isempty(sampler.mode_files) ? Vector{Float64}[] :
                read_mode_files(sampler.mode_files, model_folder(context), npar)
        setup = SliceSetup(sampler, s.proposal_bounds..., [matlab_parameter_name(n) for n in get_parameter_names(ep)[perm]], prior_draw;
                           modes = modes, covariance = covariance)
    end
    logposts = fill(s.logpost, nblck)
    if threaded
        # the copies share the context's model functions: load them now, outside the parallel chains
        ensure_model_functions!(context)
        logposts = map(1:nblck) do _
            c = deepcopy(context)
            mh_log_posterior(DSGELogPosteriorDensity(c, observations, varobs), c, s.start, iperm)
        end
    end
    old_blas_threads = BLAS.get_num_threads()
    threaded && BLAS.set_num_threads(1)
    evaluations = zeros(Int, nblck)
    chains_m = try
        mh_run_chains(state, logposts, rngs, s.proposal_bounds...; threaded = threaded, storage = storage, interrupt = interrupt,
                      student_df = slice ? 0 : sampler.student_degrees_of_freedom, refresh = sampler.save_tmp_file ? (slice ? 1 : 20) : 0,
                      slice = setup, evaluations = evaluations)
    finally
        threaded && BLAS.set_num_threads(old_blas_threads)
    end
    if storage !== nothing && (any(>(0), state.remaining) || recover)
        state.record.accepted = copy(chains_m.accepted)
        state.record.completed = true
        mh_save(mh_history_file(storage),
                slice ? SliceHistory(state.record, evaluations ./ state.session_replic) : state.record)
    end
    # CutSample.m: record.KeepedDraws
    storage === nothing || mh_save(mh_kept_file(storage), mh_first_draw(size(chains_m.draws, 1), options.drop))
    if slice
        new_draws = any(>(0), state.remaining)
        new_draws && (context.workspaces[:slice_function_evaluations] = evaluations ./ state.session_replic)
        store_slice_mode!(context, chains_m, options, iperm; new_draws = new_draws, alone = !sampler.slice_initialize_with_mode)
    end
    return store_mh_results!(context, chains_m, options, iperm; statistics = statistics)
end

"""
    mh_run_chains(state, logposts, rngs, lb, ub; threaded = false, storage = nothing,
                  interrupt = nothing, trace = nothing, student_df = 0, refresh = 0, slice = nothing,
                  evaluations = zeros(Int, nblck)) -> MHChains

Runs the draws left in each chain of `state` (an [`MHState`](@ref)) with log posterior
`logposts[b]` and random numbers from `rngs[b]` (see [`mh_sample`](@ref) for `threaded`), with
the proposal of `state.record`, and returns all the draws (MATLAB's order of the parameters). With
`storage`, each chain's file is saved every [`MH_CHECKPOINT`](@ref) draws (or as `refresh` says: [`mh_save_due`](@ref)) and at
the end. With `slice` (a [`SliceSetup`](@ref)), the chains are those of the slice sampler ([`slice_sample_chain!`](@ref)), and the
evaluations of each in the session are put in `evaluations`. `student_df`: see [`mh_sample_chain!`](@ref).
"""
function mh_run_chains(state::MHState, logposts, rngs, lb, ub; threaded::Bool = false,
                       storage::Union{Nothing, MHStorage} = nothing, interrupt = nothing, trace = nothing,
                       student_df::Int = 0, refresh::Int = 0, slice::Union{Nothing, SliceSetup} = nothing,
                       evaluations::Vector{Int} = zeros(Int, state.record.nblck))
    record = state.record
    nblck = record.nblck
    npar = record.npar
    P = slice === nothing ? Matrix(transpose(record.proposal_chol * record.jscale)) : zeros(0, 0)
    new_draws = [Matrix{Float64}(undef, state.remaining[b], npar) for b in 1:nblck]
    new_lp = [Vector{Float64}(undef, state.remaining[b]) for b in 1:nblck]
    function run_chain(b)
        n = state.remaining[b]
        if n == 0
            if slice !== nothing && storage !== nothing && isfile(mh_chain_file(storage, b))
                file = deserialize(mh_chain_file(storage, b))
                file isa SliceChainFile && (evaluations[b] = file.evaluations)
            end
            return state.accepted[b]
        end
        rng = rngs[b]
        last_save = 0
        chain = before = nothing
        if slice !== nothing
            chain = SliceChain(slice)
            before = 0
            if state.accepted[b] > 0 && storage !== nothing
                # mh_recover: the chain goes on within its session
                file = deserialize(mh_chain_file(storage, b))::SliceChainFile
                before = file.evaluations
                chain.try_prior_draws = file.try_prior_draws
            end
        end
        # acc: the accepted proposals so far, or the evaluations of the slice sampler, which accepts every draw
        after = (i, acc) -> begin
            if storage !== nothing && (i == n || mh_save_due(i, last_save, size(state.draws[b], 1), refresh))
                last_save = i
                file = MHChainFile(vcat(state.draws[b], new_draws[b][1:i, :]), vcat(state.logpost[b], new_lp[b][1:i]),
                                   state.accepted[b] + (slice === nothing ? acc : i), mh_copy_rng(rng))
                mh_save(mh_chain_file(storage, b),
                        slice === nothing ? file : SliceChainFile(file, before + acc, chain.try_prior_draws))
                if slice !== nothing && slice.options.save_iter_info_file
                    mh_save(joinpath(storage.dir, "slice_iter_info_$b.jls"),
                            (mytxt = chain.messages, neval = chain.evaluations, it = chain.it, theta = chain.theta, fxsim = chain.logpost))
                end
            end
            (interrupt !== nothing && interrupt(b, i)) && error("MCMC: chain $b interrupted after draw $i")
            return nothing
        end
        if slice !== nothing
            evaluations[b] = before + slice_sample_chain!(new_draws[b], new_lp[b], logposts[b], state.x[b, :], slice, rng;
                                                          chain = chain, after_draw = after)
            return state.accepted[b] + n
        end
        acc = mh_sample_chain!(new_draws[b], new_lp[b], logposts[b], state.x[b, :], state.lp[b], P, lb, ub, rng;
                               trace = trace, after_draw = after, student_df = student_df)
        return state.accepted[b] + acc
    end
    accepted = zeros(Int, nblck)
    if threaded
        (trace === nothing && allunique(logposts) && allunique(rngs)) ||
            error("mh_run_chains: threaded chains need their own log posterior and random numbers, and no trace")
        with_model_functions_frozen() do
            tasks = [Threads.@spawn(run_chain(b)) for b in 1:nblck]
            for b in 1:nblck
                accepted[b] = try
                    fetch(tasks[b])
                catch e
                    e isa TaskFailedException ? throw(e.task.exception) : rethrow()
                end
            end
        end
    else
        for b in 1:nblck
            accepted[b] = run_chain(b)
        end
    end
    total = size(state.draws[1], 1) + state.remaining[1]
    draws = Array{Float64}(undef, total, npar, nblck)
    logpost = Matrix{Float64}(undef, total, nblck)
    for b in 1:nblck
        size(state.draws[b], 1) + state.remaining[b] == total || error("MCMC: the chains have different lengths")
        draws[:, :, b] = vcat(state.draws[b], new_draws[b])
        logpost[:, b] = vcat(state.logpost[b], new_lp[b])
    end
    return MHChains(draws, logpost, record.initial, record.initial_logpost, accepted, record.jscale, state.session_replic)
end

"""
    store_mh_results!(context, chains_m, options, iperm; statistics = true)

The posterior statistics of the chains `chains_m` (MATLAB's order of the parameters; `iperm` back
to Dynare.jl's), stored as [`posterior_sampler!`](@ref) describes (`statistics = false`: the chains only). Returns the chains as an
`MCMCChains.Chains`.
"""
function store_mh_results!(context::Context, chains_m::MHChains, options::MHOptions, iperm; statistics::Bool = true)
    ep = context.work.estimated_parameters
    results = context.results.model_results[1].estimation
    # back to Dynare.jl's order
    chains = MHChains(chains_m.draws[:, iperm, :], chains_m.logpost, chains_m.initial[:, iperm],
                      chains_m.initial_logpost, chains_m.accepted, chains_m.jscale, chains_m.session_replic)
    results.mh_chains = chains
    if statistics
        stats_m = mh_posterior_statistics(chains_m, options)
        stats = MHPosteriorStatistics(stats_m.mean[iperm], stats_m.median[iperm], stats_m.var[iperm],
                                      stats_m.hpd_lb[iperm], stats_m.hpd_ub[iperm], stats_m.deciles[iperm, :],
                                      stats_m.log_marginal_density_mhm, stats_m.acceptance_ratio)
        store_mh_parameter_statistics!(ep, stats)
        results.mh_statistics = stats
        results.marginal_density["ModifiedHarmonicMean"] = stats.log_marginal_density_mhm
    else
        results.mh_statistics = nothing
        delete!(results.marginal_density, "ModifiedHarmonicMean")
        foreach(empty!, (ep.posterior_mean, ep.posterior_median, ep.posterior_sd, ep.posterior_hpdi_lb, ep.posterior_hpdi_ub))
    end
    names = vcat(Symbol.(get_parameter_names(ep)), :lp)
    data = cat([hcat(chains.draws[:, :, b], chains.logpost[:, b]) for b in 1:size(chains.draws, 3)]...; dims = 3)
    return Chains(data, names, Dict(:internals => [:lp]))
end

# the posterior statistics of the parameters in `ep` (Dynare.jl's order)
function store_mh_parameter_statistics!(ep::EstimatedParameters, stats::MHPosteriorStatistics)
    for (field, value) in ((ep.posterior_mean, stats.mean), (ep.posterior_median, stats.median),
                           (ep.posterior_sd, sqrt.(stats.var)), (ep.posterior_hpdi_lb, stats.hpd_lb),
                           (ep.posterior_hpdi_ub, stats.hpd_ub))
        resize!(field, length(value))
        field .= value
    end
    return nothing
end

function display_mh_results(context::Context, options::MHOptions)
    stats = context.results.model_results[1].estimation.mh_statistics
    for (b, a) in enumerate(stats.acceptance_ratio)
        println("Acceptance ratio chain $b: $(round(a, digits = 4))")
    end
    if current_posterior_sampler(context) isa SliceOptions && slice_function_evaluations(context) !== nothing
        for (b, a) in enumerate(slice_function_evaluations(context))
            println("Function evaluations per iteration chain $b: $(round(a, digits = 4))")
        end
    end
    println()
    println("ESTIMATION RESULTS")
    println()
    @printf("Log data density (Modified Harmonic Mean) is %f.\n", stats.log_marginal_density_mhm)
    display_posterior_statistics(context, stats, options.conf_sig)
end

# the table of the posterior statistics of the parameters
function display_posterior_statistics(context::Context, stats::MHPosteriorStatistics, conf_sig::Real)
    ep = context.work.estimated_parameters
    names = get_parameter_names(ep)
    table = Matrix{Any}(undef, length(names) + 1, 5)
    table[1, :] .= ["Parameter", "Prior mean", "Post. mean",
                    "$(round(Int, 100 * conf_sig))% HPD interval", "Prior stdev"]
    for (i, n) in enumerate(names)
        p1, p2 = declared_prior_moments(ep, i)
        table[i+1, :] .= [n, p1, stats.mean[i], ClosedInterval(stats.hpd_lb[i], stats.hpd_ub[i]), p2]
    end
    dynare_table(table, "Posterior statistics")
end
