# The dynamic striated Metropolis-Hastings sampler of Waggoner, Wu and Zha (2016): posterior_sampling_method = 'dsmh'.
#
# Ported from MATLAB Dynare 7.2 (Dynare Team, GPL-3+): matlab/estimation/smc/dsmh.m.

"""
    DSMHOptions

The options of `posterior_sampler_options = (...)` with `posterior_sampling_method = 'dsmh'`, with MATLAB Dynare 7.2's defaults
(`options_.posterior_sampler_options.dsmh`, matlab/default_option_values.m; the manual gives 20 for `N` and 50 for `K`): `H`, the number of tempering stages;
`N` and `G`, the draws kept of each group and the number of groups (`N*G` particles); `tau`, one iteration out of `tau` is kept; `M`, the number of
striations, which must divide `N*G`; `K`, the iterations of each group when the scale of the proposal is tuned; `alpha0` and `alpha1`, the interval of the acceptance
rate it is tuned to.
"""
Base.@kwdef struct DSMHOptions <: SMCSamplerOptions
    H::Int = 25
    M::Int = 20
    N::Int = 200
    G::Int = 10
    K::Int = 10
    alpha0::Float64 = 0.2
    alpha1::Float64 = 0.3
    tau::Int = 10
    function DSMHOptions(H, M, N, G, K, alpha0, alpha1, tau)
        for (name, v) in (("M", M), ("N", N), ("G", G), ("K", K), ("tau", tau))
            smc_check(v >= 1, "dsmh", "$name must be a positive integer (got $v)")
        end
        smc_check(H >= 2, "dsmh", "H must be at least 2 (got $H)")
        smc_check(0 < alpha0 < alpha1 < 1, "dsmh", "alpha0 < alpha1 must be between 0 and 1 (got $alpha0 and $alpha1)")
        # check_posterior_sampler_options.m
        mod(N * G, M) == 0 || error("check_posterior_sampler_options:: DSMH requires M to divide N*G = $(N * G) evenly.")
        return new(H, M, N, G, K, alpha0, alpha1, tau)
    end
end
smc_method(::DSMHOptions) = "dsmh"

smc_sample(o::DSMHOptions, target::SMCTarget, draws, source::SMCRandomSource; display::Bool = true, nobs = 0) =
    dsmh_sampler(target, o, smc_initial_particles(target, o.N * o.G, draws(o.N * o.G))..., source, nobs; display = display)

# the largest number of values of the scale tried at one stage (MATLAB: no limit)
const DSMH_MAX_TUNING = 500

"""
    dsmh_sampler(target, options, particles, tlogpost, loglik, source, nobs; display = false, after_stage = nothing)

The dynamic striated Metropolis-Hastings from the initial `particles` (parameters × `N*G`, draws of the prior), with their tempered kernel (the log
prior) and log likelihood; `nobs` is the number of periods of the sample, which sets the first weight on the likelihood, `1/(10 npar nobs)`. At each
stage the particles are sorted by their tempered kernel, their importance weights and covariance computed, the scale of the proposal tuned
([`dsmh_tune`](@ref)), then `G` groups make `N*tau` iterations each, which either move at random or jump to a particle of their striation
([`dsmh_mutation`](@ref)). Ported from matlab/estimation/smc/dsmh.m (Dynare 7.2).

Returns the particles with their log posterior kernel `logpost` and `loglikelihood`, `log_marginal_density`, for each stage the weight on the likelihood (`tempering`),
`ess`, the `scale` and the `acceptance` rate of the tuning at that scale, and `tuning_rounds`, the number of scales tried. `after_stage(i, state)` is called at the end of
each stage with the particles, `tlogpost` and `loglik`.
"""
function dsmh_sampler(t::SMCTarget, o::DSMHOptions, particles::AbstractMatrix, tlogpost::AbstractVector, loglik::AbstractVector,
                      source::SMCRandomSource, nobs::Integer; display::Bool = false, after_stage = nothing)
    npar, n = size(particles)
    n == o.N * o.G || error("dsmh_sampler: $(o.N * o.G) particles expected, not $n")
    param, previous, loglik = Matrix{Float64}(particles), Vector{Float64}(tlogpost), Vector{Float64}(loglik)
    lambda = exp.((o.H .- (1:o.H)) ./ (o.H - 1) .* log(1 / (10 * npar * nobs)))
    ess, scales, rates, rounds = zeros(o.H), zeros(o.H), zeros(o.H), zeros(Int, o.H)
    c, zhat = 1.0, 0.0
    for i in 1:o.H
        t0 = time()
        step = i == 1 ? lambda[1] : lambda[i] - lambda[i-1]
        k = sortperm(previous; alg = MergeSort)
        param, previous, loglik = param[:, k], previous[k], loglik[k]
        current = previous .+ loglik .* step
        weights, logsum, ess[i] = smc_reweight(fill(1 / n, n), current .- previous)
        zhat += logsum
        L = smc_covariance_factor(param, weights, "dsmh")
        c, rates[i], rounds[i] = dsmh_tune(t, o, param, current, lambda[i], c, L, weights, source)
        scales[i] = c
        param, previous, loglik = dsmh_mutation(t, o, param, current, previous, loglik, lambda[i], step, c, L, weights, source)
        if display
            i == 1 && println("Iter \t lambda_i \t ESS          \t c_i    \t Acc. rate \t scale   \t sec.")
            @printf("%4u \t %5.4f \t %9.5E \t %5.4f \t %5.4f \t %+5.4f \t %5.2f\n", i, lambda[i], ess[i], c, rates[i], zhat, time() - t0)
        end
        after_stage === nothing || after_stage(i, (particles = param, tlogpost = previous, loglik = loglik))
    end
    return (particles = param, logpost = previous, loglikelihood = loglik, log_marginal_density = zhat, tempering = lambda, ess = ess,
            acceptance = rates, scale = scales, tuning_rounds = rounds)
end

"""
    dsmh_tune(target, options, param, tlogpost, lambda, c, L, weights, source) -> (c, acceptance rate, rounds)

The scale `c` of the proposal's covariance: `G` resampled particles make `K` iterations of the random-walk Metropolis-Hastings, and `c` is changed until the acceptance
rate is within `alpha0` and `alpha1` (`tune_c` in dsmh.m). MATLAB may never stop; here `DSMH_MAX_TUNING` values of `c` end in an error.
"""
function dsmh_tune(t::SMCTarget, o::DSMHOptions, param, tlogpost, lambda::Real, c::Real, L, weights, source::SMCRandomSource)
    npar = size(param, 1)
    middle = 0.5 * (o.alpha0 + o.alpha1)
    lower, upper = middle^5, middle^(1 / 5)
    Z, U = zeros(npar, o.K, o.G), zeros(o.K, o.G)
    accepted = zeros(Int, o.G)
    for round in 1:DSMH_MAX_TUNING
        k = kitagawa(weights, smc_uniform!(source), o.G)
        smc_normals!(source, Z)
        smc_uniforms!(source, U)
        smc_foreach(t, o.G) do j, kernel
            x, lp = param[:, k[j]], tlogpost[k[j]]
            accepted[j] = 0
            for l in 1:o.K
                candidate = x .+ sqrt(c) .* (L * Z[:, l, j])
                tlp, ll = tempered_likelihood(t, kernel, candidate, lambda)
                if isfinite(ll) && U[l, j] < exp(tlp - lp)
                    accepted[j] += 1
                    x, lp = candidate, tlp
                end
            end
        end
        # as MATLAB, a sum of 1/(G*K), which rounding may leave beside a bound of the interval
        rate = 0.0
        for _ in 1:sum(accepted)
            rate += 1 / (o.G * o.K)
        end
        o.alpha0 <= rate <= o.alpha1 && return c, rate, round
        c = rate < lower ? c / 5 : rate <= upper ? c * log(middle) / log(rate) : 5 * c
    end
    error("estimation: dsmh: no scale of the proposal gives an acceptance rate between $(o.alpha0) and $(o.alpha1) ($DSMH_MAX_TUNING tried)")
end

"""
    dsmh_mutation(target, options, param, current, previous, loglik, lambda, step, c, L, weights, source)
        -> (particles, tempered kernel, log likelihood)

The iterations of the `G` groups (`mutation_DSMH` in dsmh.m). With probability `0.1/tau` a group proposes a particle of its striation, one of the `M` equal
parts of the particles sorted by the tempered kernel of the stage before (`previous`); otherwise a step of the random walk. As in MATLAB one uniform number chooses
the particle and accepts it.
"""
function dsmh_mutation(t::SMCTarget, o::DSMHOptions, param, current, previous, loglik, lambda::Real, step::Real, c::Real, L, weights,
                       source::SMCRandomSource)
    npar, n = size(param)
    width = n ÷ o.M
    levels = previous[(1:(o.M - 1)) .* width]
    p = 0.1 / o.tau
    k0 = kitagawa(weights, smc_uniform!(source), o.G)
    iterations = o.N * o.tau
    # u1 and u2 for each iteration and group; the normals of the steps of the random walk
    U, Z = zeros(2, iterations, o.G), zeros(npar, iterations, o.G)
    smc_uniforms!(source, U)
    smc_normals!(source, Z)
    out_param, out_tlogpost, out_loglik = similar(param), similar(current), similar(loglik)
    smc_foreach(t, o.G) do j, kernel
        x, now, before, ll0 = param[:, k0[j]], current[k0[j]], previous[k0[j]], loglik[k0[j]]
        for l in 1:iterations
            u1, u2 = U[1, l, j], U[2, l, j]
            if u1 < p
                s = something(findfirst(m -> before < levels[m], 1:(o.M - 1)), o.M)
                k = floor(Int, (s - 1) * width + 1 + u2 * (width - 1))
                if u2 < exp((loglik[k] - ll0) * step)
                    x, now, before, ll0 = param[:, k], current[k], previous[k], loglik[k]
                end
            else
                candidate = x .+ sqrt(c) .* (L * Z[:, l, j])
                tlp, ll = tempered_likelihood(t, kernel, candidate, lambda)
                if isfinite(ll) && u2 < exp(tlp - now)
                    x, now, before, ll0 = candidate, tlp, tlp - ll * step, ll
                end
            end
            if mod(l, o.tau) == 0
                r = (l ÷ o.tau - 1) * o.G + j
                out_param[:, r] = x
                out_tlogpost[r], out_loglik[r] = now, ll0
            end
        end
    end
    return out_param, out_tlogpost, out_loglik
end
