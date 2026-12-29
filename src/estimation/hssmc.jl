# The sequential Monte Carlo sampler of Herbst and Schorfheide (2014): posterior_sampling_method = 'hssmc'.
#
# Ported from MATLAB Dynare 7.2 (Dynare Team, GPL-3+): matlab/estimation/smc/hssmc.m.

"""
    HSSMCOptions

The options of `posterior_sampler_options = (...)` with `posterior_sampling_method = 'hssmc'`, with MATLAB Dynare 7.2's defaults
(`options_.posterior_sampler_options.hssmc`, matlab/default_option_values.m): `particles`, the number of particles; `steps`, the number of tempering stages;
`lambda`, the curvature of their schedule `((i - 1)/(steps - 1))^lambda`; `scale`, the first scale of the proposal; `target`, the acceptance rate the
scale is tuned to.
"""
Base.@kwdef struct HSSMCOptions <: SMCSamplerOptions
    steps::Int = 25
    lambda::Float64 = 2.0
    particles::Int = 20000
    scale::Float64 = 0.5
    target::Float64 = 0.25
    function HSSMCOptions(steps, lambda, particles, scale, target)
        smc_check(steps >= 2, "hssmc", "steps must be at least 2 (got $steps)")
        smc_check(lambda > 0, "hssmc", "lambda must be positive (got $lambda)")
        smc_check(particles >= 2, "hssmc", "particles must be at least 2 (got $particles)")
        smc_check(scale > 0, "hssmc", "scale must be positive (got $scale)")
        return new(steps, lambda, particles, scale, target)
    end
end
smc_method(::HSSMCOptions) = "hssmc"

smc_sample(o::HSSMCOptions, target::SMCTarget, draws, source::SMCRandomSource; display::Bool = true, nobs = 0) =
    hssmc_sampler(target, o, smc_initial_particles(target, o.particles, draws(o.particles))..., source; display = display)

"""
    hssmc_sampler(target, options, particles, tlogpost, loglik, source; display = false, after_stage = nothing)

Herbst and Schorfheide's sampler from the initial `particles` (parameters × particles, draws of the prior), with their tempered kernel (the log prior) and log likelihood:
at each stage of the tempering schedule the weights are updated, the particles are resampled when the effective sample size is below half their number, the scale of the
proposal is multiplied by `0.95 + 0.1/(1 + exp(-16 (acceptance rate - target)))`, and each particle makes one step of the random-walk Metropolis-Hastings with
the covariance of the swarm. Ported from matlab/estimation/smc/hssmc.m (Dynare 7.2).

Random numbers, at each stage: one uniform if the particles are resampled, then a normal vector and a uniform for each particle; one uniform for the resampling
at the end when the last stage made none.

Returns the particles with their log posterior kernel `logpost` and `loglikelihood`, `log_marginal_density`, for each stage the weight on the likelihood
(`tempering`), `ess`, `acceptance`, `scale` and `resampled` (the first stage is the prior: zeros, as in MATLAB), and `final_resampling`, the indices of the resampling at the end
(empty: none). MATLAB resamples only the particles there, not their log posterior kernel and log likelihood, which are then those of other
particles: here they follow. `after_stage(i, state)`, if given, is called at the end of each stage with the particles, `tlogpost`, `loglik` and
`weights`.
"""
function hssmc_sampler(t::SMCTarget, o::HSSMCOptions, particles::AbstractMatrix, tlogpost::AbstractVector, loglik::AbstractVector,
                       source::SMCRandomSource; display::Bool = false, after_stage = nothing)
    npar, n = size(particles)
    n == o.particles || error("hssmc_sampler: $(o.particles) particles expected, not $n")
    particles, tlogpost, loglik = Matrix{Float64}(particles), Vector{Float64}(tlogpost), Vector{Float64}(loglik)
    phi = ((0:(o.steps - 1)) ./ (o.steps - 1)) .^ o.lambda
    ess, acceptance, scales, resampled = zeros(o.steps), zeros(o.steps), zeros(o.steps), falses(o.steps)
    scale, rate = o.scale, 1.0
    mdd = 0.0
    weights = fill(1 / n, n)
    Z, U = zeros(npar, n), zeros(n)
    accepted = zeros(Bool, n)
    final_resampling = Int[]
    if display
        println("#Iter.       lambda        ESS          Acceptance rate   scale   resample   seconds")
        @printf("%3u          %5.4f     %9.5E         %5.4f        %4.3f     %3s       %5.2f\n", 1, 0, 0, 0, 0, "no", 0)
    end
    for i in 2:o.steps
        t0 = time()
        step = phi[i] - phi[i-1]
        weights, logsum, ess[i] = smc_reweight(weights, step .* loglik)
        mdd += logsum
        if 2 * ess[i] < n
            resampled[i] = true
            k = kitagawa(weights, smc_uniform!(source))
            particles, loglik, tlogpost = particles[:, k], loglik[k], tlogpost[k]
            weights = fill(1 / n, n)
        end
        scale *= 0.95 + 0.1 / (1 + exp(-16 * (rate - o.target)))
        scales[i] = scale
        L = smc_covariance_factor(particles, weights, "hssmc")
        tlogpost .+= step .* loglik
        smc_normals!(source, Z)
        smc_uniforms!(source, U)
        proposals = particles .+ scale .* (L * Z)
        smc_foreach(t, n) do j, kernel
            x = proposals[:, j]
            accepted[j] = false
            smc_inside(x, t.prior_lb, t.prior_ub) || return nothing
            tlp, ll = tempered_likelihood(t, kernel, x, phi[i])
            if isfinite(ll) && U[j] < exp(tlp - tlogpost[j])
                accepted[j] = true
                particles[:, j] = x
                loglik[j], tlogpost[j] = ll, tlp
            end
            return nothing
        end
        rate = count(accepted) / n
        acceptance[i] = rate
        display && @printf("%3u          %5.4f     %9.5E         %5.4f        %4.3f     %3s       %5.2f\n", i, phi[i], ess[i], rate, scale,
                           resampled[i] ? "yes" : "no", time() - t0)
        after_stage === nothing || after_stage(i, (particles = particles, tlogpost = tlogpost, loglik = loglik, weights = weights))
    end
    if !resampled[end]
        final_resampling = kitagawa(weights, smc_uniform!(source))
        particles, loglik, tlogpost = particles[:, final_resampling], loglik[final_resampling], tlogpost[final_resampling]
    end
    return (particles = particles, logpost = tlogpost, loglikelihood = loglik, log_marginal_density = mdd, tempering = phi, ess = ess,
            acceptance = acceptance, scale = scales, resampled = resampled, final_resampling = final_resampling)
end
