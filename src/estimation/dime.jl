# The differential-independence mixture ensemble sampler of Boehl (2022): posterior_sampling_method = 'dime_mcmc'.
#
# Ported from MATLAB Dynare 7.2 (Dynare Team, GPL-3+): matlab/estimation/smc/dime.m, logsumexp.m, trace_plot_dime.m, matlab/estimation/chol_SE.m (without
# pivoting), matlab/distributions/rand_multivariate_student.m and multivariate_student_pdf.m. With a correction: dime.m leaves out the Jacobian of its
# transformation of the parameters and so doesn't sample the posterior (dime_log_jacobian; test/parity/smc_samplers/corrected_dime.m).

"""
    DIMEOptions

The options of `posterior_sampler_options = (...)` with `posterior_sampling_method = 'dime_mcmc'`, with MATLAB Dynare 7.2's defaults
(`options_.posterior_sampler_options.dime`, matlab/default_option_values.m, and dime.m): `niter` iterations of an ensemble of `nchain` chains (-1: five times the number of
parameters); `tune`, the iterations kept at the end (-1: `ceil(50000/nchain)`), of which there are in fact `tune + 1`; `aimh_prob`, the probability of a draw from
the global proposal; `sigma`, the standard deviation of the noise of the local one and `gamma` its scale (`NaN`: `2.38/sqrt(2 npar)`); `df_proposal_dist`, the
degrees of freedom of the global proposal, a multivariate Student distribution; `rho`, the decay of its mean and covariance.
"""
Base.@kwdef struct DIMEOptions <: SMCSamplerOptions
    niter::Int = 1500
    nchain::Int = -1
    tune::Int = -1
    aimh_prob::Float64 = 0.1
    sigma::Float64 = 1e-5
    gamma::Float64 = NaN
    df_proposal_dist::Int = 10
    rho::Float64 = 0.999
end
smc_method(::DIMEOptions) = "dime_mcmc"

"""
    dime_options(options, npar) -> DIMEOptions

The options with the defaults that depend on the number of parameters, and the checks of check_posterior_sampler_options.m and dime.m. MATLAB accepts two values with
which it stops later: `nchain = 6` (`randi` on an empty interval) and `tune = niter` (an index 0 when the draws are read); they are errors here.
"""
function dime_options(o::DIMEOptions, npar::Integer; display::Bool = false)
    nchain = o.nchain == -1 ? 5 * npar : o.nchain
    tune = o.tune
    if tune == -1
        tune = ceil(Int, 50000 / nchain)
        display && println("dime: setting number of ensemble iterations to keep (`tune`) to $tune.")
    end
    nchain >= 7 || error("estimation: DIME requires nchain to be at least 7 (got $nchain). The algorithm needs at least 3 chains per half-ensemble for " *
                         "differential evolution proposals.")
    tune > o.niter && error("dime: number of ensemble iterations to keep (tune=$tune) exceeds number of iterations (niter=$(o.niter))!")
    0 <= tune < o.niter || error("estimation: dime: tune must be nonnegative and below niter = $(o.niter) (got $tune)")
    smc_check(o.df_proposal_dist >= 1, "dime", "df_proposal_dist must be a positive integer (got $(o.df_proposal_dist))")
    nchain < 2 * npar && @warn "dime: nchain=$nchain is less than 2*ndim=$(2 * npar). The ensemble covariance will be rank-deficient, which may slow convergence " *
                               "of the AIMH proposals. Recommended: nchain >= 5*ndim = $(5 * npar)."
    return DIMEOptions(o.niter, nchain, tune, o.aimh_prob, o.sigma, isnan(o.gamma) ? 2.38 / sqrt(2 * npar) : o.gamma, o.df_proposal_dist, o.rho)
end

function smc_sample(o::DIMEOptions, target::SMCTarget, draws, source::SMCRandomSource; display::Bool = true, nobs = 0)
    o = dime_options(o, length(target.lb); display = display)
    particles, logprior, loglik = smc_initial_particles(target, o.nchain, draws(o.nchain))
    out = dime_sampler(target, o, particles, logprior .+ loglik, source; display = display)
    return merge(out, dime_kept_draws(target, out.chains, out.lprobs, o.tune))
end

"The log of the sum of the exponentials (matlab/estimation/smc/logsumexp.m, Dynare 7.2)."
function logsumexp(x::AbstractVector)
    top, k = findmax(x)
    isfinite(top) || return top
    s = 0.0
    for i in eachindex(x)
        i == k || (s += exp(x[i] - top))
    end
    return top + log1p(s)
end

"""
    dime_bounds(target, prior_mean) -> (lb, ub)

The bounds of the transformation of the parameters: those of the parameters, moved out by 0.01 where the prior has a positive density on them
(`check_bounds` in dime.m, which looks at the lower bound only when the upper one is finite).
"""
function dime_bounds(t::SMCTarget, prior_mean::AbstractVector)
    lb, ub = copy(t.lb), copy(t.ub)
    base = t.logprior(prior_mean)
    for j in eachindex(lb)
        isinf(t.ub[j]) && continue
        x = collect(Float64, prior_mean)
        x[j] = t.ub[j]
        t.logprior(x .- 1e-16) - base > log(1e-16) && (ub[j] += 1e-2)
        x[j] = t.lb[j]
        t.logprior(x .+ 1e-16) - base > log(1e-16) && (lb[j] -= 1e-2)
    end
    return lb, ub
end

# the parameters (in columns) without bounds: the logarithm of the distance to the lower bound, or the logit between two bounds (`ptransform` in dime.m,
# which leaves alone a parameter with an upper bound only)
function dime_unbounded(x::AbstractMatrix, lb, ub)
    y = Matrix{Float64}(x)
    for j in axes(y, 2)
        isinf(lb[j]) && continue
        if isinf(ub[j])
            y[:, j] = log.(y[:, j] .- lb[j])
        else
            z = (y[:, j] .- lb[j]) ./ (ub[j] - lb[j])
            y[:, j] = log.(z ./ (1 .- z))
        end
    end
    return y
end
function dime_bounded(y::AbstractMatrix, lb, ub)
    x = Matrix{Float64}(y)
    for j in axes(x, 2)
        isinf(lb[j]) && continue
        x[:, j] = isinf(ub[j]) ? lb[j] .+ exp.(x[:, j]) : lb[j] .+ (ub[j] - lb[j]) ./ (1 .+ exp.(.-x[:, j]))
    end
    return x
end

"""
    dime_log_jacobian(y, lb, ub) -> Vector

The log of the Jacobian of the parameters with respect to the transformed ones, for each chain (rows of `y`, as in [`dime_bounded`](@ref)): the sum over the
parameters of `log(dx/dy)`, which is `y` for `x = lb + exp(y)`, `log(ub - lb) - y - 2 log(1 + exp(-y))` for `x = lb + (ub - lb)/(1 + exp(-y))` (even in `y`), and 0 for a parameter that isn't transformed.
"""
function dime_log_jacobian(y::AbstractMatrix, lb, ub)
    J = zeros(size(y, 1))
    for j in axes(y, 2)
        isinf(lb[j]) && continue
        for i in axes(y, 1)
            a = abs(y[i, j])
            J[i] += isinf(ub[j]) ? y[i, j] : log(ub[j] - lb[j]) - a - 2 * log1p(exp(-a))
        end
    end
    return J
end

# the kernel of the log density of the multivariate Student distribution at the rows of x; its constant cancels in the acceptance ratio.
# R: upper Cholesky factor of the scale matrix (multivariate_student_pdf.m, whose gamma function overflows above 300 parameters or so)
function dime_student_logkernel(x::AbstractMatrix, mean::AbstractVector, R, df::Integer)
    z = (x .- transpose(mean)) / UpperTriangular(R)
    return [-0.5 * (length(mean) + df) * log1p(sum(abs2, view(z, i, :)) / df) for i in axes(z, 1)]
end

"""
    chol_SE(A) -> R

The generalized Cholesky factor of Schnabel and Eskow (1990, 1999), upper triangular: `R'R = A + E`, with `E` a diagonal matrix that is zero when `A` is safely positive
definite (ported from matlab/estimation/chol_SE.m, Dynare 7.2, without its pivoting).
"""
function chol_SE(A0::AbstractMatrix)
    A = Matrix{Float64}((A0 .+ transpose(A0)) ./ 2)
    n = size(A, 1)
    tau = cbrt(eps())
    gamma = maximum(diag(A))
    taugam = tau * gamma
    delta = 0.0
    g = zeros(n)
    gershgorin(j) = [i < j ? 0.0 : sum(abs, view(A, i, j:(i-1))) + sum(abs, view(A, (i+1):n, i)) - A[i, i] for i in 1:n]
    function update!(j)
        A[j, j] = sqrt(A[j, j])
        A[(j+1):n, j] ./= A[j, j]
        for i in (j+1):n, k in (j+1):i
            A[i, k] -= A[i, j] * A[k, j]
        end
    end
    phase1 = all(>=(0), diag(A))
    phase1 || (g = gershgorin(1))
    if n == 1
        d = tau * abs(A[1, 1]) - A[1, 1]
        e = d > 0 ? d : 0.0
        A[1, 1] == 0 && (e = tau)
        A[1, 1] = sqrt(A[1, 1] + e)
    end
    for j in 1:(n-1)
        if phase1
            phase1 = A[j, j] > 0 && minimum(A[i, i] - A[i, j]^2 / A[j, j] for i in (j+1):n) >= taugam
            if phase1
                update!(j)
                j == n - 1 && (A[n, n] = sqrt(A[n, n]))
                continue
            end
            g = gershgorin(j)
        end
        if j != n - 1
            normj = sum(abs, view(A, (j+1):n, j))
            delta = max(0.0, delta, -A[j, j] + normj, -A[j, j] + taugam)
            A[j, j] += delta
            if A[j, j] != normj
                g[(j+1):n] .+= abs.(view(A, (j+1):n, j)) .* (normj / A[j, j] - 1)
            end
            update!(j)
        else
            # the last block of two rows
            w = eigvals(Symmetric([A[n-1, n-1] A[n, n-1]; A[n, n-1] A[n, n]]))
            delta = max(0.0, delta, -w[1] + tau * max((w[2] - w[1]) / (1 - tau), gamma))
            A[n-1, n-1] = sqrt(A[n-1, n-1] + delta)
            A[n, n-1] /= A[n-1, n-1]
            A[n, n] = sqrt(A[n, n] + delta - A[n, n-1]^2)
        end
    end
    return Matrix(transpose(LowerTriangular(A)))
end

"""
    dime_sampler(target, options, particles, logpost, source; prior_mean = target.prior_mean, display = false)

Boehl's ensemble sampler from the initial `particles` (parameters × chains, draws of the prior) with their log posterior kernel `logpost`, with the `options` of
[`dime_options`](@ref). Each iteration moves the second half of the ensemble, then the first: a chain steps along the difference of two chains of the other half or, with the
probability `aimh_prob`, draws from a multivariate Student distribution whose mean and covariance follow those of the ensemble. The sampler works on
transformed parameters without bounds ([`dime_bounds`](@ref)). Ported from matlab/estimation/smc/dime.m (Dynare 7.2).

The density of the transformed parameters `y` is the posterior density at `x(y)` times the Jacobian `|dx/dy|` ([`dime_log_jacobian`](@ref)). It is what the sampler needs wherever it uses a density: in the
acceptance ratio, whose proposals (a symmetric step, a Student distribution) have their densities in `y`, and in the weight that each ensemble has in the mean and
covariance of the global proposal, which are moments of `y`. The log posterior kernel that is returned is that of the parameters themselves, without the Jacobian.

dime.m (Dynare 7.2) leaves the Jacobian out everywhere: its draws of a bounded parameter follow the posterior density divided by `dx/dy`, not the posterior (a Gamma distribution of shape 3 comes out
with the shape 2). Dynare.jl's sampler is therefore not MATLAB's; the parity test compares it with dime.m corrected in this point. The correction also starts the chains from the log posterior kernel, as
here: dime.m takes the third output of smc_samplers_initialization.m, the log likelihood.

Returns `chains` (iterations × chains × parameters), their log posterior kernel `lprobs` (iterations × chains) and the `acceptance` rate of each iteration (MATLAB
counts one move too many at the first).
"""
function dime_sampler(t::SMCTarget, o::DIMEOptions, particles::AbstractMatrix, logpost::AbstractVector, source::SMCRandomSource;
                      prior_mean::AbstractVector = t.prior_mean, display::Bool = false)
    ndim, nchain = size(particles)
    nchain == o.nchain || error("dime_sampler: $(o.nchain) chains expected, not $nchain")
    lb, ub = dime_bounds(t, prior_mean)
    x = dime_unbounded(transpose(particles), lb, ub)
    # the log density of the transformed parameters
    lprob = logpost .+ dime_log_jacobian(x, lb, ub)
    df = o.df_proposal_dist
    prop_cov, prop_mean, cumlweight = Matrix{Float64}(I, ndim, ndim), zeros(ndim), -Inf
    chains, lprobs, rates = zeros(o.niter, nchain, ndim), zeros(o.niter, nchain), zeros(o.niter)
    split = nchain ÷ 2 + 1
    display && @printf("Estimation:dime: log-posterior standard deviation (post.std) of a multivariate normal would be %.2f.\n\n", sqrt(0.5 * ndim))
    t0 = time()
    for iter in 1:o.niter
        naccepted = 0
        for (cur, ref) in (((split+1):nchain, 1:split), (1:split, (split+1):nchain))
            n = length(cur)
            i1 = (0:(n-1)) .+ [smc_integer!(source, n - 1) for _ in 1:n]
            i2 = (0:(n-1)) .+ [smc_integer!(source, n - 2) for _ in 1:n]
            i2 = [b >= a ? b + 1 : b for (a, b) in zip(i1, i2)]
            f = o.sigma .* smc_normals!(source, zeros(n))
            q = x[cur, :] .+ o.gamma .* (x[ref[mod.(i1, length(ref)).+1], :] .- x[ref[mod.(i2, length(ref)).+1], :]) .+ f
            factors = zeros(n)
            global_draw = findall(smc_uniforms!(source, zeros(n)) .<= o.aimh_prob)
            scaled = prop_cov .* (df - 2) ./ df
            F = cholesky(Symmetric(scaled + 1e-16 * I, :U); check = false)
            R = if issuccess(F)
                Matrix(F.U)
            else
                @warn "dime: proposal covariance is not positive definite at iteration $iter. This may indicate too few chains or badly defined posterior/priors. " *
                      "Using modified Cholesky (chol_SE) to proceed." maxlog = 1
                chol_SE(scaled)
            end
            m = length(global_draw)
            z, w = smc_normals!(source, zeros(m, ndim)), smc_normals!(source, zeros(m, df))
            candidates = transpose(prop_mean) .+ (z * R) .* sqrt.(df ./ sum(abs2, w; dims = 2))
            factors[global_draw] = dime_student_logkernel(x[cur[global_draw], :], prop_mean, R, df) .- dime_student_logkernel(candidates, prop_mean, R, df)
            q[global_draw, :] = candidates
            proposals = Matrix(transpose(dime_bounded(q, lb, ub)))
            new = zeros(n)
            smc_foreach((j, kernel) -> (new[j] = smc_kernel(t, kernel, proposals[:, j]); nothing), t, n)
            new .+= dime_log_jacobian(q, lb, ub)
            u = smc_uniforms!(source, zeros(n))
            for j in 1:n
                if factors[j] + new[j] - lprob[cur[j]] > log(u[j])
                    x[cur[j], :] = q[j, :]
                    lprob[cur[j]] = new[j]
                    naccepted += 1
                end
            end
        end
        chains[iter, :, :] = dime_bounded(x, lb, ub)
        lprobs[iter, :] = lprob .- dime_log_jacobian(x, lb, ub)
        rates[iter] = naccepted / nchain
        # the proposal follows the ensemble; dime.m starts the count of the moves at 1, so that the first weight is never 0
        lweight = logsumexp(lprob) + log(naccepted + (iter == 1)) - log(nchain)
        newcumlweight = logsumexp([cumlweight, lweight])
        a, b = exp(cumlweight - newcumlweight), exp(lweight - newcumlweight)
        prop_cov = a .* prop_cov .+ b .* cov(x)
        prop_mean = a .* prop_mean .+ b .* vec(mean(x; dims = 1))
        cumlweight = newcumlweight + log(o.rho)
        if display
            (mod(iter, 15) == 0 || iter == 1) && println("     #iter.      post.mode     post.std    %accept     lapsed\n     ------      ---------     --------    -------     ------")
            @printf("%11s     %10.3f     %1.2e     %5.2f%%     %5.2fs\n", "$iter/$(o.niter)", maximum(view(lprobs, iter, :)), std(lprob), 100 * rates[iter], time() - t0)
        end
    end
    return (chains = chains, lprobs = lprobs, acceptance = rates)
end

"""
    dime_kept_draws(target, chains, lprobs, tune)

The draws of the posterior: the last `tune + 1` iterations of each chain, chain after chain, in columns (GetAllPosteriorDraws.m, Dynare 7.2: `chains(end-tune:end,:,:)`), with
their log posterior kernel (MATLAB gives that of other draws to the posterior analyses: get_posterior_subsample.m) and log likelihood.
"""
function dime_kept_draws(t::SMCTarget, chains::Array{Float64, 3}, lprobs::AbstractMatrix, tune::Integer)
    kept = (size(chains, 1) - tune):size(chains, 1)
    particles = Matrix(transpose(reshape(chains[kept, :, :], :, size(chains, 3))))
    logpost = vec(lprobs[kept, :])
    return (particles = particles, logpost = logpost, loglikelihood = [logpost[j] - t.logprior(particles[:, j]) for j in eachindex(logpost)],
            log_marginal_density = NaN)
end

"""
    dime_mode(chains, lprobs) -> mode

The draw with the largest log posterior kernel among all the iterations (compute_posterior_covariance_matrix.m, Dynare 7.2).
"""
function dime_mode(chains::Array{Float64, 3}, lprobs::AbstractMatrix)
    _, k = findmax(lprobs)
    return chains[k[1], k[2], :]
end

"""
    trace_plot_dime(context, lprobs, tune; formats)

The graph of the log posterior kernel of the chains over the iterations, the last `tune + 1` in another colour, in `<model>/graphs/<model>_trace_lprob` (ported from
matlab/estimation/smc/trace_plot_dime.m, Dynare 7.2, which draws it whatever `nograph`). Returns the kernels of the last iterations (MATLAB's `oo_.lprob`).
"""
function trace_plot_dime(context::Context, lprobs::AbstractMatrix, tune::Integer; formats = estimation_graph_formats(context))
    niter = size(lprobs, 1)
    high, low = maximum(lprobs[end, :]), minimum(lprobs[end, :])
    limits = (low > 0 ? low / 5 : low * 5, high > 0 ? high * 1.2 : high / 1.2)
    alpha = min(1, 10 / size(lprobs, 2))
    pl = Plots.plot(1:(niter-tune), lprobs[1:(niter-tune), :], color = "#D95319", alpha = alpha, legend = false, title = "DIME Convergence Diagnostics",
                    titlefontsize = 9, size = (900, 600), ylims = limits)
    Plots.plot!(pl, (niter-tune):niter, lprobs[(niter-tune):end, :], color = "#0072BD", alpha = alpha)
    save_estimation_graph(pl, joinpath(estimation_graph_path(context), "$(results_fname(context))_trace_lprob"), formats)
    return lprobs[(niter-tune):end, :]
end
