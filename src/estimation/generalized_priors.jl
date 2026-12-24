# The third and fourth prior parameters (p3, p4) of estimated_params, as MATLAB Dynare 7.2 treats them:
# matlab/estimation/{set_prior,prior_bounds,priordens,lpdfgbeta,lpdfgam,lpdfig1,lpdfig2,uniform_specification}.m,
# matlab/distributions/{lpdfgweibull,compute_prior_mode}.m, matlab/@dprior/draw.m. Copyright (C) Dynare Team,
# GPL-3. Parity test: test/parity/prior_bounds. Included by priors.jl.

"""
    GeneralizedPrior(ρ, lb, ub, p1, p2)

A beta, gamma or inverse gamma prior with non-default bounds in `estimated_params` (`p3`, `p4`): the
distribution of `lb + X` (gamma, inverse gammas; `ub = Inf`) or `lb + (ub - lb)*X` (beta), `X ~ ρ`.
`p1` and `p2` are the mean and the standard deviation declared in the `.mod` file, which `mean`, `std` and
`var` return: MATLAB uses these (`bayestopt_.p1`, `p2`) for the starting value, the proposal covariance, the
tables. They are the moments of the distribution, except for a shifted inverse gamma of type 2, whose scale
MATLAB computes from the mean instead of the mean less the bound
([`inverse_gamma_2_specification`](@ref)).

`logpdf` is MATLAB's log density: `-Inf` on the bounds, whatever the shape. (A uniform prior is
`Uniform(p3, p4)`; a normal prior stays a `Normal`, its bounds being those of the estimated parameter, see
[`prior_support`](@ref); a shifted Weibull prior is `Weibull(k, λ) + p3`.)
"""
struct GeneralizedPrior{D<:ContinuousUnivariateDistribution} <: ContinuousUnivariateDistribution
    ρ::D
    lb::Float64
    ub::Float64
    p1::Float64
    p2::Float64
end

prior_scale(d::GeneralizedPrior) = isfinite(d.ub) ? d.ub - d.lb : 1.0
Base.minimum(d::GeneralizedPrior) = d.lb
Base.maximum(d::GeneralizedPrior) = d.ub
Distributions.insupport(d::GeneralizedPrior, x::Real) = d.lb < x < d.ub
Distributions.params(d::GeneralizedPrior) = (params(d.ρ)..., d.lb, d.ub)
Distributions.mean(d::GeneralizedPrior) = d.p1
Distributions.var(d::GeneralizedPrior) = d.p2^2
Distributions.std(d::GeneralizedPrior) = d.p2
Distributions.mode(d::GeneralizedPrior) = prior_mode(d)
function Distributions.logpdf(d::GeneralizedPrior, x::Real)
    d.lb < x < d.ub || return -Inf
    s = prior_scale(d)
    return prior_logpdf(d.ρ, (x - d.lb) / s) - log(s)
end
Distributions.pdf(d::GeneralizedPrior, x::Real) = exp(logpdf(d, x))
Distributions.cdf(d::GeneralizedPrior, x::Real) =
    x <= d.lb ? 0.0 : x >= d.ub ? 1.0 : cdf(d.ρ, (x - d.lb) / prior_scale(d))
Distributions.quantile(d::GeneralizedPrior, p::Real) = d.lb + prior_scale(d) * quantile(d.ρ, p)
Base.rand(rng::AbstractRNG, d::GeneralizedPrior) = d.lb + prior_scale(d) * rand(rng, d.ρ)

"""
    prior_logpdf(d, x)

MATLAB's log prior density (priordens.m, Dynare 7.2). It differs from `logpdf` on the bounds of the support
only: `-Inf` for the beta, gamma and inverse gamma densities, also where the shape parameter is 1 or less and
the density is finite or infinite there; and 1 for a Weibull density of shape 1 at its lower bound
(lpdfgweibull.m). As in MATLAB, the bounds of a normal prior don't change its density.
"""
prior_logpdf(d::Distribution, x::Real) = logpdf(d, x)
prior_logpdf(d::Beta, x::Real) = 0 < x < 1 ? logpdf(d, x) : -Inf
prior_logpdf(d::Union{Gamma, InverseGamma, InverseGamma1}, x::Real) = x > 0 ? logpdf(d, x) : -Inf
prior_logpdf(d::Weibull, x::Real) = weibull_at_bound(d, x) ? 1.0 : logpdf(d, x)
prior_logpdf(d::Distributions.LocationScale{<:Any, <:Any, <:Weibull}, x::Real) =
    weibull_at_bound(d.ρ, x - d.μ) ? 1.0 : logpdf(d, x)
weibull_at_bound(d::Weibull, z::Real) = abs(shape(d) - 1) < 1e-12 && 0 <= z < 1e-12

"""
    prior_mode(d)

The prior mode as MATLAB computes it (compute_prior_mode.m and set_prior.m, Dynare 7.2): defined where
`Distributions.mode` isn't (beta and gamma priors with a shape parameter of 1 or less; the lower one of
the two modes of a beta density infinite at both ends). MATLAB's mode of a uniform prior is `NaN`; its mean
is returned.
"""
prior_mode(d::Distribution) = Distributions.mode(d)
function prior_mode(d::Beta)
    a, b = params(d)
    if a > 1 && b > 1
        return (a - 1) / (a + b - 2)
    elseif a < 1 && b < 1
        return 0.0
    elseif (a < 1 && b > 1 - eps()) || (abs(a - 1) < 2 * eps() && b > 1)
        return 0.0
    elseif (a > 1 && b < 1 + eps()) || (abs(a - 1) < 2 * eps() && b < 1)
        return 1.0
    elseif abs(a - 1) < 2 * eps() && abs(b - 1) < 2 * eps()
        return 0.5
    end
    return NaN
end
prior_mode(d::Gamma) = shape(d) < 1 ? 0.0 : (shape(d) - 1) * scale(d)
prior_mode(d::GeneralizedPrior) = d.lb + prior_scale(d) * prior_mode(d.ρ)

"""
    declared_prior_moments(ep, k) -> (p1, p2)

The mean and the standard deviation of the prior of estimated parameter `k` as declared (MATLAB's
`bayestopt_.p1`, `p2`, set_prior.m, Dynare 7.2): the numbers of the `.mod` file, or, for a uniform prior given
by its bounds `p3`, `p4`, those of uniform_specification.m. MATLAB uses them, not the moments of the
distribution, for the starting value, the proposal covariance `prior_variance`, `mode_check` and the tables.
"""
declared_prior_moments(ep::EstimatedParameters, k::Integer) = (ep.declared_mean[k], ep.declared_std[k])

declared_prior_means(ep::EstimatedParameters) = first.(declared_prior_moments.(Ref(ep), 1:length(ep)))
declared_prior_stds(ep::EstimatedParameters) = last.(declared_prior_moments.(Ref(ep), 1:length(ep)))

# stores the declared moments of the prior pushed last; `p3`, `p4`: the bounds of a uniform prior given by them
function push_declared_moments!(ep::EstimatedParameters, μ, σ, p3 = NaN, p4 = NaN)
    if ep.prior[end] isa Uniform && !isnan(p3) && !isnan(p4)
        # uniform_specification.m
        μ = (p3 + p4) / 2
        σ = (p4 - p3) / sqrt(12)
    end
    push!(ep.declared_mean, μ)
    push!(ep.declared_std, σ)
    return nothing
end

"""
    prior_support(ep, k) -> (lb, ub)

The bounds of the prior of estimated parameter `k` (MATLAB's prior_bounds.m with `prior_trunc = 0`): the
support of the density or, for a normal prior, `p3` and `p4`.
"""
prior_support(ep::EstimatedParameters, k::Integer) =
    k <= length(ep.prior_lower_bound) ? (ep.prior_lower_bound[k], ep.prior_upper_bound[k]) :
                                        (Float64(minimum(ep.prior[k])), Float64(maximum(ep.prior[k])))

"""
    prior_bounds(ep, prior_trunc = 0.0) -> (lb, ub)

The bounds of the priors when the probability `prior_trunc` is cut from each tail, ported from
matlab/estimation/prior_bounds.m (Dynare 7.2). The bounds that the estimation uses:
[`mode_search_bounds`](@ref) and [`mcmc_prior_bounds`](@ref).
"""
function prior_bounds(ep::EstimatedParameters, prior_trunc::Real = 0.0)
    0 <= prior_trunc <= 1 || error("Second input argument must be non negative and not larger than one.")
    n = length(ep)
    lb, ub = zeros(n), zeros(n)
    for k in 1:n
        if prior_trunc == 0
            lb[k], ub[k] = prior_support(ep, k)
            continue
        end
        t = Float64(prior_trunc)
        pshape, p3, p4, p6, p7 = prior_hyperparameters(ep, k)
        lb[k], ub[k] = if pshape == 1
            quantile(Beta(p6, p7), t) * (p4 - p3) + p3, quantile(Beta(p6, p7), 1 - t) * (p4 - p3) + p3
        elseif pshape == 2
            quantile(Gamma(p6, p7), t) + p3, quantile(Gamma(p6, p7), 1 - t) + p3
        elseif pshape == 3
            max(quantile(Normal(p6, p7), t), p3), min(quantile(Normal(p6, p7), 1 - t), p4)
        elseif pshape == 4
            G = Gamma(p7 / 2, 2 / p6)
            1 / sqrt(quantile(G, 1 - t)) + p3, 1 / sqrt(quantile(G, t)) + p3
        elseif pshape == 5
            p6 + (p7 - p6) * t, p7 - (p7 - p6) * t
        elseif pshape == 6
            G = Gamma(p7 / 2, 2 / p6)
            1 / quantile(G, 1 - t) + p3, 1 / quantile(G, t) + p3
        else    # Weibull: wblinv(p, scale, shape) = scale*(-log(1 - p))^(1/shape)
            p3 + p7 * (-log1p(-t))^(1 / p6), p3 + p7 * (-log1p(-(1 - t)))^(1 / p6)
        end
    end
    return lb, ub
end

"""
    current_prior_trunc(context)

The option `prior_trunc` of the last `estimation` command that gave it (MATLAB's `options_.prior_trunc`, which
persists from one command to the next), by default 0 (default_option_values.m, Dynare 7.2).
"""
current_prior_trunc(context::Context) = get(context.workspaces, :prior_trunc, 0.0)::Float64

"""
    mode_search_bounds(context) -> (lb, ub)

The bounds of the estimated parameters in the checks of the starting value, the mode search, the Hessian and the
Laplace approximation after it, `mode_check`, and the proposals of the MCMC: those of the priors with the
option `prior_trunc` ([`prior_bounds`](@ref)), intersected with the bounds given in `estimated_params`
(matlab/estimation/dynare_estimation_init.m, Dynare 7.2).
"""
function mode_search_bounds(context::Context)
    ep = context.work.estimated_parameters
    prior_trunc = current_prior_trunc(context)
    prior_trunc == 0 && return ep.lower_bound, ep.upper_bound
    lb, ub = prior_bounds(ep, prior_trunc)
    return max.(lb, ep.lower_bound), min.(ub, ep.upper_bound)
end

"""
    mcmc_prior_bounds(context) -> (lb, ub)

The bounds of the estimated parameters when the MCMC draws its initial points and tunes its scale
(`mh_tune_jscale`): those of the priors with the option `prior_trunc`, without the bounds given in
`estimated_params` (matlab/utilities/estimation/set_mcmc_prior_bounds.m, Dynare 7.2).
"""
mcmc_prior_bounds(context::Context) = prior_bounds(context.work.estimated_parameters, current_prior_trunc(context))

"""
    prior_draw([rng,] ep, k)

A draw from the prior of estimated parameter `k` (matlab/@dprior/draw.m, prior_draw.m, Dynare 7.2): draws
outside the bounds of a normal prior (`p3`, `p4`) are drawn again.
"""
prior_draw(ep::EstimatedParameters, k::Integer) = prior_draw(Random.default_rng(), ep, k)
function prior_draw(rng::AbstractRNG, ep::EstimatedParameters, k::Integer)
    d = ep.prior[k]
    x = rand(rng, d)
    d isa Normal || return x
    lb, ub = prior_support(ep, k)
    cdf(d, ub) > cdf(d, lb) || error("The normal prior of $(ep.name[k]) has no mass between its bounds $lb and $ub")
    while !(lb <= x <= ub)
        x = rand(rng, d)
    end
    return x
end

"""
    prior_transformation(lb, ub)

The transformation of ℝ on the interval (`lb`, `ub`), either end possibly infinite (TransformVariables.jl,
which also gives its Jacobian).
"""
function prior_transformation(lb::Real, ub::Real)
    isfinite(lb) && isfinite(ub) && return as(Real, lb, ub)
    isfinite(lb) && return as(Real, lb, TransformVariables.∞)
    isfinite(ub) && return as(Real, -TransformVariables.∞, ub)
    return asℝ
end

"""
    estimation_bounds(parametertype, prior_lb, prior_ub, lower, upper) -> (lb, ub)

The bounds of an estimated parameter: the prior's intersected with those given in the `.mod` file (NaN when
not given), these limited to [-1, 1] for a correlation (matlab/estimation/set_prior.m, `corrx` and `corrn`, and
dynare_estimation_init.m, Dynare 7.2).
"""
function estimation_bounds(parametertype, prior_lb, prior_ub, lower, upper)
    lower = isnan(lower) ? -Inf : lower
    upper = isnan(upper) ? Inf : upper
    if parametertype in (EstCorrShock, EstCorrMeasurement)
        lower = clamp(lower, -1.0, 1.0)
        upper = clamp(upper, -1.0, 1.0)
    end
    return max(prior_lb, lower), min(prior_ub, upper)
end

# MATLAB's name of the entry `p` of estimated_params in the messages of set_prior.m, and its rank in the
# order of the estimated parameters there
function matlab_prior_name(p, symboltable)
    haskey(p, "param") && return p["param"], 5
    haskey(p, "var") && return "stderr $(p["var"])", is_exogenous(p["var"], symboltable) ? 1 : 2
    return "corr $(p["var1"]), $(p["var2"])", is_exogenous(p["var1"], symboltable) ? 3 : 4
end

# The checks of set_prior.m that name all the parameters concerned: a zero standard deviation, and the
# inputs of uniform priors (uniform_specification.m)
function check_estimated_params_priors(context::Context, params)
    entries = map(params) do p
        name, rank = matlab_prior_name(p, context.symboltable)
        μ, σ, p3, p4 = (dynare_parse_eval(p[k], context) for k in ("mean", "std", "p3", "p4"))
        (name = name, rank = rank, shape = p["prior_distribution"], μ = μ, σ = σ, bounds = !isnan(p3) && !isnan(p4))
    end
    sort!(entries, by = e -> e.rank)
    names(f) = join([e.name for e in entries if f(e)], ", ")
    point = names(e -> e.σ == 0)
    isempty(point) ||
        error("Error in prior for $point: you cannot use a point prior in estimation. Either increase the prior standard deviation or fix the parameter completely.")
    both = names(e -> e.shape == 5 && e.bounds && !(isnan(e.μ) && isnan(e.σ)))
    isempty(both) ||
        error("uniform_specification: You defined lower and upper bounds for parameter $both. In this case, you need to leave mean and standard deviation empty.")
    infinite = names(e -> e.shape == 5 && !e.bounds && !(isfinite(e.μ) && isfinite(e.σ)))
    isempty(infinite) ||
        error("uniform_specification: Mean or standard deviation for parameter $infinite is not finite. Please check your prior specification.")
    return nothing
end
