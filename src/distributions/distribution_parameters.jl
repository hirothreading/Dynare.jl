using Printf
using Roots
using SpecialFunctions

function beta_specification(μ, σ2; lb = 0, ub = 1, name = "")

    if μ < lb
        error(
            "Prior for $(name): the expectation $(μ) cannot be smaller than $(lb), the lower bound of the Beta distribution!",
        )
    end

    if μ > ub
        error(
            "Prior for $(name): the expectation $(μ) cannot be greater than $(ub), the upper bound of the Beta distribution!",
        )
    end

    len = ub - lb

    μ = (μ - lb) / len
    σ2 = σ2 / (len * len)

    if σ2 > (1 - μ) * μ
        error(
            "Beta prior for $(name): given the declared prior expectation, prior lower and upper bounds, the prior std. has to be smaller than $(sqrt((1-μ)*μ))!",
        )
    end

    α = (1 - μ) * μ * μ / σ2 - μ
    β = α * (1 / μ - 1)
    return α, β
end

function gamma_specification(μ, σ2)
    θ = σ2 / μ
    α = μ / θ
    return α, θ
end

function inverse_gamma_1_specification(μ, σ2)
    μ2 = μ * μ
    if σ2 == Inf
        # Infinite variance: nu = 2 and s = 2*mu^2/pi, i.e. α = nu/2 = 1 and θ = s/2.
        # Ported from matlab/distributions/inverse_gamma_specification.m (Dynare 7.2).
        # With α = 1 the mean is sqrt(θ)*Γ(1/2)/Γ(1) = sqrt(π*θ), so θ = μ²/π.
        α = 1
        θ = μ2/π
    else
        f(x) = log(x - 1) + log(σ2 + μ2) - log(μ2) - 2*(loggamma(x) - loggamma(x - 0.5))
        α = find_zero(f, (1, 100))
        θ = (α - 1) * (σ2 + μ2)
    end
    return α, θ
end

function inverse_gamma_2_specification(μ, σ2)
    μ2 = μ * μ
    if σ2 == Inf
        α = 2
    else    
        α = 2 + μ2 / σ2
    end 
    θ = (α - 1) * μ
    return α, θ
end


function uniform_specification(μ, σ2)
    b = sqrt(12 * σ2) / 2 + μ
    a = 2 * μ - b
    return a, b
end

"""
    weibull_specification(μ, σ2; lb = 0, name = "")

Shape `k` and scale `λ` of the Weibull distribution with expectation `μ` and variance `σ2`,
shifted by the lower bound `lb` (the distribution of `lb + X`, `X ~ Weibull(k, λ)`).
Ported from matlab/distributions/weibull_specification.m (Dynare 7.2): `k` solves, in logs,

    log Γ(1 + 2/k) - 2 log Γ(1 + 1/k) = log(1 + σ2/(μ - lb)²)

and `λ = (μ - lb)/Γ(1 + 1/k)`. The left side decreases from +∞ to 0 on k > 0, so the root is unique.
MATLAB searches it with `fminbnd` on [1e-9, 100] and `fzero` from there; here it is bracketed by
[1e-9, 100], the upper end doubled while the residual is positive (a root above 100 for a
coefficient of variation below about 1.3%), and found by bisection (Roots.jl). Where MATLAB's
`fzero` converges it gives the same root. For a tiny coefficient of variation (1e-4 in the parity
test) MATLAB's `fzero` leaves k > 0 and returns a negative shape, which is no Weibull distribution:
here the positive root is returned. When `log(1 + σ2/(μ - lb)²)` rounds to 0 there is no root and
`(NaN, NaN)` is returned (MATLAB returns NaN when `fzero` fails); the callers raise an error.
"""
function weibull_specification(μ, σ2; lb = 0, name = "")
    name1 = isempty(name) ? "" : "for $(name) "
    name2 = isempty(name) ? "" : " (for $(name))"
    if μ < lb
        error(@sprintf("The prior expectation (%f) %scannot be smaller than the lower bound of the Weibull distribution (%f)!",
                       μ, name1, lb))
    end
    if isinf(σ2)
        # MATLAB's message says "Gamma distribution" here
        error("The variance of the Weibull distribution has to be finite$(name2)!")
    end
    m = μ - lb
    m2 = m * m
    c = log(1 + σ2 / m2)
    c > 0 || return NaN, NaN
    f(k) = loggamma(1 + 2 / k) - 2 * loggamma(1 + 1 / k) - c
    lo = 1e-9
    hi = 100.0
    while f(hi) > 0
        hi *= 2
        hi > 1e300 && return NaN, NaN
    end
    f(lo) > 0 || return NaN, NaN
    shape = Roots.find_zero(f, (lo, hi), Roots.Bisection())
    scale = m / gamma(1 + 1 / shape)
    return shape, scale
end
