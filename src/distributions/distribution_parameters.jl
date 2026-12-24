using Printf
using Roots
using SpecialFunctions

# The messages are those of matlab/distributions/{beta,gamma}_specification.m (Dynare 7.2)
function beta_specification(μ, σ2; lb = 0, ub = 1, name = "")
    name1 = isempty(name) ? "" : "of $(name) "
    name2 = isempty(name) ? "" : " (for $(name))"
    μ < lb && error(@sprintf("The prior expectation (%f) %scannot be smaller than the lower bound of the Beta distribution (%f)!",
                             μ, name1, lb))
    μ > ub && error(@sprintf("The prior expectation (%f) %scannot be greater than the upper bound of the Beta distribution (%f)!",
                             μ, name1, ub))

    len = ub - lb

    μ = (μ - lb) / len
    σ2 = σ2 / (len * len)

    σ2 > (1 - μ) * μ &&
        error(@sprintf("Beta prior%s. Given the declared prior expectation, prior lower and upper bounds, the prior std. has to be smaller than %f.",
                       name2, sqrt((1 - μ) * μ)))

    α = (1 - μ) * μ * μ / σ2 - μ
    β = α * (1 / μ - 1)
    return α, β
end

function gamma_specification(μ, σ2; lb = 0, name = "")
    name1 = isempty(name) ? "" : "for $(name) "
    name2 = isempty(name) ? "" : " (for $(name))"
    μ < lb && error(@sprintf("The prior expectation (%f) %scannot be smaller than the lower bound of the Gamma distribution (%f)!",
                             μ, name1, lb))
    isinf(σ2) && error("The variance of the Gamma distribution has to be finite$(name2)!")
    μ = μ - lb
    θ = σ2 / μ
    α = μ / θ
    return α, θ
end

# The message MATLAB means: inverse_gamma_specification.m hands sprintf its arguments in the wrong order
function check_inverse_gamma_mean(μ, lb, type, name)
    name1 = isempty(name) ? "" : " for $(name)"
    μ <= lb && error(@sprintf("The prior mean%s (%f) must be above the lower bound (%f) of the Inverse Gamma (type %d) prior distribution!",
                              name1, μ, lb, type))
end

# matlab/distributions/ig1fun.m (Dynare 7.2)
ig1fun(ν, μ2, σ2) = log(2 * μ2) - log((σ2 + μ2) * (ν - 2)) + 2 * (loggamma(ν / 2) - loggamma((ν - 1) / 2))

"""
    inverse_gamma_1_specification(μ, σ2; lb = 0, name = "") -> (α, θ)

The parameters of the [`InverseGamma1`](@ref) distribution of `X` when `lb + X` has expectation `μ` and
variance `σ2`: `α = ν/2` and `θ = s/2` in MATLAB's parametrisation. Ported from
matlab/distributions/inverse_gamma_specification.m (Dynare 7.2, type 1), with its search of `ν`.
"""
function inverse_gamma_1_specification(μ, σ2; lb = 0, name = "")
    check_inverse_gamma_mean(μ, lb, 1, name)
    μ2 = (μ - lb) * (μ - lb)
    σ2 == Inf && return 1.0, μ2 / π      # ν = 2, s = 2μ²/π
    ν = sqrt(2 * (2 + μ2 / σ2))
    ν2 = 2 * ν
    ν1 = 2.0
    err = ig1fun(ν, μ2, σ2)
    err2 = ig1fun(ν2, μ2, σ2)
    if err2 > 0                          # too short an interval: shift it until it contains the root
        while ν2 < 1e12
            ν1 = ν2
            ν2 = ν2 * 2
            err2 = ig1fun(ν2, μ2, σ2)
            err2 < 0 && break
        end
        err2 > 0 &&
            error("inverse_gamma_specification:: Failed in finding an interval containing a sign change! You should check that the prior variance is not too small compared to the prior mean...")
    end
    while abs(ν2 / ν1 - 1) > 1e-14
        if err > 0
            ν1 = ν
            if ν < ν2
                ν = ν2
            else
                ν = 2 * ν
                ν2 = ν
            end
        else
            ν2 = ν
        end
        ν = (ν1 + ν2) / 2
        err = ig1fun(ν, μ2, σ2)
    end
    s = (σ2 + μ2) * (ν - 2)
    m = μ - lb
    (abs(log(m) - log(sqrt(s / 2)) - loggamma((ν - 1) / 2) + loggamma(ν / 2)) > 1e-7 ||
     !(abs(sqrt(σ2) - sqrt(max(s / (ν - 2) - m * m, 0))) <= 1e-7)) &&
        error("inverse_gamma_specification:: Failed in solving for the hyperparameters!")
    return ν / 2, s / 2
end

"""
    inverse_gamma_2_specification(μ, σ2; lb = 0, name = "") -> (α, θ)

The parameters of the inverse gamma prior of type 2 with declared expectation `μ`, variance `σ2` and lower
bound `lb`: `α = ν/2`, `θ = s/2` in MATLAB's parametrisation. Ported from
matlab/distributions/inverse_gamma_specification.m (Dynare 7.2, type 2), with its error: `s` is computed from `μ`
instead of `μ - lb`, so that with `lb != 0` the expectation of the prior is `lb + μ` and not `μ`.
"""
function inverse_gamma_2_specification(μ, σ2; lb = 0, name = "")
    check_inverse_gamma_mean(μ, lb, 2, name)
    μ2 = (μ - lb) * (μ - lb)
    α = 2 + μ2 / σ2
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
