"""
    dynare_hessian(f, x; gstep = [1e-2, 1.0])

Hessian of the scalar function `f` at `x` by central finite differences, as MATLAB Dynare's
`hessian.m` computes it (Dynare 7.2; Abramowitz and Stegun, formulas 25.3.23 and 25.3.27). The
step of parameter `i` is `max(|x_i|, sqrt(gstep[1])) * eps^(1/6) * gstep[2]`, rounded to a
representable increment; `gstep` is MATLAB's `options_.gstep`. The function is evaluated in
MATLAB's order: `f(x)`, then `x ± h_i e_i` for each `i`, then the cross terms.

Ported from matlab/hessian.m (Dynare 7.2).
"""
function dynare_hessian(f, x::AbstractVector; gstep = [1e-2, 1.0])
    n = length(x)
    x = collect(Float64, x)
    h1 = max.(abs.(x), sqrt(gstep[1])) .* eps()^(1 / 6) .* gstep[2]
    h_1 = copy(h1)
    h1 = (x .+ h1) .- x
    h_1 = x .- (x .- h_1)
    xh1 = copy(x)
    f0 = f(x)
    f1 = zeros(n)
    f_1 = zeros(n)
    for i in 1:n
        xh1[i] = x[i] + h1[i]
        f1[i] = f(xh1)
        xh1[i] = x[i] - h_1[i]
        f_1[i] = f(xh1)
        xh1[i] = x[i]
    end
    xh_1 = copy(xh1)
    temp = f1 .+ f_1 .- f0
    H = zeros(n, n)
    for i in 1:n
        for j in 1:i-1
            H[i, j] = H[j, i]
        end
        H[i, i] = (f1[i] + f_1[i] - 2 * f0) / (h1[i] * h_1[i])
        for j in i+1:n
            xh1[i] = x[i] + h1[i]
            xh1[j] = x[j] + h_1[j]
            xh_1[i] = x[i] - h1[i]
            xh_1[j] = x[j] - h_1[j]
            H[i, j] = -(-f(xh1) - f(xh_1) + temp[i] + temp[j]) / (2 * h1[i] * h_1[j])
            xh1[i] = x[i]
            xh1[j] = x[j]
            xh_1[i] = x[i]
            xh_1[j] = x[j]
        end
    end
    return H
end

"""
    dynare_inverse_hessian(hh)

The inverse of the Hessian `hh` as MATLAB Dynare computes it after the mode search
(matlab/estimation/dynare_estimation_1.m, Dynare 7.2): `inv(hh ./ (hsd*hsd')) ./ (hsd*hsd')`
with `hsd = sqrt.(diag(hh))`, a rescaling that improves the conditioning.
"""
function dynare_inverse_hessian(hh)
    hsd = sqrt.(diag(hh))
    return inv(hh ./ (hsd * hsd')) ./ (hsd * hsd')
end

"""
    laplace_approximation(invhess, fval)

Laplace approximation of the log marginal data density at the posterior mode, from the inverse
Hessian `invhess` and `fval`, minus the log posterior kernel at the mode; `NaN` if `invhess` isn't
positive definite (matlab/estimation/dynare_estimation_1.m, Dynare 7.2).
"""
function laplace_approximation(invhess, fval)
    n = size(invhess, 1)
    # MATLAB's ispd: chol of the upper triangle
    all(isfinite, invhess) && isposdef(Symmetric(Matrix{Float64}(invhess), :U)) || return NaN
    stdh = sqrt.(diag(invhess))
    log_det_invhess = log(det(invhess ./ (stdh * stdh'))) + 2 * sum(log.(stdh))
    return 0.5 * n * log(2π) + 0.5 * log_det_invhess - fval
end
