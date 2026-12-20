"""
    dynare_hessian(f, x; gstep = [1e-2, 1.0], workers = nothing)

Hessian of the scalar function `f` at `x` by central finite differences, as MATLAB Dynare's
`hessian.m` computes it (Dynare 7.2; Abramowitz and Stegun, formulas 25.3.23 and 25.3.27). The
step of parameter `i` is `max(|x_i|, sqrt(gstep[1])) * eps^(1/6) * gstep[2]`, rounded to a
representable increment; `gstep` is MATLAB's `options_.gstep`. The function is evaluated in
MATLAB's order: `f(x)`, then `x ± h_i e_i` for each `i`, then the cross terms.

With `workers` (an [`FDWorkers`](@ref) whose objectives compute `f`, each on its own state), the
`1 + 2n + n(n-1)` evaluations, all independent, are made in parallel; the values are then combined
by the serial arithmetic, so the result is the serial one, bit for bit.

Ported from matlab/hessian.m (Dynare 7.2).
"""
function dynare_hessian(f, x::AbstractVector; gstep = [1e-2, 1.0], workers = nothing)
    n = length(x)
    x = collect(Float64, x)
    h1 = max.(abs.(x), sqrt(gstep[1])) .* eps()^(1 / 6) .* gstep[2]
    h_1 = copy(h1)
    h1 = (x .+ h1) .- x
    h_1 = x .- (x .- h_1)
    fd_parallel(workers, 1 + 2n + n * (n - 1)) && return dynare_hessian_parallel(x, h1, h_1, workers)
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
    dynare_hessian_points(x, h1, h_1)

The points at which [`dynare_hessian`](@ref) evaluates the function, in its (MATLAB's) order:
`x`; `x + h1[i] e_i` and `x - h_1[i] e_i` for each `i`; for each `i < j`, `x + h1[i] e_i + h_1[j] e_j`
and `x - h1[i] e_i - h_1[j] e_j`.
"""
function dynare_hessian_points(x, h1, h_1)
    n = length(x)
    points = [copy(x)]
    for i in 1:n
        xp = copy(x)
        xp[i] = x[i] + h1[i]
        xm = copy(x)
        xm[i] = x[i] - h_1[i]
        push!(points, xp, xm)
    end
    for i in 1:n, j in i+1:n
        xp = copy(x)
        xp[i] = x[i] + h1[i]
        xp[j] = x[j] + h_1[j]
        xm = copy(x)
        xm[i] = x[i] - h1[i]
        xm[j] = x[j] - h_1[j]
        push!(points, xp, xm)
    end
    return points
end

# dynare_hessian with the evaluations in parallel, then the serial arithmetic
function dynare_hessian_parallel(x, h1, h_1, workers)
    n = length(x)
    points = dynare_hessian_points(x, h1, h_1)
    values = zeros(length(points))
    logs = fd_run!(length(points), workers) do k, g
        values[k] = g(points[k])
    end
    fd_record!(workers, logs)
    f0 = values[1]
    f1 = values[2:2:2n]
    f_1 = values[3:2:2n+1]
    temp = f1 .+ f_1 .- f0
    H = zeros(n, n)
    k = 2n + 1
    for i in 1:n
        for j in 1:i-1
            H[i, j] = H[j, i]
        end
        H[i, i] = (f1[i] + f_1[i] - 2 * f0) / (h1[i] * h_1[i])
        for j in i+1:n
            fp = values[k+1]
            fm = values[k+2]
            k += 2
            H[i, j] = -(-fp - fm + temp[i] + temp[j]) / (2 * h1[i] * h_1[j])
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
