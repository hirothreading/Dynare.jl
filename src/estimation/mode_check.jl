# The mode_check option of the estimation command: the log posterior kernel and the log likelihood
# kernel around the mode, one estimated parameter at a time, and their plots.
# Ported from matlab/estimation/mode_check.m (Dynare 7.2); the grid uses MATLAB's colon operator
# and union (matlab_colon, matlab_union below).

"""
    ModeCheckResults

The values that MATLAB's `mode_check.m` computes for its plots (Dynare 7.2; MATLAB saves them as
`mcheck` in `<model>/graphs/<model>_check_plot_data.mat`), one entry per estimated parameter, in
Dynare.jl's order of the estimated parameters (`names`, as [`get_parameter_names`](@ref) gives
them):

- `mode`: the point around which the parameters move (`mcheck.emode`);
- `grid[k]`: the values of parameter `k` (`mcheck.cross.<name>(:, 1)`), the other parameters at
  the mode;
- `log_posterior[k]`: the log posterior kernel (log likelihood + log prior) on the grid
  (`mcheck.cross.<name>(:, 2)`), `NaN` where the model can't be evaluated (MATLAB's
  `exit_flag = 0`: outside the bounds of the parameter, Blanchard-Kahn conditions not met, ...);
- `log_likelihood_kernel[k]`: the log likelihood on the grid plus the log prior at the mode
  (`mcheck.cross.<name>(:, 3)`, MATLAB's "log-lik kernel");
- the options `neighbourhood_size`, `symmetric_plots`, `number_of_points`.
"""
struct ModeCheckResults
    names::Vector{String}
    mode::Vector{Float64}
    grid::Vector{Vector{Float64}}
    log_posterior::Vector{Vector{Float64}}
    log_likelihood_kernel::Vector{Vector{Float64}}
    neighbourhood_size::Float64
    symmetric_plots::Bool
    number_of_points::Int
end

"""
    matlab_colon(a, d, b)

The points of MATLAB's range `a:d:b` (MATLAB documentation of the colon operator): `a`, `a + d`,
`a + 2d`, ... up to `b`, with the number of intervals rounded so that a point within rounding error
of `b` counts (tolerance `2 eps max(|a|, |b|)`), that last point being `b` itself. Empty when `d`
is 0 or has the wrong sign, `[NaN]` if an argument is not finite. Inner points may differ from
MATLAB's in the last bits.
"""
function matlab_colon(a::Real, d::Real, b::Real)
    a, d, b = Float64(a), Float64(d), Float64(b)
    (isfinite(a) && isfinite(d) && isfinite(b)) || return [NaN]
    (d == 0 || (a < b && d < 0) || (b < a && d > 0)) && return Float64[]
    tol = 2.0 * eps() * max(abs(a), abs(b))
    n = round((b - a) / d)
    sign(d) * (a + n * d - b) > tol && (n -= 1)
    v = [a + k * d for k in 0:Int(n)]
    abs(v[end] - b) <= tol && (v[end] = b)
    return v
end

# MATLAB's union of two numeric vectors: the sorted values without repetition (-0.0 and 0.0 are
# the same value)
function matlab_union(x::AbstractVector, y::AbstractVector)
    z = sort(vcat(x, y))
    out = Float64[]
    for v in z
        (isempty(out) || v != out[end]) && push!(out, v)
    end
    return out
end

"""
    mode_check_grid(x, lb, ub, p2, neighbourhood_size, symmetric_plots, number_of_points)

The grid of `mode_check.m` (Dynare 7.2) for a parameter at `x` with bounds `lb`, `ub` (the prior
bounds intersected with those of `estimated_params`) and prior standard deviation `p2`,
literally: a parameter equal to 0 or with an infinite bound takes the branch that uses `p2` (with
MATLAB's exchange of the two bounds and `-1e-6*huge_number = -10` for an infinite one).
"""
function mode_check_grid(x, lb, ub, p2, ll, symmetric_plots::Bool, number_of_points::Int)
    tolBounds = 1e-8
    huge_number = 1e7                      # options_.huge_number
    isinf(ll) && (symmetric_plots = false)
    m1 = false
    if x != 0 && !isinf(lb) && !isinf(ub)
        l1 = max(lb, (1 - sign(x) * ll) * x)
        l2 = min(ub, (1 + sign(x) * ll) * x)
    else
        # as MATLAB: the lower bound in upper_bound and the upper bound in lower_bound
        upper_bound = lb
        isinf(upper_bound) && (upper_bound = -1e-6 * huge_number)
        lower_bound = ub
        isinf(lower_bound) && (lower_bound = -1e-6 * huge_number)
        l1 = max(lower_bound, -p2)
        l2 = min(upper_bound, p2)
    end
    binding = abs(x - lb) < tolBounds || abs(x - ub) < tolBounds
    if symmetric_plots && !binding
        if l2 < (1 + ll) * x
            l1 = x - (l2 - x)
            m1 = true
        end
        if !m1 && (l1 > (1 - ll) * x) && (x + (x - l1) < ub)
            l2 = x + (x - l1)
        end
    end
    half = number_of_points / 2
    z1 = matlab_colon(l1, (x - l1) / half, x)
    z2 = matlab_colon(x, (l2 - x) / half, l2)
    return matlab_union(z1, z2)
end

# the standard deviation of a prior (MATLAB's bayestopt_.p2; Inf for an inverse gamma prior with
# an infinite standard deviation)
function prior_standard_deviation(d)
    v = try
        var(d)
    catch
        Inf
    end
    return isnan(v) ? Inf : sqrt(v)
end

"""
    mode_check(context, mode, observations, varobs; neighbourhood_size = 0.5,
               symmetric_plots = true, number_of_points = 20, display = true)

The estimation option `mode_check` (MATLAB: matlab/estimation/mode_check.m, Dynare 7.2): for
each estimated parameter in turn, the log posterior kernel and the log likelihood kernel on a
grid around `mode` (the other parameters at the mode), at the parameters' bounds (those of the mode
search, [`mode_search_bounds`](@ref)). The objective is the estimation's ([`newrat_objective`](@ref),
MATLAB's dsge_likelihood: a point outside the bounds or where the model can't be solved gives
`NaN`), and every evaluation starts its steady-state computation from the same point. The
parameters of `context` are set back to `mode` at the end. Returns a [`ModeCheckResults`](@ref).
"""
function mode_check(context::Context, mode::AbstractVector, observations, varobs; neighbourhood_size::Real = 0.5,
                    symmetric_plots::Bool = true, number_of_points::Integer = 20, display::Bool = true)
    ep = context.work.estimated_parameters
    xparam = collect(Float64, mode)
    npar = length(xparam)
    lb, ub = mode_search_bounds(context)
    f = newrat_objective(context, observations, varobs)
    value(x) = (fv = first(f(x)); isfinite(fv) ? fv : NaN)
    lnprior(x) = try
        logpriordensity(x, ep)
    catch
        -Inf
    end
    fval = value(xparam)
    display && @printf("\nMODE CHECK\n\nFval obtained by the optimization routine: %f\n", fval)
    dy = lnprior(xparam)
    grids = Vector{Vector{Float64}}(undef, npar)
    logpost = Vector{Vector{Float64}}(undef, npar)
    loglik = Vector{Vector{Float64}}(undef, npar)
    for k in 1:npar
        z = mode_check_grid(xparam[k], lb[k], ub[k], prior_standard_deviation(ep.prior[k]),
                            Float64(neighbourhood_size), symmetric_plots, Int(number_of_points))
        y1 = similar(z)
        y2 = similar(z)
        xx = copy(xparam)
        for (i, zi) in enumerate(z)
            xx[k] = zi
            y1[i] = value(xx)
            y2[i] = y1[i] + lnprior(xx) - dy
        end
        grids[k] = z
        logpost[k] = -y1
        loglik[k] = -y2
    end
    # back to the mode (the objective leaves the last point's parameters and solution)
    value(xparam)
    return ModeCheckResults(get_parameter_names(ep), xparam, grids, logpost, loglik, Float64(neighbourhood_size),
                            symmetric_plots && !isinf(neighbourhood_size), Int(number_of_points))
end

"""
    plot_mode_check(mc::ModeCheckResults; context = context, display = GRAPH_DISPLAY[])

The plots of `mode_check` (MATLAB's `<model>_CheckPlots<k>` figures): for each parameter the log
posterior kernel and the log likelihood kernel on its grid, a vertical line at the mode and red
dots at the bottom where the model can't be evaluated. Saved in `<model>/graphs/CheckPlots_<k>` in
each format of `formats` (the option `graph_format`: eps and fig are saved as PNG, none saves nothing).
"""
function plot_mode_check(mc::ModeCheckResults; context::Context = context, formats = ["eps"])
    path = joinpath(context.modfileinfo.modfilepath, "graphs")
    mkpath(path)
    npar = length(mc.names)
    (nbplt, nr, nc, lr, lc, nstar) = pltorg(npar)
    files = String[]
    for plt in 1:nbplt
        sp = [Plots.plot(showaxis = false, ticks = false, grid = false) for _ in 1:(nr * nc)]
        for j in 1:nr*nc
            k = (plt - 1) * nr * nc + j
            k > npar && break
            z = mc.grid[k]
            p = Plots.plot(z, mc.log_posterior[k], label = "log-post", title = mc.names[k], legend = (j == 1))
            Plots.plot!(p, z, mc.log_likelihood_kernel[k], label = "log-lik kernel")
            Plots.vline!(p, [mc.mode[k]], label = "", color = :cyan)
            bad = isnan.(mc.log_posterior[k])
            if any(bad) && any(!, bad)
                ymin = minimum(filter(!isnan, vcat(mc.log_posterior[k], mc.log_likelihood_kernel[k])))
                Plots.scatter!(p, z[bad], fill(ymin, count(bad)), color = :red, label = "")
            end
            sp[j] = p
        end
        pl = Plots.plot(sp..., layout = (nr, nc), size = (900, 900), plot_title = "Mode check plots")
        append!(files, save_estimation_graph(pl, joinpath(path, "CheckPlots_$(plt)"), formats))
    end
    return files
end
