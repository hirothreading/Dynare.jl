# The graphs of the estimation command and the numbers behind them: prior densities (plot_priors),
# posterior densities (oo_.posterior_density, oo_.prior_density, PlotPosteriorDistributions), the
# graphs of the classical smoother at the end of the estimation, trace plots and autocorrelations of
# the MCMC draws (trace_plot, generate_trace_plots, mh_autocorrelation_function).
#
# Ported from Dynare 7.2 (Dynare Team, GPL-3+): matlab/estimation/plot_priors.m,
# estimation/draw_prior_density.m, pltorg.m, estimation/PlotPosteriorDistributions.m,
# estimation/GetPosteriorParametersStatistics.m and estimation/posterior_moments.m (the density),
# kernel_density_estimate.m, mh_optimal_bandwidth.m, kalman/plot_classical_smoother_results.m (called by
# kalman/save_display_classical_smoother_results.m), estimation/trace_plot.m,
# estimation/generate_trace_plots.m, estimation/mh_autocorrelation_function.m, sample_autocovariance.m,
# name2index.m, get_the_name.m, dyn_saveas.m.
#
# Files: `<model>/graphs/<Name>_<k>.<ext>` as the other Dynare.jl graphs (MATLAB:
# `<model>/graphs/<model>_<Name><k>.<format>`); `TracePlot_<name>_blck_<chains>` and
# `MH_Autocorrelation_<name>` as MATLAB's. MATLAB's graph formats eps and fig are saved as PNG, pdf as
# PDF, none saves nothing (graphs are still drawn and displayed).

#
# Utilities
#

"""
    matlab_pltorg(number) -> (nbplt, nr, nc, lr, lc, nstar)

MATLAB's pltorg.m (Dynare 7.2): the number of figures `nbplt` of at most `nstar = 9` panels for
`number` panels, the rows and columns `nr`, `nc` of each figure (fewer than 3 × 3 for 9 panels or
fewer) and those of the last figure `lr`, `lc` (0 for 9 panels or fewer; `nr`, `nc` when `number` is
a multiple of 9). Unlike [`pltorg`](@ref), `nstar` is always 9.
"""
function matlab_pltorg(number::Integer)
    nstar = 9
    small = ((1, 1), (2, 1), (3, 1), (2, 2), (3, 2), (3, 2), (3, 3), (3, 3), (3, 3))
    number < 1 && return (0, 0, 0, 0, 0, nstar)
    if number <= 9
        nr, nc = small[number]
        return (1, nr, nc, 0, 0, nstar)
    end
    if number % nstar == 0
        return (number ÷ nstar, 3, 3, 3, 3, nstar)
    end
    nbplt = cld(number, nstar)
    lr, lc = small[number - (nbplt - 1) * nstar]
    return (nbplt, 3, 3, lr, lc, nstar)
end

"""
    matlab_linspace(a, b, n)

MATLAB's `linspace(a, b, n)`: `a + (0:n-1) * (b - a) / (n - 1)`, the end points exactly `a` and
`b`.
"""
function matlab_linspace(a::Real, b::Real, n::Integer)
    n1 = n - 1
    y = [a + k * (b - a) / n1 for k in 0:n1]
    if a == b
        fill!(y, a)
    else
        y[1] = a
        y[end] = b
    end
    return y
end

"""
    graph_file_extensions(formats)

The file extensions Dynare.jl writes for MATLAB's `graph_format` values: `eps` and `fig` as `png`,
`pdf` as `pdf`, nothing for `none` (as MATLAB's dyn_saveas.m, which saves nothing then).
"""
graph_file_extensions(formats) = unique([f in ("eps", "fig") ? "png" : f for f in formats if f != "none"])

# saves the figure `pl` as `<base>.<ext>` for each format, displays it unless display is off;
# returns the files written
function save_estimation_graph(pl, base::AbstractString, formats)
    files = String[]
    for ext in graph_file_extensions(formats)
        file = "$(base).$(ext)"
        Plots.savefig(pl, file)
        push!(files, file)
    end
    graph_display(pl)
    return files
end

blank_panel() = Plots.plot(showaxis = false, ticks = false, grid = false, legend = false)

estimation_graph_path(context::Context) = mkpath(joinpath(context.modfileinfo.modfilepath, "graphs"))

# the graph formats of the last estimation command (MATLAB's options_.graph_format, which persists),
# for trace_plot and mh_autocorrelation_function
estimation_graph_formats(context::Context) = get(context.workspaces, :estimation_graph_formats, ["eps"])

"""
    estimation_graph_setup!(context, options)

At the start of an estimation command: the options that [`trace_plot`](@ref) and
[`mh_autocorrelation_function`](@ref) use afterwards (MATLAB's `options_.graph_format`,
`options_.mh_drop`, which persist), and no trace plot or autocorrelation results yet.
"""
function estimation_graph_setup!(context::Context, options)
    context.workspaces[:estimation_graph_formats] = copy(options.graph_format)
    context.workspaces[:mh_drop] = options.mcmc_drop
    context.workspaces[:trace_plots] = TracePlotResults[]
    context.workspaces[:mh_autocorrelations] = MHAutocorrelationResults[]
    for key in (:posterior_densities, :smoother_graphs, :prior_densities, :posterior_irf_graphs,
                :posterior_smoother_graphs)
        delete!(context.workspaces, key)
    end
    # the graph options of the forecast option (posterior_graphs2.jl), and MATLAB's options_.nograph,
    # nodisplay and graph_format for the commands after this one
    context.workspaces[:estimation_graph_options] = (nograph = options.nograph, nodisplay = options.nodisplay,
                                                     graph_format = copy(options.graph_format))
    record_graph_options!(context, options)
    return nothing
end

# MATLAB's get_the_name.m (TeX = 0): SE_<shock>, SE_EOBS_<variable>, CC_<shock>_<shock>,
# CC_EOBS_<variable>_<variable>, the parameter's name
function matlab_plot_name(ep::EstimatedParameters, k::Integer)
    t = ep.parametertype[k]
    name = ep.name[k]
    t in (EstSDShock, EstVarShock) && return "SE_$name"
    t in (EstSDMeasurement, EstVarMeasurement) && return "SE_EOBS_$name"
    t == EstCorrShock && return "CC_$(name[1])_$(name[2])"
    t == EstCorrMeasurement && return "CC_EOBS_$(name[1])_$(name[2])"
    return String(name)
end

#
# Prior densities
#

"""
    prior_hyperparameters(ep, k) -> (pshape, p3, p4, p6, p7)

MATLAB's prior description of estimated parameter `k` (`bayestopt_.pshape`, `p3`, `p4`, `p6`,
`p7`, Dynare 7.2's set_prior.m) recovered from Dynare.jl's prior: beta (1; `p6`, `p7` the two
shapes on [`p3`, `p4`], by default [0, 1]), gamma (2; shape, scale), normal (3; mean, standard
deviation; `p3`, `p4` the bounds of the prior, ±Inf when not given), inverse gamma 1 (4; `s`, `ν`),
uniform (5; the bounds), inverse gamma 2 (6; `s`, `ν`), Weibull (8; shape, scale); `p3` is the lower
bound (by default 0) and `p4` is `Inf` for the gamma, inverse gamma and Weibull priors (MATLAB keeps a `p4`
given there and ignores it).
"""
function prior_hyperparameters(ep::EstimatedParameters, k::Integer)
    d = ep.prior[k]
    shift = 0.0
    upper = 1.0                                       # of a beta prior
    if d isa GeneralizedPrior
        shift, upper = d.lb, d.ub
        d = d.ρ
    elseif hasproperty(d, :ρ) && hasproperty(d, :μ)      # a shifted distribution (Weibull + p3)
        d.σ == 1 || error("draw_prior_density: unsupported scaled prior for $(matlab_plot_name(ep, k))")
        shift = Float64(d.μ)
        d = d.ρ
    end
    if d isa Beta
        a, b = params(d)
        return (1, shift, upper, Float64(a), Float64(b))
    elseif d isa Gamma
        a, θ = params(d)
        return (2, shift, Inf, Float64(a), Float64(θ))
    elseif d isa Normal
        μ, σ = params(d)
        # the bounds of estimated_params (priors set with prior! have none)
        p3 = k <= length(ep.prior_lower_bound) ? ep.prior_lower_bound[k] : -Inf
        p4 = k <= length(ep.prior_upper_bound) ? ep.prior_upper_bound[k] : Inf
        return (3, p3, p4, Float64(μ), Float64(σ))
    elseif d isa InverseGamma1
        α, θ = params(d)
        return (4, shift, Inf, 2 * Float64(θ), 2 * Float64(α))
    elseif d isa Uniform
        a, b = params(d)
        return (5, Float64(a), Float64(b), Float64(a), Float64(b))
    elseif d isa InverseGamma
        α, θ = params(d)
        return (6, shift, Inf, 2 * Float64(θ), 2 * Float64(α))
    elseif d isa Weibull
        α, θ = params(d)
        return (8, shift, Inf, Float64(α), Float64(θ))
    end
    error("draw_prior_density: unknown distribution shape (index $k, type $(typeof(d)))")
end

"""
    draw_prior_density(ep, k; steps = 200) -> (x, f)

The prior density of estimated parameter `k` on the grid MATLAB plots (ported from
matlab/estimation/draw_prior_density.m, Dynare 7.2): `steps` points (MATLAB: 200) between the
quantiles `1e-3` and `1 - 1e-3` (beta, gamma, normal, Weibull; the normal's grid within its bounds
`p3`, `p4`), between the quantiles `1e-2` and `1 - 1e-2` of the gamma distribution behind an inverse
gamma, or between the bounds of a uniform prior. As MATLAB, where the density is largest at an end
of the grid, the values above 10 are `NaN`. The normal density is not rescaled for its bounds.
"""
function draw_prior_density(ep::EstimatedParameters, k::Integer; steps::Integer = 200)
    truncprior = 1e-3
    pshape, p3, p4, p6, p7 = prior_hyperparameters(ep, k)
    if pshape == 1
        infbound = quantile(Beta(p6, p7), truncprior) * (p4 - p3) + p3
        supbound = quantile(Beta(p6, p7), 1 - truncprior) * (p4 - p3) + p3
        x = matlab_linspace(infbound, supbound, steps)
        f = [pdf(Beta(p6, p7), (v - p3) / (p4 - p3)) / (p4 - p3) for v in x]
    elseif pshape == 2
        infbound = quantile(Gamma(p6, p7), truncprior) + p3
        supbound = quantile(Gamma(p6, p7), 1 - truncprior) + p3
        x = matlab_linspace(infbound, supbound, steps)
        f = [pdf(Gamma(p6, p7), v - p3) for v in x]
    elseif pshape == 3
        infbound = max(p3, quantile(Normal(p6, p7), truncprior))
        supbound = min(p4, quantile(Normal(p6, p7), 1 - truncprior))
        x = matlab_linspace(infbound, supbound, steps)
        f = [pdf(Normal(p6, p7), v) for v in x]
    elseif pshape == 4
        infbound = 1 / sqrt(quantile(Gamma(p7 / 2, 2 / p6), 1 - 10 * truncprior)) + p3
        supbound = 1 / sqrt(quantile(Gamma(p7 / 2, 2 / p6), 10 * truncprior)) + p3
        x = matlab_linspace(infbound, supbound, steps)
        # lpdfig1.m
        f = [exp(log(2) - loggamma(p7 / 2) - (p7 / 2) * log(2 / p6) - (p7 + 1) * log(v - p3) - 0.5 * p6 / (v - p3)^2)
             for v in x]
    elseif pshape == 5
        x = matlab_linspace(p6, p7, steps)
        f = fill(1 / (p7 - p6), steps)
    elseif pshape == 6
        infbound = 1 / quantile(Gamma(p7 / 2, 2 / p6), 1 - 10 * truncprior) + p3
        supbound = 1 / quantile(Gamma(p7 / 2, 2 / p6), 10 * truncprior) + p3
        x = matlab_linspace(infbound, supbound, steps)
        # lpdfig2.m
        f = [exp(-loggamma(p7 / 2) - (p7 / 2) * log(2 / p6) - 0.5 * (p7 + 2) * log(v - p3) - 0.5 * p6 / (v - p3))
             for v in x]
    else    # pshape == 8, Weibull: wblinv(p, scale, shape) = scale (-log(1 - p))^(1/shape)
        infbound = p3 + p7 * (-log(1 - truncprior))^(1 / p6)
        supbound = p3 + p7 * (-log(1 - (1 - truncprior)))^(1 / p6)
        x = matlab_linspace(infbound, supbound, steps)
        # lpdfgweibull.m
        f = [v > p3 ? exp(log(p6) - p6 * log(p7) + (p6 - 1) * log(v - p3) - ((v - p3) / p7)^p6) : 0.0 for v in x]
    end
    if pshape != 5
        k1 = argmax(f)
        if k1 == 1 || k1 == length(f)
            f[f .> 10] .= NaN
        end
    end
    return x, f
end

"""
    PriorDensityResults

The prior densities plotted by `plot_priors` (estimation option `plot_priors`, MATLAB's
plot_priors.m): for each estimated parameter (Dynare.jl's order), its MATLAB name `names[k]`
(get_the_name.m: `SE_<shock>`, `SE_EOBS_<variable>`, the parameter's name...) and the grid `x[k]` and
density `density[k]` of [`draw_prior_density`](@ref); `files` the graph files written.
"""
struct PriorDensityResults
    names::Vector{String}
    x::Vector{Vector{Float64}}
    density::Vector{Vector{Float64}}
    files::Vector{String}
end

"""
    prior_density_results(context = context)

The prior densities of the last [`plot_priors`](@ref) ([`PriorDensityResults`](@ref)), `nothing` if
it hasn't run.
"""
prior_density_results(context::Context = context) = get(context.workspaces, :prior_densities, nothing)

"""
    plot_priors(; context = context, n_points = 200, formats = ["eps"])

Plots the prior density of each estimated parameter (ported from matlab/estimation/plot_priors.m,
Dynare 7.2): the densities of [`draw_prior_density`](@ref) on `n_points` points (MATLAB: 200), nine
panels per figure in MATLAB's order of the estimated parameters (shocks' standard deviations first,
see [`matlab_pltorg`](@ref)), saved in `<model>/graphs/Priors_<k>.<ext>` for each of MATLAB's
`graph_format` values `formats` (eps and fig saved as PNG). The `estimation` command calls it unless
`nograph` or `plot_priors = 0`. Returns a [`PriorDensityResults`](@ref), also stored in
`context.workspaces` ([`prior_density_results`](@ref)).
"""
function plot_priors(; context::Context = context, n_points::Integer = 200, formats = ["eps"])
    ep = context.work.estimated_parameters
    npar = length(ep)
    npar > 0 || error("plot_priors: there is no estimated parameter with a prior")
    names = [matlab_plot_name(ep, k) for k in 1:npar]
    grid = [draw_prior_density(ep, k; steps = n_points) for k in 1:npar]
    perm = matlab_parameter_order(ep)
    nbplt, nr, nc, _, _, nstar = matlab_pltorg(npar)
    path = estimation_graph_path(context)
    files = String[]
    for plt in 1:nbplt
        sp = [blank_panel() for _ in 1:(nr * nc)]
        for index in 1:min(nstar, npar - (plt - 1) * nstar)
            k = perm[(plt - 1) * nstar + index]
            sp[index] = Plots.plot(grid[k][1], grid[k][2], color = "#B3B3B3", linewidth = 2,
                                   title = names[k], legend = false, titlefontsize = 9)
        end
        pl = Plots.plot(sp..., layout = (nr, nc), size = (900, 900), plot_title = "Priors")
        append!(files, save_estimation_graph(pl, joinpath(path, "Priors_$(plt)"), formats))
    end
    r = PriorDensityResults(names, [g[1] for g in grid], [g[2] for g in grid], files)
    context.workspaces[:prior_densities] = r
    return r
end

#
# Posterior densities
#

# the kernels of kernel_density_estimate.m and mh_optimal_bandwidth.m
function density_kernel(kernel_function::AbstractString)
    k = lowercase(kernel_function)
    k == "gaussian" && return x -> exp(-0.5 * x^2) / sqrt(2π)
    k == "uniform" && return x -> 0.5 * (abs(x) <= 1)
    k == "triangle" && return x -> (1 - abs(x)) * (abs(x) <= 1)
    k == "epanechnikov" && return x -> 0.75 * (1 - x^2) * (abs(x) <= 1)
    k == "quartic" && return x -> 0.9375 * (1 - x^2)^2 * (abs(x) <= 1)
    k == "triweight" && return x -> 1.09375 * (1 - x^2)^3 * (abs(x) <= 1)
    k == "cosinus" && return x -> (π / 4) * cos((π / 2) * x) * (abs(x) <= 1)
    error("mh_optimal_bandwidth:: This kernel function is not yet implemented in Dynare!")
end

# correction_for_repeated_draws of mh_optimal_bandwidth.m (on sorted draws: the ties)
function correction_for_repeated_draws(draws::AbstractVector, n::Integer)
    correction = 0.0
    for i in 1:n
        j = i
        while j <= n && (draws[j] - draws[i]) < 2 * eps()
            j += 1
        end
        correction += 2 * (j - i) - 1
    end
    return correction / n
end

"""
    mh_optimal_bandwidth(data, number_of_draws, bandwidth = 0, kernel_function = "gaussian")

The bandwidth of the kernel density estimate of the (sorted) draws `data` (ported from
matlab/mh_optimal_bandwidth.m, Dynare 7.2): `bandwidth = 0`, Silverman's rule of thumb, and `-1`,
Sheather and Jones' plug-in estimate (gaussian, triweight and cosinus kernels), each corrected for
repeated draws (MCMC draws repeat when proposals are rejected). `bandwidth = -2` raises an error, as
in MATLAB (where the code reads an undefined `n`); so does a plug-in bandwidth that would be complex
(MATLAB goes on with a complex number).
"""
function mh_optimal_bandwidth(data::AbstractVector, number_of_draws::Integer, bandwidth::Real = 0,
                              kernel_function::AbstractString = "gaussian")
    kf = lowercase(kernel_function)
    mu02, mu21 = kf == "gaussian" ? (1 / (2 * sqrt(π)), 1.0) :
                 kf == "uniform" ? (0.5, 1 / 3) :
                 kf == "triangle" ? (2 / 3, 1 / 6) :
                 kf == "epanechnikov" ? (3 / 5, 1 / 5) :
                 kf == "quartic" ? (15 / 21, 1 / 7) :
                 kf == "triweight" ? (350 / 429, 1 / 9) :
                 kf == "cosinus" ? (π^2 / 16, (π^2 - 8) / π^2) :
                 error("mh_optimal_bandwidth:: This kernel function is not yet implemented in Dynare!")
    n = number_of_draws
    correction = bandwidth in (0, -1) ? correction_for_repeated_draws(data, n) : 0.0
    sigma = std(data)
    if bandwidth == 0
        h = 2 * sigma * (sqrt(π) * mu02 / (12 * mu21^2 * n))^(1 / 5)
        return h * correction^(1 / 5)
    elseif bandwidth == -1
        # MATLAB tests the kernel with strcmp (case-sensitive) here
        kernel_function in ("uniform", "triangle", "epanechnikov", "quartic") &&
            error("I can't compute the optimal bandwidth with this kernel...Try the gaussian, triweight or cosinus kernels.")
        if kf == "gaussian"
            k4 = x -> (3 * exp(-0.5 * x^2) - 6 * x^2 * exp(-0.5 * x^2) + x^4 * exp(-0.5 * x^2)) / sqrt(2π)
            k6 = x -> (-15 * exp(-0.5 * x^2) + 45 * x^2 * exp(-0.5 * x^2) - 15 * x^4 * exp(-0.5 * x^2) +
                       x^6 * exp(-0.5 * x^2)) / sqrt(2π)
        elseif kf == "triweight"
            k4 = x -> (-1575 / 4 * x^2 + 315 / 4) * (abs(x) <= 1)
            k6 = x -> (-1575 / 2) * (abs(x) <= 1)
        elseif kf == "cosinus"
            k4 = x -> (1 / 64 * cos(π * x / 2) * π^5) * (abs(x) <= 1)
            k6 = x -> (-1 / 256 * cos(π * x / 2) * π^7) * (abs(x) <= 1)
        else
            # a kernel without derivatives, named in another case ('Uniform'): MATLAB fails on the
            # undefined k6 (DYNARE_BUGS.md #791)
            error("mh_optimal_bandwidth:: the plug-in bandwidth of the $(kernel_function) kernel is not defined (MATLAB: 'k6' undefined)")
        end
        Itilda4 = 8 * 7 * 6 * 5 / (((2 * sigma)^9) * sqrt(π))
        g3 = abs(2 * correction * k6(0) / (mu21 * Itilda4 * n))^(1 / 9)
        Ihat3 = 0.0
        for i in 1:n
            Ihat3 += sum(k6((data[i] - d) / g3) for d in view(data, 1:n))
        end
        Ihat3 = -Ihat3 / ((n^2) * g3^7)
        g2 = abs(2 * correction * k4(0) / (mu21 * Ihat3 * n))^(1 / 7)
        Ihat2 = 0.0
        for i in 1:n
            Ihat2 += sum(k4((data[i] - d) / g2) for d in view(data, 1:n))
        end
        Ihat2 = Ihat2 / ((n^2) * g2^5)
        z = correction * mu02 / (n * Ihat2 * mu21^2)
        z >= 0 || error("mh_optimal_bandwidth:: the plug-in bandwidth is complex (MATLAB goes on with a complex bandwidth, DYNARE_BUGS.md #795)")
        return z^(1 / 5)
    elseif bandwidth == -2
        error("mh_optimal_bandwidth:: bandwidth = -2 fails in MATLAB Dynare 7.2 ('n' undefined, DYNARE_BUGS.md #790)")
    end
    error("mh_optimal_bandwidth:: Parameter bandwidth must be equal to 0, -1 or -2.")
end

"""
    kernel_density_estimate(data, number_of_grid_points, number_of_draws, bandwidth, kernel_function)
        -> (abscissa, density)

The kernel density estimate of the draws `data` (ported from matlab/kernel_density_estimate.m,
Dynare 7.2): the draws binned linearly on `number_of_grid_points` points (a power of 2) between
`min - range/3` and `max + range/3`, convolved with the kernel. MATLAB computes the circular
convolution with FFTs; here it is computed directly (the same sums, without FFT rounding).
"""
function kernel_density_estimate(data::AbstractVector, number_of_grid_points::Integer, number_of_draws::Integer,
                                 bandwidth::Real, kernel_function::AbstractString)
    N = number_of_grid_points
    test = log(N) / log(2)
    abs(test - round(test)) > 1e-12 && error("kernel_density_estimate:: The number of grid points must be a power of 2.")
    kernel = density_kernel(kernel_function)
    lower_bound = minimum(data) - (maximum(data) - minimum(data)) / 3
    upper_bound = maximum(data) + (maximum(data) - minimum(data)) / 3
    abscissa = matlab_linspace(lower_bound, upper_bound, N)
    inc = abscissa[2] - abscissa[1]
    xi = zeros(N)
    for i in 1:number_of_draws
        xa = (data[i] - lower_bound) / (upper_bound - lower_bound) * N
        indx = floor(Int, xa)
        temp = xa - indx
        xi[indx+1] += 1 - temp
        xi[indx+2] += temp
    end
    # the kernel at the lags -N, ..., N-1 (times inc), normalised as MATLAB
    kk = [kernel(l * inc / bandwidth) for l in -N:N-1]
    kk ./= sum(kk) * inc * number_of_draws
    # f[m] = sum_j kk(lag m - j) xi[j]: the first N terms of MATLAB's circular convolution of
    # fftshift(kk) with [xi; zeros(N)] (lags within ±(N-1): no wrap-around)
    f = zeros(N)
    for m in 1:N
        s = 0.0
        for j in 1:N
            s += kk[(m - j) + N + 1] * xi[j]
        end
        f[m] = s
    end
    return abscissa, f
end

"""
    posterior_kernel_density(draws; gridpoints = 512, bandwidth = 0, kernel_function = "gaussian")
        -> (density, h)

The density field of matlab/estimation/posterior_moments.m (Dynare 7.2) for the draws of one
parameter: the draws sorted, the bandwidth `h` of [`mh_optimal_bandwidth`](@ref), the
[`kernel_density_estimate`](@ref) as a `gridpoints × 2` matrix `[abscissa density]`; `NaN`
(and `h = NaN`) when the variance of the draws is at most 1e-12. GetPosteriorParametersStatistics.m
calls it with the defaults (512 points, rule-of-thumb bandwidth, gaussian kernel).
"""
function posterior_kernel_density(draws::AbstractVector; gridpoints::Integer = 512, bandwidth::Real = 0,
                                  kernel_function::AbstractString = "gaussian")
    xx = sort(collect(Float64, draws))
    n = length(xx)
    var(xx) > 1e-12 || return fill(NaN, gridpoints, 2), NaN
    h = mh_optimal_bandwidth(xx, n, bandwidth, kernel_function)
    x, f = kernel_density_estimate(xx, gridpoints, n, h, kernel_function)
    return hcat(x, f), h
end

"""
    PosteriorDensityResults

The posterior densities of the estimated parameters after an MCMC (MATLAB: `oo_.posterior_density`,
set by GetPosteriorParametersStatistics.m whatever `nograph`, and `oo_.prior_density`, set by
PlotPosteriorDistributions.m when the graphs are drawn), Dynare.jl's order of the parameters:
- `names`: MATLAB's names (get_the_name.m);
- `posterior_density[k]`: 512 × 2, `[abscissa density]` of the kept draws (see
  [`posterior_kernel_density`](@ref)), `bandwidth[k]` its bandwidth;
- `prior_density[k]`: 200 × 2, [`draw_prior_density`](@ref); `nothing` with `nograph`, as MATLAB
  (which then has no `oo_.prior_density`);
- `posterior_mode`: the vertical line of each panel (MATLAB's `oo_.posterior_mode`: the mode of the
  mode search or of the mode file; without one, the draw with the largest posterior kernel);
- `files`: the graph files written (`PriorsAndPosteriors_<k>`).
"""
struct PosteriorDensityResults
    names::Vector{String}
    posterior_density::Vector{Matrix{Float64}}
    bandwidth::Vector{Float64}
    prior_density::Union{Nothing, Vector{Matrix{Float64}}}
    posterior_mode::Vector{Float64}
    files::Vector{String}
end

"""
    posterior_density_results(context = context)

The posterior densities of the last estimation with an MCMC ([`PosteriorDensityResults`](@ref)),
`nothing` if there are none.
"""
posterior_density_results(context::Context = context) = get(context.workspaces, :posterior_densities, nothing)

"""
    posterior_distributions!(context, options)

After the MCMC of the estimation command: the posterior density of each estimated parameter from
the kept draws (GetPosteriorParametersStatistics.m, whatever `nograph`) and, unless `nograph`, the
figures of the prior and posterior densities with the mode (ported from
matlab/estimation/PlotPosteriorDistributions.m, Dynare 7.2: nine panels per figure in MATLAB's order
of the parameters, saved in `<model>/graphs/PriorsAndPosteriors_<k>`), which also sets the prior
densities. Stores a [`PosteriorDensityResults`](@ref) ([`posterior_density_results`](@ref)).
"""
function posterior_distributions!(context::Context, options)
    results = context.results.model_results[1].estimation
    ep = context.work.estimated_parameters
    chains = results.mh_chains
    replic, npar, nblck = size(chains.draws)
    first = mh_first_draw(replic, options.mcmc_drop)
    names = [matlab_plot_name(ep, k) for k in 1:npar]
    dens = Vector{Matrix{Float64}}(undef, npar)
    bw = zeros(npar)
    for k in 1:npar
        draws = reduce(vcat, [chains.draws[first:end, k, b] for b in 1:nblck])
        dens[k], bw[k] = posterior_kernel_density(draws)
    end
    # the mode of the vertical lines: oo_.posterior_mode (mode search or mode file), otherwise
    # marginal_density.m's fill_mh_mode with the draw of the largest posterior kernel
    pmode = collect(Float64, results.posterior_mode)
    if length(pmode) != npar
        pmode = mh_covariance_matrix(chains, MHOptions(drop = options.mcmc_drop))[3]
    end
    prior = nothing
    files = String[]
    if !options.nograph
        prior = Vector{Matrix{Float64}}(undef, npar)
        for k in 1:npar
            x, f = draw_prior_density(ep, k)
            prior[k] = hcat(x, f)
        end
        files = plot_posterior_distributions(context, names, dens, prior, pmode, options.graph_format)
    end
    context.workspaces[:posterior_densities] = PosteriorDensityResults(names, dens, bw, prior, pmode, files)
    return nothing
end

function plot_posterior_distributions(context::Context, names, dens, prior, pmode, formats)
    ep = context.work.estimated_parameters
    npar = length(names)
    perm = matlab_parameter_order(ep)
    path = estimation_graph_path(context)
    files = String[]
    nfig = cld(npar, 9)
    for fig in 1:nfig
        sp = [blank_panel() for _ in 1:9]
        for sub in 1:min(9, npar - (fig - 1) * 9)
            k = perm[(fig - 1) * 9 + sub]
            x1, f1 = dens[k][:, 1], dens[k][:, 2]
            x2, f2 = prior[k][:, 1], prior[k][:, 2]
            top0 = maximum(filter(!isnan, vcat(f1, f2)); init = 0.0)
            x1f = filter(!isnan, x1)
            borneinf = isempty(x1f) ? x2[1] : min(x1[1], x2[1])
            bornesup = isempty(x1f) ? x2[end] : max(x1[end], x2[end])
            p = Plots.plot(x2, f2, color = "#B3B3B3", linewidth = 2, legend = false, title = names[k],
                           titlefontsize = 9)
            Plots.plot!(p, x1, f1, color = :black, linewidth = 2)
            Plots.plot!(p, [pmode[k], pmode[k]], [0.0, 1.1 * top0], color = :green, linestyle = :dash, linewidth = 2)
            top0 > 0 && Plots.plot!(p, xlims = (borneinf, bornesup), ylims = (0, 1.1 * top0))
            sp[sub] = p
        end
        pl = Plots.plot(sp..., layout = (3, 3), size = (900, 900), plot_title = "Priors and posteriors")
        append!(files, save_estimation_graph(pl, joinpath(path, "PriorsAndPosteriors_$(fig)"), formats))
    end
    return files
end

#
# The graphs of the classical smoother
#

"""
    SmootherGraphResults

The series drawn by the graphs of the classical smoother at the end of the estimation command
(MATLAB: plot_classical_smoother_results.m): periods in rows,
- `shocks` (columns `shock_names`, all shocks): `oo_.SmoothedShocks` (`SmoothedShocks_<k>`);
- `smoothed_observed` and `observed` (columns `observed_names`, MATLAB's `options_.varobs`): `yf`, the
  smoothed observed variables with their constant, and `dataset_info.rawdata`, the data before
  `prefilter` demeans them (`HistoricalAndSmoothedVariables_<k>`);
- `measurement_errors` (columns `observed_names`): `oo_.SmoothedMeasurementErrors`, and
  `measurement_errors_plotted` the observed variables whose error exceeds `ME_plot_tol = 1e-6` in
  absolute value somewhere, when standard deviations of measurement errors are estimated (otherwise
  `nothing` and no graph: `SmoothedObservationErrors_<k>`);
- `files`: the graph files written (none with `nograph`).
"""
struct SmootherGraphResults
    shock_names::Vector{String}
    shocks::Matrix{Float64}
    observed_names::Vector{String}
    smoothed_observed::Matrix{Float64}
    observed::Matrix{Float64}
    measurement_errors::Union{Nothing, Matrix{Float64}}
    measurement_errors_plotted::Vector{Int}
    files::Vector{String}
end

"""
    smoother_graph_results(context = context)

The series of the smoother graphs of the last estimation command ([`SmootherGraphResults`](@ref)),
`nothing` if none were computed.
"""
smoother_graph_results(context::Context = context) = get(context.workspaces, :smoother_graphs, nothing)

# MATLAB's options_.ME_plot_tol (default_option_values.m)
const ME_PLOT_TOL = 1e-6

"""
    plot_classical_smoother_results!(context, observations, data_mean, options)

The graphs of the classical smoother that the estimation command runs at its end (ported from
matlab/kalman/plot_classical_smoother_results.m, Dynare 7.2, called by
save_display_classical_smoother_results.m): the smoothed shocks, the smoothed measurement errors
(when their standard deviations are estimated), the observed variables and their smoothed values,
nine panels per figure ([`matlab_pltorg`](@ref)); no figure with `nograph`. `observations` are the
data of the estimation (variables × periods, after the logarithm of `loglinear`), `data_mean` the
means `prefilter = 1` removed (or `nothing`). Stores a [`SmootherGraphResults`](@ref)
([`smoother_graph_results`](@ref)).
"""
function plot_classical_smoother_results!(context::Context, observations, data_mean, options)
    results = context.results.model_results[1]
    s = results.estimation.smoother
    s === nothing && return nothing
    ep = context.work.estimated_parameters
    varobs = String.(context.work.observed_variables)
    gend = size(s.smoothed_shocks, 1)
    obs_cols = [findfirst(==(v), s.endogenous_names) for v in varobs]
    yf = s.smoothed_variables[:, obs_cols]
    raw = [ismissing(observations[i, t]) ? NaN : Float64(observations[i, t]) for t in axes(observations, 2), i in axes(observations, 1)]
    data_mean === nothing || (raw .+= transpose(data_mean))
    shocks = Matrix{Float64}(s.smoothed_shocks)
    nvn = count(t -> t in (EstSDMeasurement, EstVarMeasurement), ep.parametertype)
    me = nothing
    plotted = Int[]
    if nvn > 0
        me = Matrix{Float64}(s.smoothed_measurement_errors)
        # the measurement errors of missing observations are NaN, which MATLAB's max skips
        plotted = [k for k in 1:length(varobs) if maximum(x -> isnan(x) ? 0.0 : abs(x), view(me, :, k)) > ME_PLOT_TOL]
    end
    files = String[]
    if !options.nograph
        path = estimation_graph_path(context)
        x = 1:gend
        marker = gend == 1 ? :circle : :none
        function figures(n, title, base, panel!)
            nbplt, nr, nc, _, _, nstar = matlab_pltorg(n)
            for plt in 1:nbplt
                sp = [blank_panel() for _ in 1:(nr * nc)]
                for i in 1:min(nstar, n - (plt - 1) * nstar)
                    sp[i] = panel!((plt - 1) * nstar + i)
                end
                pl = Plots.plot(sp..., layout = (nr, nc), size = (900, 900), plot_title = title)
                append!(files, save_estimation_graph(pl, joinpath(path, "$(base)_$(plt)"), options.graph_format))
            end
        end
        zero_line!(p) = Plots.plot!(p, [1, gend], [0.0, 0.0], color = :red, linewidth = 0.5, marker = marker)
        figures(length(s.exogenous_names), "Smoothed shocks", "SmoothedShocks", k -> begin
            p = Plots.plot(legend = false, title = s.exogenous_names[k], titlefontsize = 9)
            zero_line!(p)
            Plots.plot!(p, x, shocks[:, k], color = :black, linewidth = 1, marker = marker)
            gend > 1 && Plots.plot!(p, xlims = (1, gend))
            p
        end)
        if nvn > 0
            figures(length(plotted), "Smoothed observation errors", "SmoothedObservationErrors", j -> begin
                k = plotted[j]
                p = Plots.plot(legend = false, title = varobs[k], titlefontsize = 9)
                zero_line!(p)
                Plots.plot!(p, x, me[:, k], color = :black, linewidth = 1, marker = marker)
                gend > 1 && Plots.plot!(p, xlims = (1, gend))
                p
            end)
        end
        figures(length(varobs), "Historical and smoothed variables", "HistoricalAndSmoothedVariables", k -> begin
            p = Plots.plot(x, yf[:, k], color = :red, linewidth = 1, marker = marker, legend = false, title = varobs[k],
                           titlefontsize = 9)
            Plots.plot!(p, x, raw[:, k], color = :black, linestyle = :dash, linewidth = 1, marker = marker)
            gend > 1 && Plots.plot!(p, xlims = (1, gend))
            p
        end)
    end
    context.workspaces[:smoother_graphs] =
        SmootherGraphResults(copy(s.exogenous_names), shocks, varobs, yf, raw, me, plotted, files)
    return nothing
end

#
# Trace plots and autocorrelations of the MCMC draws
#

"""
    TracePlotResults

What [`trace_plot`](@ref) drew: `type` and `names` as given, `column` the estimated parameter
(Dynare.jl's order; 0 for the posterior density), `chains` the chains plotted, `draws` all the draws
of each chain (one column per chain; for the posterior density, the log posterior kernel), and for one
chain the moving average `moving_average` over `2 window + 1` draws (`NaN` where the window doesn't
fit; `nothing` for several chains); `files` the graph files written.
"""
struct TracePlotResults
    type::String
    names::Vector{String}
    column::Int
    chains::Vector{Int}
    draws::Matrix{Float64}
    moving_average::Union{Nothing, Vector{Float64}}
    window::Int
    files::Vector{String}
end

"""
    MHAutocorrelationResults

What [`mh_autocorrelation_function`](@ref) drew: `type`, `names`, `column` (Dynare.jl's order),
`chains`, the autocorrelations `autocorrelation` at lags 0 to `size` of the kept draws, `files`.
"""
struct MHAutocorrelationResults
    type::String
    names::Vector{String}
    column::Int
    chains::Vector{Int}
    autocorrelation::Vector{Float64}
    files::Vector{String}
end

"""
    trace_plot_results(context = context)

The [`TracePlotResults`](@ref) of the trace plots drawn since the last estimation command, in order.
"""
trace_plot_results(context::Context = context) = get(context.workspaces, :trace_plots, TracePlotResults[])

"""
    mh_autocorrelation_results(context = context)

The [`MHAutocorrelationResults`](@ref) of the autocorrelation functions drawn since the last
estimation command, in order.
"""
mh_autocorrelation_results(context::Context = context) =
    get(context.workspaces, :mh_autocorrelations, MHAutocorrelationResults[])

# MATLAB's name2index.m: the estimated parameter of a type and name(s) (Dynare.jl's order); nothing,
# with MATLAB's message, when it isn't estimated
function estimated_parameter_index(ep::EstimatedParameters, type::AbstractString, names::Vector{String})
    t = lowercase(type)
    findparam(pred) = findfirst(k -> pred(ep.parametertype[k], ep.name[k]), 1:length(ep))
    if t == "deepparameter"
        length(names) > 1 && println("The last input argument(s) are useless!")
        i = findparam((pt, n) -> pt == EstParameter && n == names[1])
        i === nothing && println("$(names[1]) is not an estimated deep parameter!")
        return i
    elseif t == "structuralshock"
        if length(names) == 1
            i = findparam((pt, n) -> pt in (EstSDShock, EstVarShock) && n == names[1])
            i === nothing && println("The standard deviation of $(names[1]) is not an estimated parameter!")
            return i
        elseif length(names) == 2
            i = findparam((pt, n) -> pt == EstCorrShock && (n == (names[1] => names[2]) || n == (names[2] => names[1])))
            i === nothing && println("The correlation between $(names[1]) and $(names[2]) is not an estimated parameter!")
            return i
        else
            error("trace_plot: skewness parameters are not supported (Dynare.jl estimates none)")
        end
    elseif t == "measurementerror"
        if length(names) == 1
            i = findparam((pt, n) -> pt in (EstSDMeasurement, EstVarMeasurement) && n == names[1])
            i === nothing && println("The standard deviation of the measurement error on $(names[1]) is not an estimated parameter!")
            return i
        else
            i = findparam((pt, n) -> pt == EstCorrMeasurement && (n == (names[1] => names[2]) || n == (names[2] => names[1])))
            i === nothing && println("The correlation between the measurement errors on $(names[1]) and $(names[2]) is not an estimated parameter!")
            return i
        end
    elseif t == "initialstate"
        # Dynare.jl estimates no initial state
        println("$(names[1]) is not an estimated deep parameter!")
        return nothing
    end
    # any other type (the posterior density in mh_autocorrelation_function): no parameter, no message
    return nothing
end

function trace_plot_chains(context::Context, blck, what::AbstractString)
    chains = context.results.model_results[1].estimation.mh_chains
    chains === nothing && error("$what: there are no MCMC draws (run an estimation with mh_replic > 0 or load_mh_file first)")
    smc = smc_sampler_results(context)
    smc !== nothing && smc.method == "dime_mcmc" && error("$what:: DIME does not support the $what command")
    b = collect(Int, vec([blck;]))
    nblck = size(chains.draws, 3)
    (isempty(b) || any(x -> x < 1 || x > nblck, b)) &&
        error("$what:: chain number is bigger than existing number of chains")
    return chains, b
end

# the figure name of trace_plot.m and mh_autocorrelation_function.m
function trace_plot_type_text(type::AbstractString, names::Vector{String})
    t = lowercase(type)
    t == "deepparameter" && return "parameter "
    if t == "structuralshock"
        length(names) == 1 && return "the standard deviation of structural shock "
        length(names) == 2 && return "the correlation between structural shocks "
        return "the skewness coefficient of structural shock "
    end
    t == "measurementerror" && return length(names) == 1 ? "the standard deviation of measurement error " :
                                       "the correlation between measurement errors "
    t == "initialstate" && return "the initial state variable "
    t == "posteriordensity" && return "the posterior density"
    return ""
end

"""
    trace_plot(type, blck, name1, name2...; context = context, moving_average = 200, formats)

The trace plot of the MCMC draws of an estimated parameter or of the posterior density (ported from
matlab/estimation/trace_plot.m, Dynare 7.2; MATLAB's `trace_plot(options_, M_, estim_params_, type,
blck, name1, ...)`, also accepted in a `.mod` file): `type` is `"PosteriorDensity"` (no name: the log
posterior kernel), `"DeepParameter"` (a parameter), `"StructuralShock"` (one shock: its standard
deviation; two: their correlation), `"MeasurementError"` (likewise) or `"InitialState"`; `blck` a
chain or a vector of chains. All the draws of each chain (none dropped). With one chain, the moving
average over `2 moving_average + 1` draws (MATLAB's `options_.trace_plot_ma`, 200). Saved in
`<model>/graphs/TracePlot_<name>_blck_<chains>` (MATLAB's `get_the_name` or `Posterior`), in the
graph formats of the last estimation command; `nograph` doesn't apply, as in MATLAB. Returns a
[`TracePlotResults`](@ref), also appended to [`trace_plot_results`](@ref); `nothing` (with MATLAB's
message) if the parameter isn't estimated.
"""
function trace_plot(type::AbstractString, blck, names::AbstractString...; context::Context = context,
                    moving_average::Integer = get(context.workspaces, :trace_plot_ma, 200),
                    formats = estimation_graph_formats(context))
    names = String[names...]
    ep = context.work.estimated_parameters
    posterior = lowercase(type) == "posteriordensity"
    if posterior
        column = 0
        names = String[]
    else
        isempty(names) && error("trace_plot: Not enough input arguments (a name is needed)")
        column = estimated_parameter_index(ep, type, names)
        column === nothing && return nothing
    end
    chains, b = trace_plot_chains(context, blck, "trace_plot")
    replic = size(chains.draws, 1)
    draws = Matrix{Float64}(undef, replic, length(b))
    for (j, c) in enumerate(b)
        draws[:, j] = posterior ? chains.logpost[:, c] : chains.draws[:, column, c]
    end
    TYPE = trace_plot_type_text(type, names)
    figure_name = "Trace plot for " * TYPE * (length(names) <= 1 ? (isempty(names) ? "" : names[1]) :
                                             length(names) == 2 ? "$(names[1]) and $(names[2])" :
                                             "$(names[1]), $(names[2]), and $(names[3])")
    ma = nothing
    N = Int(moving_average)
    if length(b) == 1
        size(chains.draws, 3) > 1 && (figure_name *= " (block number $(b[1])).")
        ma = fill(NaN, replic)
        for t in (N + 1):(replic - N)
            ma[t] = sum(view(draws, (t - N):(t + N), 1)) / (2N + 1)
        end
        pl = Plots.plot(1:replic, draws[:, 1], color = "#B3B3B3", label = "MCMC draw", title = figure_name,
                        titlefontsize = 9, size = (900, 600))
        Plots.plot!(pl, 1:replic, ma, color = :black, linewidth = 2, label = "$(N) period moving average")
    else
        pl = Plots.plot(1:replic, draws, label = permutedims(["Chain $c" for c in b]), title = figure_name,
                        titlefontsize = 9, size = (900, 600))
    end
    plot_name = posterior ? "Posterior" : matlab_plot_name(ep, column)
    plot_name *= "_blck_" * join(string.(b), "_")
    files = save_estimation_graph(pl, joinpath(estimation_graph_path(context), "TracePlot_$(plot_name)"), formats)
    r = TracePlotResults(String(type), names, column, b, draws, ma, N, files)
    push!(get!(context.workspaces, :trace_plots, TracePlotResults[]), r)
    return r
end

"""
    generate_trace_plots(chain_number; context = context)

The trace plots of the posterior density and of every estimated parameter for the chain(s)
`chain_number` (an integer or a vector: one line per chain), ported from
matlab/estimation/generate_trace_plots.m (Dynare 7.2; also accepted in a `.mod` file as MATLAB's
`generate_trace_plots(CHAIN_NUMBER);`). See [`trace_plot`](@ref).
"""
function generate_trace_plots(chain_number; context::Context = context)
    chains, b = trace_plot_chains(context, chain_number, "generate_trace_plots")
    ep = context.work.estimated_parameters
    trace_plot("PosteriorDensity", b; context = context)
    # MATLAB's order: parameters, standard deviations of shocks, of measurement errors, correlations of
    # measurement errors, of shocks
    for (types, type) in (((EstParameter,), "DeepParameter"), ((EstSDShock, EstVarShock), "StructuralShock"),
                          ((EstSDMeasurement, EstVarMeasurement), "MeasurementError"),
                          ((EstCorrMeasurement,), "MeasurementError"), ((EstCorrShock,), "StructuralShock"))
        for k in 1:length(ep)
            ep.parametertype[k] in types || continue
            n = ep.name[k]
            n isa Pair ? trace_plot(type, b, n[1], n[2]; context = context) : trace_plot(type, b, n; context = context)
        end
    end
    return nothing
end

"""
    sample_autocovariance(data, q) -> (autocov, autocor)

The autocovariances and autocorrelations of `data` at lags 0 to `q` (ported from
matlab/sample_autocovariance.m, Dynare 7.2: the sums over the last `length(data) - q` periods,
divided by their number).
"""
function sample_autocovariance(data::AbstractVector, q::Integer)
    d = data .- sum(data) / length(data)
    T = length(data) - q
    autocov = zeros(q + 1)
    for t in 1:T
        tt = t + q
        for l in 0:q
            autocov[l + 1] += d[tt] * d[tt - l]
        end
    end
    autocov ./= T
    return autocov, autocov ./ autocov[1]
end

"""
    mh_autocorrelation_function(type, blck, name1, name2...; context = context, size = 30, formats)

The autocorrelation function of the kept MCMC draws of an estimated parameter (the draws after
`mh_drop`, chain(s) `blck` one after the other), at lags 0 to `size` (MATLAB's
`options_.mh_autocorrelation_function_size`, 30), as a bar chart saved in
`<model>/graphs/MH_Autocorrelation_<name>` (ported from matlab/estimation/mh_autocorrelation_function.m,
Dynare 7.2; MATLAB's `mh_autocorrelation_function(options_, M_, estim_params_, type, blck, name1,
...)` is accepted in a `.mod` file). `type` as in [`trace_plot`](@ref), except that MATLAB has no
autocorrelation of the posterior density: without a name it raises MATLAB's error, with one it does
nothing. Returns a [`MHAutocorrelationResults`](@ref) (appended to
[`mh_autocorrelation_results`](@ref)) or `nothing`.
"""
function mh_autocorrelation_function(type::AbstractString, blck, names::AbstractString...; context::Context = context,
                                     size::Integer = get(context.workspaces, :mh_autocorrelation_function_size, 30),
                                     formats = estimation_graph_formats(context))
    names = String[names...]
    isempty(names) && error("mh_autocorrelation_function: Not enough input arguments.")
    ep = context.work.estimated_parameters
    column = estimated_parameter_index(ep, type, names)
    column === nothing && return nothing
    chains, b = trace_plot_chains(context, blck, "mh_autocorrelation_function")
    drop = get(context.workspaces, :mh_drop, 0.5)
    replic = Base.size(chains.draws, 1)
    first = mh_first_draw(replic, drop)
    draws = reduce(vcat, [chains.draws[first:end, column, c] for c in b])
    _, autocor = sample_autocovariance(draws, size)
    TYPE = trace_plot_type_text(type, names)
    figure_name = "Autocorrelogram for " * TYPE * (length(names) == 1 ? names[1] : "$(names[1]) and $(names[2])")
    Base.size(chains.draws, 3) > 1 && (figure_name *= " (block number$(join(string.(b))))." )
    pl = Plots.bar(0:size, autocor, color = :black, legend = false, title = figure_name, titlefontsize = 9,
                   size = (900, 600))
    files = save_estimation_graph(pl, joinpath(estimation_graph_path(context), "MH_Autocorrelation_$(matlab_plot_name(ep, column))"),
                                  formats)
    r = MHAutocorrelationResults(String(type), names, column, b, autocor, files)
    push!(get!(context.workspaces, :mh_autocorrelations, MHAutocorrelationResults[]), r)
    return r
end

#
# The MATLAB statements of a .mod file (native statements of the preprocessor's JSON)
#

const GRAPH_NATIVE_STATEMENTS = ("trace_plot", "generate_trace_plots", "mh_autocorrelation_function",
                                 "options_.trace_plot_ma", "options_.mh_autocorrelation_function_size")

"""
    is_graph_native_statement(s)

Whether the native statement `s` (MATLAB code passed through by the preprocessor) is one that
[`graph_native_statement!`](@ref) handles.
"""
function is_graph_native_statement(s::AbstractString)
    m = match(r"^\s*([A-Za-z_][A-Za-z_0-9.]*)\s*[(=]", s)
    return m !== nothing && m.captures[1] in GRAPH_NATIVE_STATEMENTS
end

# splits MATLAB arguments at the commas outside brackets and quotes
function split_matlab_arguments(s::AbstractString)
    args = String[]
    depth = 0
    quoted = false
    start = 1
    for (i, c) in pairs(s)
        if c == '\''
            quoted = !quoted
        elseif !quoted && c in ('[', '(', '{')
            depth += 1
        elseif !quoted && c in (']', ')', '}')
            depth -= 1
        elseif !quoted && depth == 0 && c == ','
            push!(args, strip(s[start:prevind(s, i)]))
            start = nextind(s, i)
        end
    end
    push!(args, strip(s[start:end]))
    return args
end

# a MATLAB chain number: 1, [1 2], [1,2], 1:2
function matlab_chain_numbers(s::AbstractString)
    t = strip(s)
    t = startswith(t, "[") && endswith(t, "]") ? t[2:end-1] : t
    out = Int[]
    for part in split(t, r"[\s,]+"; keepempty = false)
        if occursin(':', part)
            a, b = parse.(Int, split(part, ':'))
            append!(out, a:b)
        else
            push!(out, parse(Int, part))
        end
    end
    return out
end

function matlab_string_argument(s::AbstractString)
    t = strip(s)
    (startswith(t, "'") && endswith(t, "'") && length(t) >= 2) || (startswith(t, "\"") && endswith(t, "\"")) ||
        error("expected a string argument, got $t")
    return String(t[2:end-1])
end

"""
    graph_native_statement!(context, s)

Runs the MATLAB statement `s` of a `.mod` file: `trace_plot(options_, M_, estim_params_, type,
blck, name1, ...)`, `mh_autocorrelation_function(...)` (the same arguments), `generate_trace_plots(chain
number)` (see [`trace_plot`](@ref), [`mh_autocorrelation_function`](@ref),
[`generate_trace_plots`](@ref)), `options_.trace_plot_ma = <integer>;` and
`options_.mh_autocorrelation_function_size = <integer>;`.
"""
function graph_native_statement!(context::Context, s::AbstractString)
    m = match(r"^\s*(options_\.trace_plot_ma|options_\.mh_autocorrelation_function_size)\s*=\s*([0-9]+)\s*;?\s*$", s)
    if m !== nothing
        key = m.captures[1] == "options_.trace_plot_ma" ? :trace_plot_ma : :mh_autocorrelation_function_size
        context.workspaces[key] = parse(Int, m.captures[2])
        return nothing
    end
    m = match(r"^\s*([A-Za-z_]+)\s*\((.*)\)\s*;?\s*$"s, s)
    m === nothing && error("Unrecognized statement $s")
    f, args = m.captures[1], split_matlab_arguments(m.captures[2])
    if f == "generate_trace_plots"
        length(args) == 1 || error("generate_trace_plots: one argument (the chain number) expected: $s")
        return generate_trace_plots(matlab_chain_numbers(args[1]); context = context)
    end
    length(args) >= 5 || error("$f: not enough input arguments: $s")
    args[1:3] == ["options_", "M_", "estim_params_"] ||
        error("$f: the first arguments must be options_, M_, estim_params_: $s")
    type = matlab_string_argument(args[4])
    blck = matlab_chain_numbers(args[5])
    names = matlab_string_argument.(args[6:end])
    if f == "trace_plot"
        trace_plot(type, blck, names...; context = context)
    else
        mh_autocorrelation_function(type, blck, names...; context = context)
    end
    return nothing
end
