# The samples of parameters of the command sensitivity. Ported from MATLAB Dynare 7.2 (Dynare Team, GPL-3): matlab/+gsa/stability_mapping.m and prior_draw.m.

# the bounds of the parameters, in the order `perm`; the priors with `prior_trunc`
function sensitivity_bounds(ep::EstimatedParameters, perm::Vector{Int}, prior_trunc::Float64, bayesian::Bool)
    lb, ub = ep.lower_bound[perm], ep.upper_bound[perm]
    if bayesian
        plb, pub = prior_bounds(ep, prior_trunc)
        lb, ub = max.(plb[perm], lb), min.(pub[perm], ub)
    end
    return Vector{Float64}(lb), Vector{Float64}(ub)
end

"""
    prior_transform!(u, ep, k, lb, ub)

Turns the numbers `u`, uniform between 0 and 1, into draws from the prior of the estimated parameter `k` between `lb` and `ub`. Ported from matlab/+gsa/prior_draw.m (Dynare 7.2).
"""
function prior_transform!(u::AbstractVector{Float64}, ep::EstimatedParameters, k::Integer, lb::Float64, ub::Float64)
    pshape, p3, p4, p6, p7 = prior_hyperparameters(ep, k)
    if pshape == 5
        a, b = max(p6, lb), min(p7, ub)
        return u .= u .* (b - a) .+ a
    end
    # x = back(quantile(d, p)), between the probabilities of the bounds
    d, forth, back = if pshape == 1
        Beta(p6, p7), x -> (x - p3)/(p4 - p3), z -> z*(p4 - p3) + p3
    elseif pshape == 2
        Gamma(p6, p7), x -> x - p3, z -> z + p3
    elseif pshape == 3
        Normal(p6, p7), identity, identity
    elseif pshape == 4
        # decreasing: the upper bound has the lower probability
        Gamma(p7/2, 2/p6), x -> 1/(x - p3)^2, z -> sqrt(1/z) + p3
    elseif pshape == 6
        Gamma(p7/2, 2/p6), x -> 1/(x - p3), z -> 1/z + p3
    else
        Weibull(p6, p7), x -> x - p3, z -> z + p3
    end
    low, high = pshape in (4, 6) ? (cdf(d, forth(ub)), cdf(d, forth(lb))) : (cdf(d, forth(lb)), cdf(d, forth(ub)))
    return u .= back.(quantile.(Ref(d), u .* (high - low) .+ low))
end

"""
    sensitivity_sample(context, o, perm, shocks, bounds, bayesian, draws) -> (lpmat0, lpmat, point)

The sample of `sensitivity`, a row for each draw: the standard errors and correlations (the first `shocks` of the parameters `perm`) in `lpmat0`, the parameters of the model in
`lpmat`. Ported from matlab/+gsa/stability_mapping.m (Dynare 7.2):

- the parameters of the model come from the Sobol sequence ([`sobol_uniform!`](@ref)), each shuffled when there are more than 30 or with `ilptau = 2`, or from a Latin hypercube
  (`ilptau = 0`, or more than 1111 parameters); the standard errors and correlations always from a Latin hypercube;
- `pprior`: they are spread over the `bounds` (`prior_range`) or follow the priors between them;
- `neighborhood_width = w`: they are spread over `x*(1 ± w)`, within the bounds; `x`, the `point` returned, is in the `mode_file`, or the calibration;
- otherwise they are normal, with the mode of the `mode_file` as mean and the inverse of the Hessian there as covariance matrix; up to `Nsam` of the `2Nsam` draws that are
  within the bounds.
"""
function sensitivity_sample(context::Context, o::SensitivityOptions, perm::Vector{Int}, shocks::Int, bounds, bayesian::Bool, draws::SensitivityDraws)
    ep = context.work.estimated_parameters
    lb, ub = bounds
    n, N = length(perm), o.Nsam
    np = n - shocks
    X = zeros(N, n)
    hypercube!(x) = x .= next_permutation(draws, N) ./ (N + 1)
    uniform = view(X, :, shocks+1:n)
    if np <= SOBOL_MAX_DIMENSION && o.ilptau > 0
        np > 0 && sobol_uniform!(uniform)
        if np > 30 || o.ilptau == 2
            foreach(x -> x .= x[next_permutation(draws, N)], eachcol(uniform))
        end
    else
        foreach(hypercube!, eachcol(uniform))
    end
    (o.pprior || o.neighborhood_width > 0) && foreach(j -> hypercube!(view(X, :, j)), 1:shocks)
    spread!(j, a, b) = (x = view(X, :, j); x .= x .* (b - a) .+ a)
    point = Float64[]
    if o.pprior
        for j in 1:n
            if !o.prior_range
                prior_transform!(view(X, :, j), ep, perm[j], lb[j], ub[j])
            elseif j <= shocks
                spread!(j, lb[j], ub[j])
            else
                # options_.huge_number
                spread!(j, max(-1e7, lb[j]), min(1e7, ub[j]))
            end
        end
        return X[:, 1:shocks], X[:, shocks+1:n], point
    end
    names = matlab_parameter_name.(get_parameter_names(ep))[perm]
    if o.mode_file === nothing
        point = calibrated_estimated_parameters(context)[perm]
        any(isnan, point) && error("sensitivity: neighborhood_width needs values of all the estimated parameters: $(join(names[isnan.(point)], ", ")) have none (a mode_file can give them)")
        covariance = nothing
    else
        mode = read_mode_file(resolve_mode_file(o.mode_file, dirname(context.modfileinfo.modfilepath)))
        # the Hessian is needed only for the normal distribution
        point, covariance = check_mode_file(fill(NaN, n), names, mode, o.neighborhood_width > 0 ? 1 : 0; display = false)
        any(isnan, point) && error("sensitivity: the mode_file has no value of $(join(names[isnan.(point)], ", "))")
    end
    w = o.neighborhood_width
    if w > 0
        for j in 1:n
            x = point[j]
            if j <= shocks
                spread!(j, max(lb[j], x*(1 - w)), min(ub[j], x*(1 + w)))
            else
                a, b = x*(1 - sign(x)*w), x*(1 + sign(x)*w)
                if lb[j] <= x <= ub[j]
                    a, b = max(lb[j], a), min(ub[j], b)
                else
                    println("\nstab_map_:: the calibrated value of param $(names[j]) for neighborhood_width sampling is outside prior bounds.\nWe allow violation of bounds for this ",
                            "parameter, but if this was not done on purpose, please change calibration before running neighborhood_width sampling")
                end
                spread!(j, a, b)
            end
        end
    else
        Z = next_normals(draws, 2N, n)*cholesky(Symmetric(covariance)).U .+ point'
        inside = findall(x -> all(lb .< x .< ub), eachrow(Z))
        isempty(inside) && error("sensitivity: none of the $(2N) draws around the mode is within the bounds of the priors")
        X = Z[inside[1:min(N, length(inside))], :]
    end
    return X[:, 1:shocks], X[:, shocks+1:n], point
end
