# The filters. Each fills `lik`, the log density of the observations of each period, and returns 0.0, or NaN or -Inf where MATLAB's likelihood is not a
# number or infinite. `Y`: observed variables x periods. `rng`: the source of the random numbers, at MATLAB's seed (resampling.jl).

const FILTER_STATE_VARIANCE = "the covariance matrix of the initial states"
const FILTER_SHOCK_VARIANCE = "the covariance matrix of the shocks (the nonlinear filters need a positive variance for each shock)"
const FILTER_ERROR_VARIANCE = "the covariance matrix of the measurement errors"

# the logarithm of a weighted sum of densities: with negative weights (the unscented nodes with unscented_alpha < 1) the sum can be negative, and MATLAB's
# likelihood is then a complex number
log_density(s::Float64) = s < 0 ? throw(ComplexLikelihoodError()) : log(s)

# the states and shocks of the nodes: mean and factor of the states, factor of the shocks
struct NodeStates
    S::Matrix{Float64}
    E::Matrix{Float64}
    tmp::Matrix{Float64}
end
NodeStates(rf::ReducedForm, N::Int) = NodeStates(zeros(state_nbr(rf), N), zeros(shock_nbr(rf), N), zeros(length(rf.steady_state), N))

function node_states!(n::NodeStates, points::SigmaPoints, mean, L, QL)
    ns = length(mean)
    mul!(n.S, L, view(points.nodes, 1:ns, :))
    n.S .+= mean
    mul!(n.E, QL, view(points.nodes, ns+1:size(points.nodes, 1), :))
    return n
end

"""
    nonlinear_kalman_filter!(lik, rf, Y, options, rng)

`filter_algorithm = nlkf`. Ported from matlab/nonlinear-filters/nonlinear_kalman_filter.m (Dynare 7.2): the Kalman filter with the predicted moments of the states and of the
observed variables computed from the nodes of `proposal_approximation`. The density of an observation is the weighted sum over the nodes of the density of the
measurement error (not the normal density of the forecast error).
"""
function nonlinear_kalman_filter!(lik::Vector{Float64}, rf::ReducedForm, Y::Matrix{Float64}, o::NonlinearFilterOptions, rng)
    ns, p, nx = state_nbr(rf), observed_nbr(rf), shock_nbr(rf)
    points = sigma_points(o.proposal, ns + nx, o, rng)
    HL = chol_lower(rf.H, FILTER_ERROR_VARIANCE)
    QL = chol_lower(rf.Q, FILTER_SHOCK_VARIANCE)
    mean = copy(rf.initial_mean)
    L = chol_lower(rf.initial_variance, FILTER_STATE_VARIANCE)
    N = size(points.nodes, 2)
    k = KalmanStep(ns, p, points)
    nodes = NodeStates(rf, N)
    buffer = PolynomialBuffer(rf.transition.n, o.order)
    y, D, density = zeros(p, N), zeros(p, N), zeros(N)
    for t in axes(Y, 2)
        node_states!(nodes, points, mean, L, QL)
        evaluate!(nodes.tmp, rf.transition, buffer, nodes.S, rf.state_steady_state, nodes.E)
        observation = view(Y, :, t)
        ok = kalman_step!(k, nodes.tmp, rf, observation, points, HL)
        points.square_root || (ok = ok && cholesky_lower!(k.Lf, k.Pf))
        if !ok
            lik[t] = -Inf
            return -Inf
        end
        copyto!(mean, k.xf)
        copyto!(L, k.Lf)
        y .= view(nodes.tmp, rf.mf1, :)
        gaussian_density!(density, HL, observation, y, D)
        lik[t] = log_density(dot(density, points.wm))
    end
    return 0.0
end

# sqrt(H) element by element, which gaussian_filter.m and gaussian_mixture_densities.m take for the Cholesky factor of H; as a lower triangular
# factor when H is diagonal, else the general matrix
struct ElementwiseRoot{M}
    root::M
    constant::Float64
end
function ElementwiseRoot(H::Matrix{Float64})
    p = size(H, 1)
    any(<(0), H) && throw(ComplexLikelihoodError())     # MATLAB's densities are then complex numbers
    R = sqrt.(H)
    c = gaussian_constant(R)
    return isdiag(H) ? ElementwiseRoot(LowerTriangular(R), c) : ElementwiseRoot(lu(R), c)
end

# the density of the observation at each particle's prediction (measurement_equations.m, probability2.m); y and D: buffers, density multiplied by it
function multiply_by_likelihood!(w::AbstractVector{Float64}, rf::ReducedForm, root::ElementwiseRoot, buffer, particles, observation, y)
    evaluate!(y, rf.measurement, buffer, particles, rf.state_steady_state, nothing)
    y .-= observation
    ldiv!(root.root, y)
    if size(y, 1) == 1
        w .*= exp(-0.5*sum(abs2, y))/root.constant + 1e-99
        return w
    end
    @inbounds for i in axes(y, 2)
        s = 0.0
        for a in axes(y, 1)
            s += y[a, i]^2
        end
        w[i] *= exp(-0.5*s)/root.constant + 1e-99
    end
    return w
end

"""
    gaussian_filter!(lik, rf, Y, options, rng)

`filter_algorithm = gf`. Ported from matlab/nonlinear-filters/gaussian_filter.m and gaussian_filter_bank.m (Dynare 7.2): the normal distribution that the Kalman step
gives ([`kalman_step!`](@ref), nodes of `proposal_approximation`) is the proposal of an importance sampling step, on the nodes of
`distribution_approximation`. As in MATLAB, 1e-6 is added to each weight.
"""
function gaussian_filter!(lik::Vector{Float64}, rf::ReducedForm, Y::Matrix{Float64}, o::NonlinearFilterOptions, rng)
    ns, p, nx, T = state_nbr(rf), observed_nbr(rf), shock_nbr(rf), size(Y, 2)
    montecarlo = o.distribution == :montecarlo
    points2 = montecarlo ? nothing : sigma_points(o.distribution, ns, o)
    HL = reduced_rank_cholesky!(zeros(p, p), rf.H, FILTER_ERROR_VARIANCE)
    mean = copy(rf.initial_mean)
    L = reduced_rank_cholesky!(zeros(ns, ns), rf.initial_variance, FILTER_STATE_VARIANCE)
    QL = reduced_rank_cholesky!(zeros(nx, nx), rf.Q, FILTER_SHOCK_VARIANCE)
    root = ElementwiseRoot(rf.H)
    points = o.proposal == :montecarlo ? nothing : sigma_points(o.proposal, ns + nx, o)
    N1 = points === nothing ? o.number_of_particles : size(points.nodes, 2)
    N = points2 === nothing ? o.number_of_particles : size(points2.nodes, 2)
    nodes = NodeStates(rf, N1)
    k = nothing
    buffer = PolynomialBuffer(rf.transition.n, o.order)
    Lp, V = zeros(ns, ns), zeros(ns, ns)
    P, P2, D, y = zeros(ns, N), zeros(ns, N), zeros(ns, N), zeros(p, N)
    w, density = zeros(N), zeros(N)
    indx, cdf, noise = zeros(Int, N), zeros(N), zeros(N)
    for t in 1:T
        observation = view(Y, :, t)
        # gaussian_filter_bank.m
        step_points = points === nothing ? sigma_points(:montecarlo, ns + nx, o, rng) : points
        k === nothing && (k = KalmanStep(ns, p, step_points))
        node_states!(nodes, step_points, mean, L, QL)
        evaluate!(nodes.tmp, rf.transition, buffer, nodes.S, rf.state_steady_state, nodes.E)
        kalman_step!(k, nodes.tmp, rf, observation, step_points, HL; predicted = true) ||
            throw(NonlinearFilterError("gaussian_filter: the covariance matrix of the observed variables is not positive definite"))
        cholesky_lower!(Lp, k.Pxx, :U) ||
            throw(NonlinearFilterError("gaussian_filter: the predicted covariance matrix of the states is not positive definite"))
        if !step_points.square_root
            symmetrize!(k.Pf)
            reduced_rank_cholesky!(k.Lf, k.Pf, "gaussian_filter: the updated covariance matrix of the states")
        end
        # the importance sampling step
        montecarlo ? filter_randn!(rng, P) : copyto!(P, points2.nodes)
        lmul!(LowerTriangular(k.Lf), P)
        P .+= k.xf
        gaussian_density!(density, k.Lf, k.xf, P, D)
        gaussian_density!(w, Lp, k.x, P, D)
        w ./= density
        multiply_by_likelihood!(w, rf, root, buffer, P, observation, y)
        s = 0.0
        @inbounds for i in 1:N
            w[i] = w[i]*(montecarlo ? 1/N : points2.wm[i]) + 1e-6
            s += w[i]
        end
        lik[t] = log_density(s)
        w ./= s
        if montecarlo && resampling_due(o, w, T)
            if o.resampling_method == :smooth
                smooth_resampling!(P, w, rng)
            else
                resample_indices!(indx, w, o.resampling_method, rng, cdf, noise)
                P2 .= view(P, :, indx)
                P, P2 = P2, P
            end
            fill!(w, 1/N)
        end
        mul!(mean, P, w)
        P2 .= P .- mean
        D .= P2 .* w'
        mul!(V, D, P2')
        reduced_rank_cholesky!(L, V, "gaussian_filter: the covariance matrix of the states")
    end
    return 0.0
end

# the particles of sis and apf at the start: StateVectors, and the components of the pruned state space
function initial_particles(rf::ReducedForm, o::NonlinearFilterOptions, rng)
    ns, N = state_nbr(rf), o.number_of_particles
    L = chol_lower(rf.initial_variance, FILTER_STATE_VARIANCE)
    S = zeros(ns, N)
    filter_randn!(rng, S)
    lmul!(LowerTriangular(L), S)
    S .+= rf.initial_mean
    # MATLAB starts each component of the pruned state space from the state itself (at order 3 the three components sum to three times its deviation)
    S_ = o.pruning ? repeat(S, o.order == 3 ? 3 : 1) : zeros(0, 0)
    return S, S_
end

# the reciprocal of the condition number (MATLAB's rcond)
reciprocal_condition(H::Matrix{Float64}) = (c = cond(H, 1); isfinite(c) && c > 0 ? 1/c : 0.0)

# lnw[i] = -(const + e'H⁻¹e)/2, e = observation - y[:, i] (y overwritten)
function log_weights!(lnw::Vector{Float64}, y::Matrix{Float64}, observation, HL::LowerTriangular, constant::Float64)
    y .= observation .- y
    ldiv!(HL, y)
    @inbounds for i in eachindex(lnw)
        s = 0.0
        for a in axes(y, 1)
            s += y[a, i]^2
        end
        lnw[i] = -0.5*(constant + s)
    end
    return lnw
end

# the new states and components from the variables tmp (and tmp_) of the particles indx (nothing: of each particle)
function take_states!(S, S_, tmp, tmp_, mf0, indx, pruning::Bool)
    m = size(tmp, 1)
    ns = length(mf0)
    @inbounds for i in axes(S, 2)
        k = indx === nothing ? i : indx[i]
        for a in 1:ns
            S[a, i] = tmp[mf0[a], k]
        end
        if pruning
            for c in 0:(size(S_, 1) ÷ ns - 1), a in 1:ns
                S_[c*ns+a, i] = tmp_[c*m+mf0[a], k]
            end
        end
    end
    return nothing
end

# the smooth resampling of the states with the components of the pruned state space
function smooth_states!(S, S_, w, rng, pruning::Bool)
    pruning || return smooth_resampling!(S, w, rng)
    P = vcat(S, S_)
    smooth_resampling!(P, w, rng)
    S .= view(P, axes(S, 1), :)
    S_ .= view(P, size(S, 1)+1:size(P, 1), :)
    return S
end

"""
    sequential_importance_particle_filter!(lik, rf, Y, options, rng)

`filter_algorithm = sis`. Ported from matlab/nonlinear-filters/sequential_importance_particle_filter.m (Dynare 7.2): the particles move with the model and draws of the
shocks, are weighted by the density of the measurement error, and resampled. As in MATLAB, with `resampling = generic` the particles go to the next
period only when they are resampled: the next period starts from the states before otherwise.
"""
function sequential_importance_particle_filter!(lik::Vector{Float64}, rf::ReducedForm, Y::Matrix{Float64}, o::NonlinearFilterOptions, rng)
    ns, p, nx, T, N, m = state_nbr(rf), observed_nbr(rf), shock_nbr(rf), size(Y, 2), o.number_of_particles, length(rf.steady_state)
    reciprocal_condition(rf.H) < 1e-12 && return NaN
    HL = LowerTriangular(chol_lower(rf.H, FILTER_ERROR_VARIANCE))
    constant = log(2π)*p + 2*sum(log, diag(HL))
    QL = LowerTriangular(chol_lower(rf.Q, FILTER_SHOCK_VARIANCE))
    S, S_ = initial_particles(rf, o, rng)
    E, tmp, y = zeros(nx, N), zeros(m, N), zeros(p, N)
    tmp_ = zeros(o.pruning ? (o.order == 3 ? 3m : m) : 0, N)
    buffer = PolynomialBuffer(rf.transition.n, o.order)
    pruned = PrunedBuffer(rf)
    w, lnw = fill(1/N, N), zeros(N)
    indx, cdf, noise = zeros(Int, N), zeros(N), zeros(N)
    for t in 1:T
        filter_randn!(rng, E)
        lmul!(QL, E)
        if o.pruning
            evaluate_pruned!(tmp, tmp_, rf, buffer, pruned, S, S_, E)
        else
            evaluate!(tmp, rf.transition, buffer, S, rf.state_steady_state, E)
        end
        y .= view(tmp, rf.mf1, :)
        log_weights!(lnw, y, view(Y, :, t), HL, constant)
        top = maximum(lnw)
        s = 0.0
        @inbounds for i in 1:N
            w[i] *= exp(lnw[i] - top)
            s += w[i]
        end
        lik[t] = log(s) + top
        isnan(lik[t]) && return NaN
        w ./= s
        if resampling_due(o, w, T)
            if o.resampling_method == :smooth
                take_states!(S, S_, tmp, tmp_, rf.mf0, nothing, o.pruning)
                smooth_states!(S, S_, w, rng, o.pruning)
            else
                resample_indices!(indx, w, o.resampling_method, rng, cdf, noise)
                take_states!(S, S_, tmp, tmp_, rf.mf0, indx, o.pruning)
            end
            fill!(w, 1/N)
        elseif o.resampling == :none
            take_states!(S, S_, tmp, tmp_, rf.mf0, nothing, o.pruning)
        end
    end
    return 0.0
end

"""
    auxiliary_particle_filter!(lik, rf, Y, options, rng)

`filter_algorithm = apf`. Ported from matlab/nonlinear-filters/auxiliary_particle_filter.m (Dynare 7.2): the particles are first resampled with weights that
depend on the observation of the next period, predicted without shocks (a Student density with 3 degrees of freedom of the sum of squared errors), then moved and weighted.
"""
function auxiliary_particle_filter!(lik::Vector{Float64}, rf::ReducedForm, Y::Matrix{Float64}, o::NonlinearFilterOptions, rng)
    ns, p, nx, T, N, m = state_nbr(rf), observed_nbr(rf), shock_nbr(rf), size(Y, 2), o.number_of_particles, length(rf.steady_state)
    chol_lower(rf.initial_variance, FILTER_STATE_VARIANCE)
    QL = LowerTriangular(chol_lower(rf.Q, FILTER_SHOCK_VARIANCE))
    reciprocal_condition(rf.H) < 1e-12 && return NaN
    HL = LowerTriangular(chol_lower(rf.H, FILTER_ERROR_VARIANCE))
    constant = log(2π)*p + 2*sum(log, diag(HL))
    S, S_ = initial_particles(rf, o, rng)
    S2, S2_ = similar(S), similar(S_)
    E, tmp, y = zeros(nx, N), zeros(m, N), zeros(p, N)
    tmp_ = zeros(o.pruning ? m : 0, N)
    zero_shocks = o.pruning ? zeros(nx, N) : zeros(0, 0)
    buffer = PolynomialBuffer(rf.transition.n, o.order)
    pruned = PrunedBuffer(rf)
    w, w1, tau, lnw = fill(1/N, N), zeros(N), zeros(N), zeros(N)
    indx, indx2, cdf, noise = zeros(Int, N), zeros(Int, N), zeros(N), zeros(N)
    ddl = 3
    student = exp(loggamma((ddl + 1)/2) - loggamma(ddl/2))/sqrt(ddl*π)
    for t in 1:T
        observation = view(Y, :, t)
        if o.pruning
            evaluate_pruned!(tmp, tmp_, rf, buffer, pruned, S, S_, zero_shocks)
            y .= view(tmp, rf.mf1, :)
        else
            evaluate!(y, rf.measurement, buffer, S, rf.state_steady_state, nothing)
        end
        log_weights!(lnw, y, observation, HL, 0.0)
        s = 0.0
        @inbounds for i in 1:N
            z = -2*lnw[i]
            tau[i] = w[i]*(student/(1 + z^2/ddl)^((ddl + 1)/2) + 1e-99)
            s += tau[i]
        end
        isfinite(s) || return NaN
        tau ./= s
        resample_indices!(indx, tau, o.resampling_method, rng, cdf, noise)
        filter_randn!(rng, E)
        lmul!(QL, E)
        S2 .= view(S, :, indx)
        if o.pruning
            S2_ .= view(S_, :, indx)
            evaluate_pruned!(tmp, tmp_, rf, buffer, pruned, S2, S2_, E)
        else
            evaluate!(tmp, rf.transition, buffer, S2, rf.state_steady_state, E)
        end
        take_states!(S, S_, tmp, tmp_, rf.mf0, nothing, o.pruning)
        y .= view(tmp, rf.mf1, :)
        log_weights!(lnw, y, observation, HL, constant)
        s = 0.0
        @inbounds for i in 1:N
            w1[i] = w[indx[i]]/tau[indx[i]]*(exp(lnw[i]) + 1e-99)
            s += w1[i]
        end
        lik[t] = log(s/N)
        isnan(lik[t]) && return NaN
        w .= w1 ./ s
        if resampling_due(o, w, T)
            resample_indices!(indx2, w, o.resampling_method, rng, cdf, noise)
            S2 .= view(S, :, indx2)
            S, S2 = S2, S
            if o.pruning
                S2_ .= view(S_, :, indx2)
                S_, S2_ = S2_, S_
            end
            fill!(w, 1/N)
        end
    end
    return 0.0
end

# prior*likelihood + 1e-99 for each particle: the density of a mixture (matlab/nonlinear-filters/probability.m, third output, Dynare 7.2)
function mixture_density!(density::Vector{Float64}, weights, means, factors, X, D)
    fill!(density, 0.0)
    for k in axes(means, 2)
        L = view(factors, :, :, k)
        D .= X .- view(means, :, k)
        ldiv!(LowerTriangular(L), D)
        c = gaussian_constant(L)
        @inbounds for i in axes(X, 2)
            s = 0.0
            for a in axes(X, 1)
                s += D[a, i]^2
            end
            density[i] += weights[k]*(exp(-0.5*s)/c + 1e-99)
        end
    end
    density .+= 1e-99
    return density
end

"""
    gaussian_mixture_filter!(lik, rf, Y, options, rng)

`filter_algorithm = gmf`. Ported from matlab/nonlinear-filters/gaussian_mixture_filter.m, gaussian_mixture_filter_bank.m, gaussian_mixture_densities.m and probability.m
(Dynare 7.2): the distribution of the states is a mixture of `mixture_state_variables` normal distributions, that of the shocks one of
as many as there are nodes in `proposal_approximation` (with `mixture_structural_shocks = 1` each has the covariance of the shocks, with another value that
covariance divided by its weight); a Kalman step for each combination gives the proposal. (MATLAB's branch for `distribution_approximation = montecarlo`, with
importance_sampling.m, probability3.m and fit_gaussian_mixture, can't be reached: the filter refuses the option at its start.)
"""
function gaussian_mixture_filter!(lik::Vector{Float64}, rf::ReducedForm, Y::Matrix{Float64}, o::NonlinearFilterOptions, rng)
    ns, p, nx = state_nbr(rf), observed_nbr(rf), shock_nbr(rf)
    G = o.mixture_state_variables
    points2 = sigma_points(o.distribution, ns, o)
    HL = reduced_rank_cholesky!(zeros(p, p), rf.H, FILTER_ERROR_VARIANCE)
    QL = reduced_rank_cholesky!(zeros(nx, nx), rf.Q, FILTER_SHOCK_VARIANCE)
    root = ElementwiseRoot(rf.H)
    L0 = reduced_rank_cholesky!(zeros(ns, ns), rf.initial_variance, FILTER_STATE_VARIANCE)
    # the mixture of the states
    weights = fill(1/G, G)
    means = [rf.initial_mean[a] + L0[a, a]*(g - (G + 1)/2)/10 for a in 1:ns, g in 1:G]
    factors = zeros(ns, ns, G)
    for g in 1:G
        factors[:, :, g] .= L0 ./ sqrt(G)
    end
    # the mixture of the shocks
    shocks = sigma_points(o.proposal, nx, o)
    I = size(shocks.nodes, 2)
    shock_means = QL*shocks.nodes
    shock_factors = zeros(nx, nx, I)
    for i in 1:I
        shock_factors[:, :, i] .= o.mixture_structural_shocks == 1 ? QL : QL ./ sqrt(shocks.wm[i])
    end
    points = sigma_points(o.proposal, ns + nx, o)
    N, N2 = size(points.nodes, 2), size(points2.nodes, 2)
    node_x, node_u = points.nodes[1:ns, :], points.nodes[ns+1:end, :]
    k = KalmanStep(ns, p, points)
    nodes = NodeStates(rf, N)
    buffer = PolynomialBuffer(rf.transition.n, o.order)
    J = G*I
    prior_w, prior_m, prior_L = zeros(J), zeros(ns, J), zeros(ns, ns, J)
    post_w, post_m, post_L = zeros(J), zeros(ns, J), zeros(ns, ns, J)
    P, D, y = zeros(ns, N2), zeros(ns, N2), zeros(p, N2)
    w, density = zeros(N2), zeros(N2)
    sample = zeros(J)
    indx, cdf, noise, u = zeros(Int, J), zeros(J), zeros(J), zeros(J)
    for t in axes(Y, 2)
        observation = view(Y, :, t)
        # gaussian_mixture_filter_bank.m, for each combination
        for i in 1:I, g in 1:G
            q = g + (i - 1)*G
            mul!(nodes.S, view(factors, :, :, g), node_x)
            nodes.S .+= view(means, :, g)
            mul!(nodes.E, view(shock_factors, :, :, i), node_u)
            nodes.E .+= view(shock_means, :, i)
            evaluate!(nodes.tmp, rf.transition, buffer, nodes.S, rf.state_steady_state, nodes.E)
            kalman_step!(k, nodes.tmp, rf, observation, points, HL; predicted = true) ||
                throw(NonlinearFilterError("gaussian_mixture_filter: the covariance matrix of the observed variables is not positive definite"))
            if !points.square_root
                symmetrize!(k.Pf)
                reduced_rank_cholesky!(k.Lf, k.Pf, "gaussian_mixture_filter: the updated covariance matrix of the states")
            end
            prior_w[q] = weights[g]*shocks.wm[i]
            prior_m[:, q] .= k.x
            reduced_rank_cholesky!(view(prior_L, :, :, q), k.Pxx, "gaussian_mixture_filter: the predicted covariance matrix of the states")
            post_w[q] = prior_w[q]*observation_density(k)
            post_m[:, q] .= k.xf
            post_L[:, :, q] .= k.Lf
        end
        prior_w ./= sum(prior_w)
        post_w ./= sum(post_w)
        for q in 1:J
            mul!(P, view(post_L, :, :, q), points2.nodes)
            P .+= view(post_m, :, q)
            mixture_density!(w, prior_w, prior_m, prior_L, P, D)
            mixture_density!(density, post_w, post_m, post_L, P, D)
            w ./= density
            multiply_by_likelihood!(w, rf, root, buffer, P, observation, y)
            sample[q] = post_w[q]*dot(points2.wm, w)
        end
        s = sum(sample)
        lik[t] = log_density(s)
        isfinite(s) || return NaN
        sample ./= s
        # G of the resampled components, at random
        filter_rand!(rng, u)
        order = sortperm(u; alg = MergeSort)
        resample_indices!(indx, sample, o.resampling_method, rng, cdf, noise)
        for g in 1:G
            q = indx[order[g]]
            means[:, g] .= view(post_m, :, q)
            factors[:, :, g] .= view(post_L, :, :, q)
        end
        fill!(weights, 1/G)
    end
    return 0.0
end

"""
    conditional_particle_filter!(lik, rf, Y, options, rng)

`filter_algorithm = cpf`. Ported from matlab/nonlinear-filters/conditional_particle_filter.m (Dynare 7.2): each particle is drawn from a normal proposal given by a Kalman
step from its past state, with the nodes of `proposal_approximation` for the shocks. The weights are those of Amisano and Tristani (2010), the density of the
observation, or those of Murray, Jones and Parslow (2013). For the latter with the cubature or Monte Carlo nodes MATLAB factorizes `dState*dState'`,
nodes by nodes, for the predicted covariance: it is singular, and the likelihood `-Inf`.
"""
function conditional_particle_filter!(lik::Vector{Float64}, rf::ReducedForm, Y::Matrix{Float64}, o::NonlinearFilterOptions, rng)
    ns, p, nx, T, N = state_nbr(rf), observed_nbr(rf), shock_nbr(rf), size(Y, 2), o.number_of_particles
    HL = chol_lower(rf.H, FILTER_ERROR_VARIANCE)
    L0 = chol_lower(rf.initial_variance, FILTER_STATE_VARIANCE)
    QL = chol_lower(rf.Q, FILTER_SHOCK_VARIANCE)
    P = zeros(ns, N)
    filter_randn!(rng, P)
    lmul!(LowerTriangular(L0), P)
    P .+= rf.initial_mean
    montecarlo = o.proposal == :montecarlo
    points = montecarlo ? SigmaPoints(zeros(nx, N ÷ 10), fill(10/N, N ÷ 10), fill(10/N, N ÷ 10), true) : sigma_points(o.proposal, nx, o)
    mjp = o.cpf_weights == :murrayjonesparslow
    n = size(points.nodes, 2)
    draws = zeros(montecarlo ? n : 0, nx)
    E = QL*points.nodes
    tmp = zeros(length(rf.steady_state), n)
    k = KalmanStep(ns, p, points)
    buffer = PolynomialBuffer(rf.transition.n, o.order)
    w = fill(1/N, N)
    indx, cdf, noise, P2 = zeros(Int, N), zeros(N), zeros(N), zeros(ns, N)
    x, z, yhat, Lp = zeros(ns, 1), zeros(ns), zeros(p, 1), zeros(ns, ns)
    for t in 1:T
        observation = view(Y, :, t)
        failed = false
        for i in 1:N
            if montecarlo
                filter_randn!(rng, draws)
                mul!(E, QL, draws')
            end
            @inbounds for a in 1:ns
                x[a] = P[a, i]
            end
            evaluate!(tmp, rf.transition, buffer, x, rf.state_steady_state, E)
            ok = kalman_step!(k, tmp, rf, observation, points, HL)
            if !points.square_root && ok
                symmetrize!(k.Pf)
                ok = cholesky_lower!(k.Lf, k.Pf)
            end
            if !ok || mjp && points.square_root
                # MATLAB goes on with the other particles, then stops
                failed = true
                break
            end
            mjp || (w[i] *= observation_density(k))
            filter_randn!(rng, z)
            @inbounds for a in 1:ns
                s = k.xf[a]
                for b in 1:a
                    s += k.Lf[a, b]*z[b]
                end
                P[a, i] = s
                x[a] = s
            end
            if mjp
                symmetrize!(k.Pxx)
                if !cholesky_lower!(Lp, k.Pxx)
                    failed = true
                    break
                end
                evaluate!(yhat, rf.measurement, buffer, x, rf.state_steady_state, nothing)
                @inbounds for a in 1:p
                    k.e[a] = yhat[a] - observation[a]
                end
                likelihood = gaussian_density_point!(HL, k.e)
                @inbounds for a in 1:ns
                    z[a] = x[a] - k.x[a]
                end
                prior = gaussian_density_point!(Lp, z)
                @inbounds for a in 1:ns
                    z[a] = x[a] - k.xf[a]
                end
                posterior = gaussian_density_point!(k.Lf, z)
                w[i] *= likelihood*(prior/posterior)
            end
        end
        if failed
            lik[t] = -Inf
            return -Inf
        end
        s = 0.0
        @inbounds for v in w
            s += v
        end
        lik[t] = log(s)
        isfinite(s) || return NaN
        w ./= s
        if resampling_due(o, w, T)
            if o.resampling_method == :smooth
                smooth_resampling!(P, w, rng)
            else
                resample_indices!(indx, w, o.resampling_method, rng, cdf, noise)
                P2 .= view(P, :, indx)
                P, P2 = P2, P
            end
            fill!(w, 1/N)
        end
    end
    return 0.0
end

const FILTER_FUNCTIONS = Dict(:nlkf => nonlinear_kalman_filter!, :gf => gaussian_filter!, :sis => sequential_importance_particle_filter!,
                              :apf => auxiliary_particle_filter!, :gmf => gaussian_mixture_filter!, :cpf => conditional_particle_filter!)
