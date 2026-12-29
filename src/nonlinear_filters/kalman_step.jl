# The sigma points and the Kalman step of the filters nlkf, gf, gmf and cpf.

"""
    SigmaPoints

The nodes (`nodes`: variables x nodes) of an approximation of a standard normal distribution, with their weights for the mean (`wm`) and for the covariance
(`wc`). `square_root`: whether the filters factorize the deviations (cubature and Monte Carlo) rather than the covariance matrices (unscented).
"""
struct SigmaPoints
    nodes::Matrix{Float64}
    wm::Vector{Float64}
    wc::Vector{Float64}
    square_root::Bool
end

"""
    sigma_points(method, n, options, rng, draws) -> SigmaPoints

The nodes for `n` variables: `:unscented` (matlab/nonlinear-filters/unscented_sigma_points.m, Dynare 7.2), `:cubature` (spherical_radial_sigma_points.m) or
`:montecarlo` (`draws` draws of `rng`, in MATLAB's order: node by node for each variable).
"""
function sigma_points(method::Symbol, n::Int, o::NonlinearFilterOptions, rng = nothing, draws::Int = o.number_of_particles)
    if method == :unscented
        lambda = o.unscented_alpha^2*(n + o.unscented_kappa) - n
        nodes = zeros(n, 2n + 1)
        c = sqrt(n + lambda)
        for i in 1:n
            nodes[i, 1+i] = c
            nodes[i, 1+n+i] = -c
        end
        wm = fill(1/(2*(n + lambda)), 2n + 1)
        wm[1] = lambda/(n + lambda)
        wc = copy(wm)
        wc[1] += 1 - o.unscented_alpha^2 + o.unscented_beta
        return SigmaPoints(nodes, wm, wc, false)
    elseif method == :cubature
        nodes = zeros(n, 2n)
        for i in 1:n
            nodes[i, i] = sqrt(n)
            nodes[i, n+i] = -sqrt(n)
        end
        w = fill(1/(2n), 2n)
        return SigmaPoints(nodes, w, w, true)
    end
    z = zeros(draws, n)
    filter_randn!(rng, z)
    w = fill(1/draws, draws)
    return SigmaPoints(permutedims(z), w, w, true)
end

"""
    KalmanStep(ns, p, points)

The buffers and the results of [`kalman_step!`](@ref) for `ns` states, `p` observed variables and the nodes `points`:

- `x`, `y`: the predicted means of the states and of the observed variables; `Pxx`: the predicted covariance of the states;
- `Lyy`: the lower Cholesky factor of the covariance of the observed variables; `e`: `Lyy` \\ (forecast error);
- `xf`, `Lf`: the updated mean and the lower factor of the updated covariance of the states.
"""
struct KalmanStep
    x::Vector{Float64}
    y::Vector{Float64}
    dx::Matrix{Float64}
    dy::Matrix{Float64}
    wx::Matrix{Float64}
    wy::Matrix{Float64}
    Pxx::Matrix{Float64}
    Pyy::Matrix{Float64}
    Pyx::Matrix{Float64}
    Lyy::Matrix{Float64}
    e::Vector{Float64}
    xf::Vector{Float64}
    Pf::Matrix{Float64}
    Lf::Matrix{Float64}
    big::Matrix{Float64}
    Lbig::Matrix{Float64}
end

function KalmanStep(ns::Int, p::Int, points::SigmaPoints)
    N = size(points.nodes, 2)
    big = points.square_root ? (N + p, p + ns) : (0, 0)
    points.square_root && N + p < p + ns &&
        throw(NonlinearFilterError("proposal_approximation: $N nodes are not enough for $ns states (MATLAB Dynare stops at an index out of bounds)"))
    return KalmanStep(zeros(ns), zeros(p), zeros(ns, N), zeros(p, N), zeros(ns, N), zeros(p, N), zeros(ns, ns), zeros(p, p), zeros(p, ns), zeros(p, p),
                      zeros(p), zeros(ns), zeros(ns, ns), zeros(ns, ns), zeros(big), zeros(big[2], big[2]))
end

"""
    kalman_step!(k::KalmanStep, tmp, rf, y, points, HL; predicted = false) -> Bool

The prediction and the update of the Kalman filter with the moments of the nodes (`tmp`: the variables of the next period at each node), given the observation `y`. `HL`: the
lower factor of `H`. The common part of nonlinear_kalman_filter.m, gaussian_filter_bank.m, gaussian_mixture_filter_bank.m and
conditional_particle_filter.m (Dynare 7.2). With `points.square_root` the factors come from the QR decomposition of the deviations stacked on `HL` (as in MATLAB, `HL` and not
its transpose: for correlated measurement errors the covariance is then `HL'HL`, not `H`), and `k.Pxx` is computed with `predicted` only; otherwise `k.Pf` is
the updated covariance, which the caller factorizes. False when the covariance of the observed variables is not positive definite.
"""
function kalman_step!(k::KalmanStep, tmp::Matrix{Float64}, rf::ReducedForm, y::AbstractVector{Float64}, points::SigmaPoints, HL::Matrix{Float64};
                      predicted::Bool = false)
    mf0, mf1 = rf.mf0, rf.mf1
    ns, p, N = length(mf0), length(mf1), size(tmp, 2)
    wm, wc = points.wm, points.wc
    fill!(k.x, 0.0)
    fill!(k.y, 0.0)
    @inbounds for i in 1:N
        w = wm[i]
        for a in 1:ns
            k.x[a] += w*tmp[mf0[a], i]
        end
        for a in 1:p
            k.y[a] += w*tmp[mf1[a], i]
        end
    end
    @inbounds for i in 1:N
        for a in 1:ns
            k.dx[a, i] = tmp[mf0[a], i] - k.x[a]
            k.wx[a, i] = wc[i]*k.dx[a, i]
        end
        for a in 1:p
            k.dy[a, i] = tmp[mf1[a], i] - k.y[a]
            k.wy[a, i] = wc[i]*k.dy[a, i]
        end
    end
    (!points.square_root || predicted) && mul!(k.Pxx, k.wx, k.dx')
    @inbounds for a in 1:p
        k.e[a] = y[a] - k.y[a]
    end
    if points.square_root
        big, L = k.big, k.Lbig
        fill!(big, 0.0)
        @inbounds for i in 1:N
            c = sqrt(wm[i])
            for a in 1:p
                big[i, a] = c*k.dy[a, i]
            end
            for a in 1:ns
                big[i, p+a] = c*k.dx[a, i]
            end
        end
        @inbounds for a in 1:p, b in 1:p
            big[N+b, a] = HL[b, a]
        end
        qr_lower!(L, big)
        @inbounds for a in 1:p, b in 1:p
            k.Lyy[b, a] = L[b, a]
        end
        @inbounds for a in 1:ns, b in 1:ns
            k.Lf[b, a] = L[p+b, p+a]
        end
        solve_lower!(k.Lyy, k.e)
        @inbounds for a in 1:ns
            s = k.x[a]
            for b in 1:p
                s += L[p+a, b]*k.e[b]
            end
            k.xf[a] = s
        end
        return all(isfinite, k.e)
    end
    mul!(k.Pyy, k.wy, k.dy')
    k.Pyy .+= rf.H
    mul!(k.Pyx, k.wy, k.dx')
    cholesky_lower!(k.Lyy, k.Pyy) || return false
    solve_lower!(k.Lyy, k.e)
    V = k.Pyx
    for a in 1:ns
        solve_lower!(k.Lyy, view(V, :, a))
    end
    @inbounds for a in 1:ns
        s = k.x[a]
        for b in 1:p
            s += V[b, a]*k.e[b]
        end
        k.xf[a] = s
    end
    @inbounds for a in 1:ns, c in 1:ns
        s = 0.0
        for b in 1:p
            s += V[b, c]*V[b, a]
        end
        k.Pf[c, a] = k.Pxx[c, a] - s
    end
    return true
end

# the normal density of the forecast error of the last step, plus 1e-99
observation_density(k::KalmanStep) = exp(-0.5*sum(abs2, k.e))/gaussian_constant(k.Lyy) + 1e-99
