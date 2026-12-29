# The random numbers of the filters and the resampling of the particles.

# The source of the random numbers: any AbstractRNG, or MATLAB's numbers (ReplayedDraws). Arrays are filled in memory order, as MATLAB's randn(m, n).
filter_randn!(rng::Random.AbstractRNG, A) = Random.randn!(rng, A)
filter_rand!(rng::Random.AbstractRNG, A) = Random.rand!(rng, A)
filter_rand(rng::Random.AbstractRNG) = rand(rng)

"""
    ReplayedDraws(values)

A source of random numbers for the nonlinear filters that gives `values` one after the other, whatever is asked for (normal or uniform numbers): the parity
tests replay with it the numbers that `randn` and `rand` returned in MATLAB. `position` is the number of values given.
"""
mutable struct ReplayedDraws
    values::Vector{Float64}
    position::Int
end
ReplayedDraws(values::AbstractVector{<:Real}) = ReplayedDraws(collect(Float64, values), 0)

function replay!(r::ReplayedDraws, A)
    n = length(A)
    r.position + n <= length(r.values) || error("ReplayedDraws: $(length(r.values)) values, more are needed")
    copyto!(A, 1, r.values, r.position + 1, n)
    r.position += n
    return A
end
filter_randn!(r::ReplayedDraws, A) = replay!(r, A)
filter_rand!(r::ReplayedDraws, A) = replay!(r, A)
function filter_rand(r::ReplayedDraws)
    r.position < length(r.values) || error("ReplayedDraws: $(length(r.values)) values, more are needed")
    r.position += 1
    return r.values[r.position]
end

# the effective number of particles (matlab/nonlinear-filters/neff.m, Dynare 7.2)
function effective_particles(weights::AbstractVector{Float64})
    s = 0.0
    @inbounds @simd for i in eachindex(weights)
        s += weights[i]^2
    end
    return 1/s
end

resampling_due(o::NonlinearFilterOptions, weights, T::Integer) =
    o.resampling == :systematic || o.resampling == :generic && effective_particles(weights) < o.resampling_threshold*T

"""
    resample_indices!(indx, weights, method, rng, cdf, noise)

The indices of the resampled particles. Ported from matlab/nonlinear-filters/resample.m and traditional_resampling.m (Dynare 7.2): `:kitagawa`, one uniform
number and evenly spaced points; `:stratified`, one uniform number for each particle. In MATLAB the latter is given in a column,
`noise.^(1./(n:-1:1))` is then a matrix, and the points are its last column's cumulated products, `cumprod(noise)`, not the ordered uniform numbers
meant. Reproduced. `cdf`, `noise`: buffers. (residual_resampling.m is never called: resample.m has a constant that excludes it.)
"""
function resample_indices!(indx::Vector{Int}, weights::AbstractVector{Float64}, method::Symbol, rng, cdf::Vector{Float64}, noise::Vector{Float64})
    n = length(weights)
    s = 0.0
    @inbounds for i in 1:n
        s += weights[i]
        cdf[i] = s
    end
    if method == :kitagawa
        u = filter_rand(rng)
        j = 1
        @inbounds for i in 1:n
            r = (i - 1 + u)/n
            # (j < n: the sum of the weights can be below 1 by its rounding; MATLAB stops there at an index out of bounds)
            while j < n && r > cdf[j]
                j += 1
            end
            indx[i] = j
        end
    else
        filter_rand!(rng, noise)
        r = 1.0
        @inbounds for i in 1:n
            r *= noise[i]
            # the number of elements of cdf below r, plus one
            indx[i] = min(searchsortedfirst(cdf, r), n)
        end
    end
    return indx
end

"""
    smooth_resampling!(P, weights, rng) -> P

New particles (the columns of `P`) from the smoothed distribution of the weighted ones, one orthogonal direction at a time. Ported from
matlab/nonlinear-filters/multivariate_smooth_resampling.m and univariate_smooth_resampling.m (Dynare 7.2). The directions are the eigenvectors of the
second moment of the particles, in LAPACK's order and with its signs, from its symmetric or its general solver as the computed matrix is exactly symmetric or not
(MATLAB's `eig`). These choices, which rounding makes, matter: each direction is sorted on its own and the new coordinates are put together by rank, so that the
joint distribution of the new particles depends on the relative signs of the eigenvectors.
"""
function smooth_resampling!(P::Matrix{Float64}, weights::Vector{Float64}, rng)
    d, n = size(P)
    A = P*(P ./ n)'
    all(isfinite, A) || throw(NonlinearFilterError("resampling_method = smooth: the particles are not finite"))
    if issymmetric(A)
        wr, V = LinearAlgebra.LAPACK.syev!('V', 'U', A)
        wi = zeros(0)
    else
        _, wr, wi, _, V, _ = LinearAlgebra.LAPACK.geevx!('B', 'N', 'V', 'N', A)
    end
    all(iszero, wi) && all(>(0), wr) ||
        throw(NonlinearFilterError("resampling_method = smooth: the second moment of the particles is not positive definite"))
    vectors = V .* sqrt.(wr)'
    X = (P'*vectors) ./ wr'
    new = zeros(n, d)
    order = zeros(Int, n)
    cdf = zeros(n + 1)
    for k in 1:d
        x = view(X, :, k)
        sortperm!(order, x; alg = MergeSort)
        # the weights between two successive particles, and their sums
        s = 0.0
        @inbounds for i in 1:n+1
            left = i == 1 ? 0.0 : weights[order[i-1]]
            right = i == n + 1 ? 0.0 : weights[order[i]]
            s += 0.5*(left + right)
            cdf[i] = s
        end
        u = filter_rand(rng)
        j = 1
        @inbounds for i in 1:n
            r = (i - 1 + u)/n
            while j <= n && r > cdf[j]
                j += 1
            end
            # r is between cdf[j-1] and cdf[j]
            new[i, k] = if j == 1
                x[order[1]]
            elseif j == n + 1
                x[order[n]]
            else
                a, b = x[order[j-1]], x[order[j]]
                width = 0.5*(weights[order[j-1]] + weights[order[j]])
                (b - a)*((r - cdf[j-1])/width) + a
            end
        end
    end
    mul!(P, vectors, new')
    return P
end
