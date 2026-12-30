# The Sobol sequence of MATLAB Dynare 7.2: the MEX qmc_sequence. Ported from its source, mex/sources/sobol/{sobol.f08,sobol.hh,gaussian.hh,qmc_sequence.cc}
# (https://git.dynare.org/Dynare/dynare, tag 7.2):
#   sobol.f08: Copyright (C) 2004-2009 John Burkardt (after Bennett Fox), 2023-2026 Dynare Team, LGPL-3 or later;
#   the other files: Copyright (C) Dynare Team, GPL-3 or later.
# Parity test: test/parity/gsa_sobol.

include("sobol_tables.jl")

const SOBOL_MAX_DIMENSION = length(SOBOL_POLYNOMIALS)
const SOBOL_BITS = 62

# the direction numbers of dimension i, as integers over 2^62 (Bratley and Fox, 1988, section 2)
function sobol_directions!(v::Vector{Int64}, i::Int)
    v[1] = 1
    if i == 1
        fill!(v, 1)
    else
        poly = SOBOL_POLYNOMIALS[i]
        m = 63 - leading_zeros(poly)
        for j in 2:m
            column = SOBOL_INITIAL[j-1]
            v[j] = column[i - (SOBOL_MAX_DIMENSION - length(column))]
        end
        for j in m+1:SOBOL_BITS
            new = v[j-m]
            for k in 1:m
                isodd(poly >> (m - k)) && (new ⊻= v[j-k] << k)
            end
            v[j] = new
        end
    end
    for j in 1:SOBOL_BITS
        v[j] <<= SOBOL_BITS - j
    end
    return v
end

"""
    sobol_uniform!(A, seed = 1) -> A

The points `seed`, `seed + 1`, ... of the Sobol sequence in the unit hypercube, as MATLAB Dynare's `qmc_sequence(d, int64(seed), 0, n)'`: a row of `A` for each of the `n`
points, a column for each of the `d <= 1111` dimensions. Point 0 is the origin; the numbers are multiples of a power of 2, so the same bit for bit.
"""
function sobol_uniform!(A::AbstractMatrix{Float64}, seed::Integer = 1)
    n, d = size(A)
    1 <= d <= SOBOL_MAX_DIMENSION || error("qmc_sequence: the dimension $d is not between 1 and $SOBOL_MAX_DIMENSION")
    first = max(Int64(seed), 0)
    v = Vector{Int64}(undef, SOBOL_BITS)
    for i in 1:d
        sobol_directions!(v, i)
        # the point `first`: the direction numbers at the bits of its Gray code
        x = zero(Int64)
        gray = first ⊻ (first >> 1)
        while gray != 0
            x ⊻= v[trailing_zeros(gray)+1]
            gray &= gray - 1
        end
        @inbounds for k in 1:n
            A[k, i] = x*2.0^-SOBOL_BITS
            x ⊻= v[trailing_ones(first + k - 1)+1]
        end
    end
    return A
end

# the inverse of the normal distribution function (gaussian.hh): Acklam's approximation and a step of Halley's method
function sobol_icdf(u::Float64)
    0 < u < 1 || return u == 0 ? -Inf : u == 1 ? Inf : 0.0
    tail(t) = (((((-7.784894002430293e-03*t - 3.223964580411365e-01)*t - 2.400758277161838e+00)*t - 2.549732539343734e+00)*t + 4.374664141464968e+00)*t + 2.938163982698783e+00)/
              ((((7.784695709041462e-03*t + 3.224671290700398e-01)*t + 2.445134137142996e+00)*t + 3.754408661907416e+00)*t + 1)
    if u < 0.02425
        g = tail(sqrt(-2*log(u)))
    elseif u <= 0.97575
        t = u - 0.5
        s = t*t
        g = (((((-3.969683028665376e+01*s + 2.209460984245205e+02)*s - 2.759285104469687e+02)*s + 1.383577518672690e+02)*s - 3.066479806614716e+01)*s + 2.506628277459239e+00)*t/
            (((((-5.447609879822406e+01*s + 1.615858368580409e+02)*s - 1.556989798598866e+02)*s + 6.680131188771972e+01)*s - 1.328068155288572e+01)*s + 1)
    else
        g = -tail(sqrt(-2*log(1 - u)))
    end
    e = (0.5*erfc(-g/sqrt(2)) - u)*sqrt(2*pi)*exp(0.5*g*g)
    return g - e/(1 + 0.5*g*e)
end

"""
    qmc_sequence(d, seed, type, n, extra = nothing) -> (points, next seed)

The function `qmc_sequence` of MATLAB Dynare 7.2: `n` points (columns) in dimension `d` (rows) from the Sobol sequence, from its point `seed` on; the next ones start at the `next seed`.

- `type = 0`: uniform in the unit hypercube, or between the columns of the `d x 2` matrix `extra`;
- `type = 1`: normal, independent with variance 1, or with the covariance matrix `extra*extra'` (`extra`: its lower Cholesky factor);
- `type = 2`: uniform on the hypersphere of radius 1, or `extra`.

Difference from MATLAB, whose function keeps its state from one call to the next: there, a call that goes on from the last point of the previous call (or later) in another dimension
starts from a wrong state.
"""
function qmc_sequence(d::Integer, seed::Integer, type::Integer, n::Integer, extra = nothing)
    type in 0:2 || error("qmc_sequence: the type of the sequence is 0 (uniform), 1 (normal) or 2 (on a hypersphere), not $type")
    n > 0 || error("qmc_sequence: the number of points has to be positive")
    type == 2 && d < 2 && error("qmc_sequence: a hypersphere needs a dimension above 1")
    X = permutedims(sobol_uniform!(Matrix{Float64}(undef, n, d), seed))
    next = max(Int64(seed), 0) + n
    if type == 0
        extra === nothing && return X, next
        size(extra) == (d, 2) || error("qmc_sequence: the bounds have to be a matrix with $d rows and 2 columns")
        return extra[:, 1] .+ (extra[:, 2] .- extra[:, 1]) .* X, next
    end
    X .= sobol_icdf.(X)
    if type == 1
        extra === nothing && return X, next
        size(extra) == (d, d) || error("qmc_sequence: the Cholesky factor has to be a square matrix of size $d")
        return extra*X, next
    end
    radius = something(extra, 1.0)
    radius > 0 || error("qmc_sequence: the radius has to be positive")
    foreach(x -> x .= radius .* x ./ sqrt(sum(abs2, x)), eachcol(X))
    return X, next
end
