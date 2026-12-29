# Small factorizations for the nonlinear filters, in place and without allocations where the filters call them for each particle.

"""
    NonlinearFilterError(message)

A nonlinear filter that can't go on at the current parameters (MATLAB stops there with an error, for example "Matrix must be positive definite").
In an evaluation of the objective it is a rejection of the point; at the initial values the estimation stops with the message.
"""
struct NonlinearFilterError <: Exception
    message::String
end
Base.showerror(io::IO, e::NonlinearFilterError) = print(io, e.message)

# the lower Cholesky factor of `A` (its lower or upper triangle: `uplo`) in `L`; false if there is none
function cholesky_lower!(L::AbstractMatrix{Float64}, A::AbstractMatrix{Float64}, uplo::Symbol = :L)
    n = size(A, 1)
    @inbounds for j in 1:n
        s = A[j, j]
        for k in 1:j-1
            s -= L[j, k]^2
        end
        s > 0 || return false          # NaN too
        d = sqrt(s)
        L[j, j] = d
        for i in j+1:n
            t = uplo === :L ? A[i, j] : A[j, i]
            for k in 1:j-1
                t -= L[i, k]*L[j, k]
            end
            L[i, j] = t/d
        end
        for i in 1:j-1
            L[i, j] = 0.0
        end
    end
    return true
end

# MATLAB's chol(A)', an error if A is not positive definite
function chol_lower(A::AbstractMatrix{Float64}, what::AbstractString)
    L = zeros(size(A))
    cholesky_lower!(L, A, :U) || throw(NonlinearFilterError("$what is not positive definite"))
    return L
end

"""
    reduced_rank_cholesky!(L, A, what)

`reduced_rank_cholesky(A)'` of matlab/nonlinear-filters/reduced_rank_cholesky.m (Dynare 7.2) in `L`: the lower Cholesky factor of `A`. For a
singular `A` MATLAB returns a factor with fewer columns, which the filters can't use (their next product stops with an error of dimensions), unless
all the eigenvalues are above its tolerance: the factor is then the matrix of the eigenvectors times the square roots of the eigenvalues.
"""
function reduced_rank_cholesky!(L::AbstractMatrix{Float64}, A::AbstractMatrix{Float64}, what::AbstractString)
    cholesky_lower!(L, A, :U) && return L
    all(isfinite, A) || throw(NonlinearFilterError("$what has elements that are not finite"))
    F = eigen(Symmetric(Matrix(A)))
    n = length(F.values)
    top = maximum(F.values)
    tol = top > 0 ? sqrt(eps(top)*n*10) : Inf
    all(>(tol), F.values) || throw(NonlinearFilterError("$what is singular"))
    U = F.vectors
    for j in 1:n
        s = U[argmax(abs.(view(U, :, j))), j] < 0 ? -1.0 : 1.0
        L[:, j] .= s*sqrt(F.values[j]) .* view(U, :, j)
    end
    return L
end

"""
    qr_lower!(L, A) -> L

The transpose of the triangular factor of the QR decomposition of `A` (more rows than columns), with a positive diagonal
(matlab/estimation/qr2.m, Dynare 7.2), by Householder reflections; `A` is overwritten.
"""
function qr_lower!(L::AbstractMatrix{Float64}, A::AbstractMatrix{Float64})
    m, n = size(A)
    @inbounds for j in 1:n
        s = 0.0
        @simd for i in j:m
            s += A[i, j]^2
        end
        r = sqrt(s)
        a = A[j, j]
        if r > 0
            alpha = a > 0 ? -r : r
            v1 = a - alpha
            h = s - a*alpha               # v'v/2
            A[j, j] = v1
            for k in j+1:n
                t = 0.0
                @simd for i in j:m
                    t += A[i, j]*A[i, k]
                end
                t /= h
                @simd for i in j:m
                    A[i, k] -= t*A[i, j]
                end
            end
            sign = alpha < 0 ? -1.0 : 1.0
            L[j, j] = r
            for k in j+1:n
                L[k, j] = sign*A[j, k]
            end
        else
            L[j, j] = 0.0
            for k in j+1:n
                L[k, j] = A[j, k]
            end
        end
        for k in 1:j-1
            L[k, j] = 0.0
        end
    end
    return L
end

# x := L \ x, L lower triangular
function solve_lower!(L::AbstractMatrix{Float64}, x::AbstractVector{Float64})
    @inbounds for i in eachindex(x)
        t = x[i]
        for k in 1:i-1
            t -= L[i, k]*x[k]
        end
        x[i] = t/L[i, i]
    end
    return x
end

# the determinant of a triangular matrix in absolute value, times (2π)^(n/2)
function gaussian_constant(L::AbstractMatrix{Float64})
    n = size(L, 1)
    d = 1.0
    @inbounds for i in 1:n
        d *= L[i, i]
    end
    return abs((2π)^(n/2)*d)
end

"""
    gaussian_density!(density, L, mu, X, D)

The normal densities of the columns of `X`, with mean `mu` and lower Cholesky factor of the covariance `L`, plus 1e-99, in `density`. `D`: a buffer
of the size of `X`. Ported from matlab/nonlinear-filters/probability2.m (Dynare 7.2). As in MATLAB, for one variable the densities are all the
same number, that of the sum of squares over the columns (`sum` of a row).
"""
function gaussian_density!(density::AbstractVector{Float64}, L::AbstractMatrix{Float64}, mu::AbstractVector{Float64}, X::AbstractMatrix{Float64},
                           D::AbstractMatrix{Float64})
    D .= X .- mu
    ldiv!(LowerTriangular(L), D)
    c = gaussian_constant(L)
    if size(X, 1) == 1
        fill!(density, exp(-0.5*sum(abs2, D))/c + 1e-99)
        return density
    end
    @inbounds for i in axes(X, 2)
        s = 0.0
        for k in axes(X, 1)
            s += D[k, i]^2
        end
        density[i] = exp(-0.5*s)/c + 1e-99
    end
    return density
end

# the same for one point x (overwritten); mu may be nothing (zero)
function gaussian_density_point!(L::AbstractMatrix{Float64}, x::AbstractVector{Float64})
    solve_lower!(L, x)
    s = 0.0
    @inbounds for v in x
        s += v^2
    end
    return exp(-0.5*s)/gaussian_constant(L) + 1e-99
end
