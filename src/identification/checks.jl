# The checks of identification: ranks, parameters that are not identified, collinearity. Ported from MATLAB Dynare 7.2 (Dynare Team, GPL-3):
# matlab/+identification/checks.m, checks_via_subsets.m, bruteforce.m, cosn.m and vnorm.m.

"""
    collinearity(y, X) -> co

How well the columns of `X` explain `y`: the cosine of the angle between `y` and its projection on them (matlab/+identification/cosn.m, Dynare 7.2); 0 when the
projection is zero.

As MATLAB's `X\\y` for a rectangular `X`, a QR decomposition with column pivoting whose diagonal elements below `max(size(X))*eps` times the first count
as zero. Difference: for a square `X` MATLAB uses an LU decomposition, which gives 0 or a meaningless number when `X` is singular; here it is the
projection too.
"""
function collinearity(y::AbstractVector{Float64}, X::AbstractMatrix{Float64})
    ny = norm(y)
    (ny == 0 || isempty(X)) && return 0.0
    F = qr!(Matrix(X), ColumnNorm())
    d = abs.(diag(F.R))
    r = count(>(maximum(size(X))*eps()*d[1]), d)
    z = F.Q'*y
    return norm(view(z, 1:r))/ny
end

# collinearity(X[:, i], [X[:, j] rest]) for all pairs, with one decomposition of rest
function pairwise_collinearity(X::Matrix{Float64}, rest::Matrix{Float64})
    n = size(X, 2)
    P = fill(1.0, n, n)
    explained = zeros(n)          # the squared norm of the projections on rest
    R = copy(X)                   # what rest does not explain
    if !isempty(rest)
        F = qr(rest, ColumnNorm())
        d = abs.(diag(F.R))
        r = count(>(maximum((size(rest, 1), size(rest, 2) + 1))*eps()*d[1]), d)
        Z = F.Q'*X
        explained = Float64[sum(abs2, view(Z, 1:r, j)) for j in 1:n]
        R = Z[r+1:end, :]
    end
    tol = max(size(X, 1), size(rest, 2) + 1)*eps()
    total = Float64[norm(c) for c in eachcol(X)]
    left = Float64[norm(c) for c in eachcol(R)]
    for j in 1:n, i in 1:j-1
        # cosn([X(:, i), X(:, j), rest])
        e = explained[i]
        left[j] > tol*total[j] && (e += (dot(view(R, :, i), view(R, :, j))/left[j])^2)
        P[i, j] = P[j, i] = sqrt(e)/total[i]
    end
    return P
end

"""
    gram_multicollinearity(X, tol_sv) -> Mco, Pco

The multicollinearity coefficients `1 - 1/diag(inv(X))` of a normalized Gram matrix, from its eigenvalues. When the matrix is singular (eigenvalues within the rounding errors, those of the
`robust` tolerance of the rank), the coefficient of a parameter with an element above `tol_sv` in the null space is 1, its value for an exact zero, and the null space
doesn't count for the others. MATLAB's checks.m uses `inv`: the same for a regular matrix, but the inverse of a singular one is made of rounding errors, and a collinear parameter can
come out as not collinear (as2007_kronflags at the prior mean: 0.90 instead of 1).

`Pco`: the absolute correlations of the inverse. For a singular matrix their limit when all the zero eigenvalues go to zero together: those of the projection on the null space
for two parameters in it, 0 for a parameter in it and another one, and without the null space for two others.
"""
function gram_multicollinearity(X::Matrix{Float64}, tol_sv::Float64)
    F = eigen(Symmetric((X + X')/2))
    null = F.values .<= size(X, 1)*eps(maximum(F.values))
    V2 = abs2.(F.vectors)
    diagonal = vec(sum(V2[:, .!null] ./ F.values[.!null]'; dims = 2))
    collinear = vec(any(>(tol_sv^2), V2[:, null]; dims = 2))
    Mco = [c ? 1.0 : 1 - 1/d for (c, d) in zip(collinear, diagonal)]
    regular, zero = F.vectors[:, .!null], F.vectors[:, null]
    inverse, projection = (regular ./ F.values[.!null]')*regular', zero*zero'
    correlation(P, i, j) = min(abs(P[i, j])/sqrt(P[i, i]*P[j, j]), 1.0)
    Pco = [i == j ? 1.0 : collinear[i] != collinear[j] ? 0.0 : correlation(collinear[i] ? projection : inverse, i, j) for i in axes(X, 1), j in axes(X, 1)]
    return Mco, Pco
end

"""
    identification_checks(X, flag, tol_rank, tol_sv, npar) -> named tuple

The rank of the matrix `X` and the parameters behind a lack of rank, from the null space (the singular vectors of the zero singular values), and the
collinearity coefficients. `flag`: 0, the information matrix; 1, a Jacobian; 2, the Jacobian of the minimal system, whose first `npar` columns are the parameters; 3, a
Gram matrix. For the information matrix `Pco` are the correlations of its inverse, and `jweak` and `jweak_pair` are not computed (all false).
Ported from matlab/+identification/checks.m (Dynare 7.2); the fields are described in [`IdentificationResults`](@ref).
"""
function identification_checks(X::Matrix{Float64}, flag::Int, tol_rank::Union{Nothing, Float64}, tol_sv::Float64, npar::Int)
    sX = isempty(X) ? Float64[] : svdvals(X)
    tol = something(tol_rank, isempty(X) ? eps(0.0) : maximum(size(X))*eps(maximum(sX)))
    required = size(X, 2)
    Xpar = X[:, 1:npar]
    rest = flag == 2 ? X[:, npar+1:end] : zeros(size(X, 1), 0)
    ind1 = findall(c -> norm(c) >= eps(), collect(eachcol(Xpar)))
    nonzero(ind) = flag == 3 ? Xpar[ind, ind] : Xpar[:, ind]
    with_rest(Y) = flag == 2 ? [Y rest] : Y
    # the right singular vectors, all of them, and the condition number
    function decomposition(Y)
        isempty(Y) && return Matrix{Float64}(I, size(Y, 2), size(Y, 2)), 0.0
        F = svd(Y; full = size(Y, 1) < size(Y, 2))
        return Matrix(F.V), F.S[1]/F.S[end]
    end
    Xnz = nonzero(ind1)
    V, condX = decomposition(with_rest(Xnz))
    rankX = matlab_rank(sX, size(X), tol)
    if npar > 0 && rankX < required
        # the null vectors with one parameter only
        keep = trues(length(ind1))
        single = false
        for j in rankX+1:size(V, 2)
            large = abs.(view(V, :, j)) .> tol_sv
            count(large) == 1 || continue
            single = true
            keep .&= .!large[1:length(ind1)]
        end
        if single
            ind1 = ind1[keep]
            Xnz = nonzero(ind1)
            V, condX = decomposition(with_rest(Xnz))
        end
    end
    ind0 = [i in ind1 for i in 1:npar]
    n1 = length(ind1)

    Mco = fill(NaN, npar)
    Pco = fill(NaN, npar, npar)
    if flag in (0, 3)
        if n1 > 0
            G = Xpar[ind1, ind1]
            δ = sqrt.(diag(G))
            Mco[ind1], P = gram_multicollinearity(G ./ (δ*δ'), tol_sv)
            flag == 0 && (Pco[ind1, ind1] = P)
        end
    else
        for k in 1:n1
            Mco[ind1[k]] = collinearity(Xnz[:, k], with_rest(Xnz[:, setdiff(1:n1, k)]))
        end
    end
    # the sets of parameters: those with a zero column, then those of each null vector
    sets = BitVector[]
    if npar > 0 && (rankX < required || any(m -> 1 - m < tol, Mco))
        n1 < npar && push!(sets, .!ind0)
        for j in rankX+1:size(V, 2)
            s = falses(npar)
            s[ind1] = abs.(view(V, 1:n1, j)) .> tol_sv
            push!(sets, s)
        end
    end
    indno = isempty(sets) ? falses(1, npar) : BitMatrix(reduce(hcat, sets)')

    n1 > 0 && flag != 0 && (Pco[ind1, ind1] = pairwise_collinearity(Xnz, rest))
    weak(x) = x > 1 - tol
    jweak = flag == 0 ? falses(npar) : weak.(Mco)
    pairs = [i != j && jweak[min(i, j)] && weak(Pco[i, j]) for i in 1:npar, j in 1:npar]
    return (cond = condX, rank = rankX, ind0 = ind0, indno = indno, ino = length(sets), Mco = Mco, Pco = Pco, jweak = jweak, jweak_pair = identification_vech(pairs))
end

# the subsets of k elements of v, in the order of MATLAB's nchoosek
function subsets_of(v::Vector{Int}, k::Int)
    out = Vector{Int}[]
    n = length(v)
    k > n && return out
    c = collect(1:k)
    while true
        push!(out, v[c])
        i = k
        while i >= 1 && c[i] == n - k + i
            i -= 1
        end
        i == 0 && return out
        c[i] += 1
        for j in i+1:k
            c[j] = c[j-1] + 1
        end
    end
end

"""
    identification_checks_via_subsets(X, rest, rows, gram, o) -> (rank, problpars)

The rank of `[X rest]` and, when it isn't full, the sets of 1 to `max_dim_subsets_groups` parameters (columns of `X`) that are not identified: those whose
columns, with `rest`, don't have full rank, without the sets that contain a smaller one. `problpars[j]` has one set of `j` parameters per row. `gram`: `X` is a
Gram matrix (the submatrices of the sets then). `rows`: the number of rows with those that are zero, which counts for the default tolerance. Ported from
matlab/+identification/checks_via_subsets.m (Dynare 7.2).

Difference from MATLAB, a fault (pydynare's DYNARE_BUGS.md, #111): with the default `tol_rank = 'robust'` MATLAB compares the diagonal of the Gram matrix with
the characters of the word `robust`, so that when the rank of the spectrum's matrix is deficient every parameter is reported as not identified, and no larger
set. Here the tolerance for a Gram matrix is that of the rank of the whole matrix, for all its sets.
"""
function identification_checks_via_subsets(X::Matrix{Float64}, rest::Matrix{Float64}, rows::Int, gram::Bool, o::IdentificationOptions)
    n, nrest = size(X, 2), size(rest, 2)
    if !gram && size(X, 1) > n + nrest
        # the triangular factor has the same singular values, also for a choice of columns
        R = Matrix(qr([rest X]).R)
        X, rest = R[:, nrest+1:end], R[:, 1:nrest]
    end
    gram_tol = something(o.tol_rank, gram ? n*eps(opnorm(X)) : 0.0)
    rank_of(c) = gram ? matlab_rank(X[c, c], gram_tol) :
                 matlab_rank(isempty(X) ? Float64[] : svdvals([X[:, c] rest]), (rows, length(c) + nrest), o.tol_rank)
    full = rank_of(1:n)
    problpars = [zeros(Int, 0, j) for j in 1:o.max_dim_subsets_groups]
    full == n + nrest && return (rank = full, problpars = problpars)
    as_rows(sets, j) = isempty(sets) ? zeros(Int, 0, j) : permutedims(reduce(hcat, sets))
    single = gram ? findall(j -> abs(X[j, j]) < gram_tol, 1:n) : findall(j -> rank_of([j]) == nrest, 1:n)
    problpars[1] = as_rows([[j] for j in single], 1)
    length(single) == n + nrest - full && return (rank = full, problpars = problpars)
    others = setdiff(1:n, single)
    found = Vector{Int}[]
    for j in 2:min(length(others), o.max_dim_subsets_groups)
        new = filter(subsets_of(others, j)) do c
            !any(s -> issubset(s, c), found) && rank_of(c) < j + nrest
        end
        problpars[j] = as_rows(new, j)
        append!(found, new)
    end
    return (rank = full, problpars = problpars)
end

"""
    identification_bruteforce(J, max_dim, tol_deriv) -> pars, cosnJ

For each parameter (column of `J`) and each size from 1 to `max_dim`, the group of other parameters that explains its column best
([`collinearity`](@ref)): `cosnJ[i, k]` how well, `pars[i, k]` which parameters. A group that adds nothing (`tol_deriv`) to the one with a parameter less is
that one, with a `NaN` for the place left; all are `NaN` when nothing explains the column. Ported from matlab/+identification/bruteforce.m (Dynare 7.2).
"""
function identification_bruteforce(J::Matrix{Float64}, max_dim::Int, tol_deriv::Float64)
    n = size(J, 2)
    # the columns in the space that they span
    R = size(J, 1) > n ? Matrix(qr(J).R) : J
    cosnJ = zeros(n, max_dim)
    pars = Matrix{Vector{Float64}}(undef, n, max_dim)
    for k in 1:max_dim
        Threads.@threads for i in 1:n
            groups = subsets_of(setdiff(1:n, i), k)
            y = R[:, i]
            values = [collinearity(y, view(R, :, g)) for g in groups]
            best = argmax(values)
            cosnJ[i, k] = values[best]
            if cosnJ[i, k] <= tol_deriv
                pars[i, k] = fill(NaN, k)
            elseif k > 1 && cosnJ[i, k] - cosnJ[i, k-1] < tol_deriv
                pars[i, k] = [pars[i, k-1]; NaN]
                cosnJ[i, k] = cosnJ[i, k-1]
            else
                pars[i, k] = Float64.(groups[best])
            end
        end
    end
    return pars, cosnJ
end
