# The Jacobians of identification, with respect to the studied parameters: the dynamic model, the reduced form, the moments and the
# spectrum of the observed variables, the minimal system. Ported from MATLAB Dynare 7.2 (Dynare Team, GPL-3): matlab/+identification/get_jacobians.m,
# get_minimal_state_representation.m and numerical_objective.m, and matlab/+pruned_SS/pruned_state_space_system.m at order 1 (orders 2 and 3: pruned_state_space_derivs.jl).

# matlab/dyn_vech.m: the upper triangle, column by column
identification_vech(X::AbstractMatrix) = [X[i, j] for j in axes(X, 2) for i in 1:j]

"""
    ObservedSystem

The state-space form at order 1 of the observed variables: `x = A x(-1) + B u`, `y = mean + C x(-1) + D u`, `Σ` the covariance of `u`; `V` the
covariance of `x` and `stationary` the observed variables that don't depend on a unit root (their moments; those of the others are `NaN`).
"""
struct ObservedSystem
    A::Matrix{Float64}
    B::Matrix{Float64}
    C::Matrix{Float64}
    D::Matrix{Float64}
    Σ::Matrix{Float64}
    mean::Vector{Float64}
    V::Matrix{Float64}
    stationary::Vector{Int}
end

# lyapunov_symm.m, with its scalar case, which has no test for a unit root
identification_lyapunov(A, Q, qz_criterium) =
    size(A, 1) == 1 ? (Q ./ (1 - A[1, 1]*A[1, 1]), zeros(1, 0)) : lyapunov_symmetric_unit_roots(A, Q; qz_criterium = qz_criterium)

function ObservedSystem(dr::StochSimulDecisionRule, Σ::Matrix{Float64}, obs::Vector{Int}, qz_criterium::Float64, schur_vec_tol::Float64)
    states = dr.nstatic .+ (1:dr.nspred)
    A, B, C, D = dr.ghx[states, :], dr.ghu[states, :], dr.ghx[obs, :], dr.ghu[obs, :]
    V, U = identification_lyapunov(A, B*Σ*B', qz_criterium)
    stationary = size(U, 2) == 0 ? collect(eachindex(obs)) : findall(r -> all(x -> abs(x) < schur_vec_tol, r), eachrow(C*U))
    m = dr.ys[dr.order_var][obs]
    m[setdiff(eachindex(obs), stationary)] .= NaN
    return ObservedSystem(A, B, C, D, copy(Σ), m, V, stationary)
end

"""
    SystemDerivatives

The derivatives of an [`ObservedSystem`](@ref) with respect to the studied parameters (last dimension).
"""
struct SystemDerivatives
    dA::Array{Float64, 3}
    dB::Array{Float64, 3}
    dC::Array{Float64, 3}
    dD::Array{Float64, 3}
    dΣ::Array{Float64, 3}
    dmean::Matrix{Float64}
    dV::Array{Float64, 3}
end

function SystemDerivatives(s::ObservedSystem, d::ParamsDerivs, dr::StochSimulDecisionRule, obs::Vector{Int}, qz_criterium::Float64)
    states = dr.nstatic .+ (1:dr.nspred)
    np = size(d.dghx, 3)
    dA, dB, dC, dD, dΣ = d.dghx[states, :, :], d.dghu[states, :, :], d.dghx[obs, :, :], d.dghu[obs, :, :], d.dSigma_e
    dmean = [zeros(length(obs), np - size(d.dYss, 2)) d.dYss[obs, :]]
    dmean[setdiff(eachindex(obs), s.stationary), :] .= NaN
    dV = zeros(size(dA))
    AV, BΣ = s.A*s.V, s.B*s.Σ
    for k in 1:np
        a = dA[:, :, k]*AV' + dB[:, :, k]*BΣ'
        dV[:, :, k] = identification_lyapunov(s.A, a + a' + s.B*dΣ[:, :, k]*s.B', qz_criterium)[1]
    end
    return SystemDerivatives(dA, dB, dC, dD, dΣ, dmean, dV)
end

# the elements that MATLAB counts as zero
numerical_zero!(X) = (X[abs.(X) .< 1e-12] .= 0.0; X)

"""
    second_moments(s, nlags, useautocorr) -> vector

`[vech(Γ(0)); vec(Γ(1)); ...; vec(Γ(nlags))]`, the covariances and autocovariances of the observed variables (with `useautocorr` the
autocorrelations instead of the autocovariances), `NaN` for the nonstationary ones.
"""
function second_moments(s::ObservedSystem, nlags::Int, useautocorr::Bool)
    n = size(s.C, 1)
    i = s.stationary
    C, D = s.C[i, :], s.D[i, :]
    Γ0 = fill(NaN, n, n)
    Γ0[i, i] = numerical_zero!(C*s.V*C' + D*s.Σ*D')
    out = identification_vech(Γ0)
    σ = sqrt.(diag(Γ0)[i])
    x = s.A*s.V*C' + s.B*s.Σ*D'
    for _ in 1:nlags
        Γ = fill(NaN, n, n)
        Γ[i, i] = useautocorr ? (C*x) ./ (σ*σ') : C*x
        append!(out, vec(Γ))
        x = s.A*x
    end
    return out
end

"""
    second_moments_jacobian(s, d, nlags, useautocorr) -> matrix

The derivatives of [`second_moments`](@ref) with respect to the parameters. As in MATLAB the first block is that of the covariances with
`useautocorr` too.
"""
function second_moments_jacobian(s::ObservedSystem, d::SystemDerivatives, nlags::Int, useautocorr::Bool)
    n = size(s.C, 1)
    np = size(d.dA, 3)
    i = s.stationary
    C, D = s.C[i, :], s.D[i, :]
    CV, DΣ, BΣ, AV = C*s.V, D*s.Σ, s.B*s.Σ, s.A*s.V
    Γ0 = numerical_zero!(CV*C' + DΣ*D')
    σ = sqrt.(diag(Γ0))
    x0 = AV*C' + BΣ*D'
    nv = n*(n + 1) ÷ 2
    J = zeros(nv + nlags*n^2, np)
    for k in 1:np
        dA, dB, dC, dD, dΣ, dV = d.dA[:, :, k], d.dB[:, :, k], d.dC[i, :, k], d.dD[i, :, k], d.dΣ[:, :, k], d.dV[:, :, k]
        a = dC*CV' + dD*DΣ'
        dΓ = fill(NaN, n, n)
        dΓ[i, i] = numerical_zero!(a + a' + C*dV*C' + D*dΣ*D')
        J[1:nv, k] = identification_vech(dΓ)
        dσ = diag(dΓ)[i] ./ (2 .* σ)
        ds = dσ*σ' + σ*dσ'
        x = x0
        dx = dA*s.V*C' + s.A*dV*C' + AV*dC' + dB*DΣ' + s.B*dΣ*D' + BΣ*dD'
        for l in 1:nlags
            Γ, dΓl = C*x, dC*x + C*dx
            useautocorr && (dΓl = (dΓl .* (σ*σ') - ds .* Γ) ./ (σ*σ') .^ 2)
            full = fill(NaN, n, n)
            full[i, i] = dΓl
            J[nv+(l-1)*n^2+1:nv+l*n^2, k] = vec(full)
            dx = dA*x + s.A*dx
            x = s.A*x
        end
    end
    return J
end

# at orders 2 and 3: those of the pruned state space (pruned_state_space_system, with at least nlags lags)
pruned_moments(P::NamedTuple, nlags::Int, useautocorr::Bool) = [identification_vech(P.Var_y); vec((useautocorr ? P.Corr_yi : P.Var_yi)[:, :, 1:nlags])]
function pruned_moments_jacobian(P::NamedTuple, nlags::Int, useautocorr::Bool)
    d = useautocorr ? P.dCorr_yi : P.dVar_yi
    return reduce(hcat, [[identification_vech(view(P.dVar_y, :, :, k)); vec(d[:, :, 1:nlags, k])] for k in axes(P.dVar_y, 3)])
end

# the pruned state space as a system of the observed variables, for the spectrum, and its derivatives
pruned_observed_system(P::NamedTuple, s::NamedTuple = P.spectral) = ObservedSystem(s.A, P.B, s.C, P.D, s.Varinov, P.E_y, zeros(0, 0), collect(eachindex(P.E_y)))
pruned_system_derivatives(P::NamedTuple, s::NamedTuple = P.spectral) = SystemDerivatives(s.dA, P.dB, s.dC, P.dD, s.dVarinov, P.dE_y, zeros(0, 0, 0))
function pruned_observed_system(P::NamedTuple, Σ::Matrix{Float64})
    A, C, Varinov = pruned_spectral_form(length(P.indx), P.A, P.B, P.C, P.D, P.Varinov, P.E_inovzlag1, Σ)
    return pruned_observed_system(P, (A = A, C = C, Varinov = Varinov))
end

spectrum_frequencies(grid_nbr::Int) = [π*k/(grid_nbr ÷ 2) for k in 0:grid_nbr÷2]

# the Gram matrix over the frequencies from -π to π: those above 0 count twice (symmetry); add!(M, k) fills M, the derivatives of the vectorized
# spectral density at frequency k (n² x np, complex)
function spectrum_gram(add!, n2::Int, np::Int, nfreq::Int)
    G = zeros(np, np)
    M = zeros(ComplexF64, n2, np)
    for k in 1:nfreq
        add!(M, k)
        R, S = real(M), imag(M)
        w = k == 1 ? 1.0 : 2.0
        mul!(G, R', R, w, 1.0)
        mul!(G, S', S, w, 1.0)
    end
    G .*= 2π/(2nfreq - 1)
    return G
end

"""
    spectrum_jacobian(s, d, grid_nbr) -> G

The matrix of Qu and Tkachenko (2012) without the mean: the sum over the frequencies of `[-π, π]` of `dΩ'dΩ`, `Ω = T Σ T*/2π` the spectral density of the
observed variables and `T(ω) = D + C (e^{iω} I - A)⁻¹ B`. MATLAB's three computations of analytic derivatives (modes 0, -2 and 1) are the same matrix.
"""
function spectrum_jacobian(s::ObservedSystem, d::SystemDerivatives, grid_nbr::Int)
    n, nz = size(s.C)
    np = size(d.dA, 3)
    freqs = spectrum_frequencies(grid_nbr)
    # the derivatives that are not zero
    system = [any(!iszero, view(x, :, :, k)) for k in 1:np, x in (d.dA, d.dB, d.dC, d.dD, d.dΣ)]
    slices = [ntuple(j -> (d.dA, d.dB, d.dC, d.dD, d.dΣ)[j][:, :, k], 5) for k in 1:np]
    return spectrum_gram(n^2, np, length(freqs)) do M, f
        Z = cis(freqs[f])*I - s.A
        F = lu(Z; check = false)
        # a unit root: no spectral density at this frequency (MATLAB's division by a singular matrix gives NaN too)
        if nz > 0 && !(issuccess(F) && LinearAlgebra.LAPACK.gecon!('1', F.factors, opnorm(Z, 1)) >= eps())
            fill!(M, NaN)
            return nothing
        end
        Y = F\s.B
        X = (F'\Matrix{ComplexF64}(s.C'))'
        T = s.D + s.C*Y
        ΣT = s.Σ*T'
        for k in 1:np
            dA, dB, dC, dD, dΣ = slices[k]
            dΩ = zeros(ComplexF64, n, n)
            if any(view(system, k, 1:4))
                dT = dD + dC*Y + (X*dA)*Y + X*dB
                a = dT*ΣT
                dΩ .+= a .+ a'
            end
            system[k, 5] && (dΩ .+= T*dΣ*T')
            M[:, k] .= vec(dΩ) ./ 2π
        end
    end
end

"""
    spectral_density(s, grid_nbr) -> vector

The spectral density of the observed variables, vectorized, one frequency after the other. For the finite differences of mode -1.
"""
function spectral_density(s::ObservedSystem, grid_nbr::Int)
    n = size(s.C, 1)
    freqs = spectrum_frequencies(grid_nbr)
    out = zeros(ComplexF64, n^2*length(freqs))
    for (k, ω) in enumerate(freqs)
        T = s.D + s.C*((cis(ω)*I - s.A)\s.B)
        out[(k-1)*n^2+1:k*n^2] = vec(T*s.Σ*T') ./ 2π
    end
    return out
end

#############################################################################################
# The minimal system
#############################################################################################

# MATLAB's rank(X) and rank(X, tol)
matlab_rank(s::Vector{Float64}, dims, tol::Nothing = nothing) = isempty(s) ? 0 : count(>(maximum(dims)*eps(maximum(s))), s)
matlab_rank(s::Vector{Float64}, dims, tol::Float64) = count(>(tol), s)
matlab_rank(X::AbstractMatrix, tol = nothing) = matlab_rank(isempty(X) ? Float64[] : svdvals(X), size(X), tol)

# whether the states are controllable and observable: the ranks of [B AB A²B ...] and [C; CA; CA²; ...]
function is_minimal_system(A, B, C)
    n = size(A, 1)
    CC, OO = [B], [C]
    for k in 1:n-1
        P = A^k
        push!(CC, P*B)
        push!(OO, C*P)
    end
    return matlab_rank(reduce(hcat, CC)) == n && matlab_rank(reduce(vcat, OO)) == n
end

# Rosenbrock's controllability staircase (get_minimal_state_representation.m): the orthogonal t for which the last rows of t*A*t' and t*B are the
# controllable states, and their number
function controllability_staircase(A::Matrix{Float64}, B::Matrix{Float64}, tol::Float64)
    n = size(A, 1)
    p = Matrix{Float64}(I, n, n)
    a, b = A, B
    controllable = 0
    for _ in 1:n
        u = svd(b; full = true).U[:, end:-1:1]
        ub = u'*b
        ρ = matlab_rank(ub, tol)
        σ = size(ub, 1) - ρ
        done = controllable
        controllable += ρ
        (ρ == 0 || σ == 0) && break
        x = u'*a*u
        a, b = x[1:σ, 1:σ], x[1:σ, σ+1:σ+ρ]
        p = p*[u zeros(size(u, 1), done); zeros(done, size(u, 2)) Matrix{Float64}(I, done, done)]
    end
    return Matrix(p'), controllable
end

"""
    minimal_state_space(A, B, C, dA, dB, dC) -> (A, B, C, dA, dB, dC) or nothing

The states that are both controllable and observable, and the derivatives of their system; `nothing` if the reduced system isn't minimal. Ported from
matlab/+identification/get_minimal_state_representation.m (Dynare 7.2): when the system isn't minimal the controllability staircase, then the observability
staircase, both with the tolerance 1e-7, take the other states out. The basis of the states is one of many: that of the singular value decompositions.

Difference from MATLAB, a fault (pydynare's DYNARE_BUGS.md, #729): there the derivatives are those of the *first* states of the controllability staircase,
the uncontrollable ones, while the system keeps the last ones, and the observability staircase is not applied to them. So the derivatives are not those of the
minimal system, and parameters that are not identified can pass for identified (Smets and Wouters). Here they are those of the states that are kept.
MATLAB's second method (a search over the states when the first one raises an error) is not ported.
"""
function minimal_state_space(A, B, C, dA, dB, dC)
    is_minimal_system(A, B, C) && return A, B, C, dA, dB, dC
    n = size(A, 1)
    t, k = controllability_staircase(A, B, 1e-7)
    P = t[n-k+1:n, :]
    if k > 0
        t2, k2 = controllability_staircase(Matrix((P*A*P')'), Matrix((C*P')'), 1e-7)
        P = t2[k-k2+1:k, :]*P
    end
    a, b, c = P*A*P', P*B, C*P'
    is_minimal_system(a, b, c) || return nothing
    m, np = size(a, 1), size(dA, 3)
    da, db, dc = zeros(m, m, np), zeros(m, size(B, 2), np), zeros(size(C, 1), m, np)
    for j in 1:np
        da[:, :, j] = P*dA[:, :, j]*P'
        db[:, :, j] = P*dB[:, :, j]
        dc[:, :, j] = dC[:, :, j]*P'
    end
    return a, b, c, da, db, dc
end

"""
    minimal_system_jacobian(s, d) -> matrix or nothing

The matrix of Komunjer and Ng (2011) with the mean of the observed variables on top: the derivatives of the minimal system with respect to the parameters, then
with respect to the changes of basis of its states and of its shocks. `nothing`, with MATLAB's message, when there are more shocks than observed
variables or no minimal system.
"""
function minimal_system_jacobian(s::ObservedSystem, d::SystemDerivatives)
    ny, nu = size(s.D)
    np = size(d.dA, 3)
    if ny < nu
        print("WARNING: Komunjer and Ng (2011) failed:\n",
              "       There are more shocks and measurement errors than observables, this is not implemented (yet).\n",
              "       Skip identification analysis based on minimal state space system.\n")
        return nothing
    end
    system = minimal_state_space(s.A, s.B, s.C, d.dA, d.dB, d.dC)
    if system === nothing
        print("WARNING: Komunjer and Ng (2011) failed:\n", "         Conditions for minimality are not fullfilled:\n",
              "         Skip identification analysis based on minimal state space system.\n")
        return nothing
    end
    A, B, C, dA, dB, dC = system
    nx = size(A, 1)
    Ix, Iu = Matrix{Float64}(I, nx, nx), Matrix{Float64}(I, nu, nu)
    columns(x) = reshape(x, size(x, 1)*size(x, 2), np)
    lower = [i + (j - 1)*nu for j in 1:nu for i in j:nu]
    # the pseudo-inverse of the duplication matrix: vech(X) of the lower triangle from vec(X) of a symmetric X
    E = zeros(length(lower), nu^2)
    for (r, l) in enumerate(lower)
        i, j = mod1(l, nu), cld(l, nu)
        E[r, i+(j-1)*nu] += 0.5
        E[r, j+(i-1)*nu] += 0.5
    end
    nv = length(lower)
    L = [columns(dA); columns(dB); columns(dC); columns(d.dD); columns(d.dΣ)[lower, :]]
    T = [kron(A', Ix) - kron(Ix, A); kron(B', Ix); -kron(Ix, C); zeros(ny*nu + nv, nx^2)]
    U = [zeros(nx^2, nu^2); kron(Iu, B); zeros(ny*nx, nu^2); kron(Iu, s.D); -2 .* E*kron(s.Σ, Iu)]
    return [d.dmean zeros(ny, nx^2 + nu^2); L T U]
end

#############################################################################################
# All of them
#############################################################################################

# two-sided finite differences of f(decision rule, covariance of the shocks) at the parameters x (fjaco.m, numerical_objective.m)
function system_differences(f, context::Context, p::IdentificationParameters, params::Vector{Float64}, o::IdentificationOptions,
                            options::StochSimulOptions, start::Vector{Float64}; dynatol_x::Float64 = 1e-5)
    context = deepcopy(context)
    model_params = copy(context.work.params)
    ws, css_ws = StochSimulWs(context, 1).dynamicws, ComputeStochSimulWs(context)
    function value(k, x)
        y = copy(params)
        y[k] = x
        copyto!(context.work.params, model_params)
        set_identification_parameters!(context, p, y)
        dr = try
            identification_solution!(context, ws, css_ws, options, start)
        catch e
            info = osr_failure(e, context, options)
            info === nothing && rethrow()
            error("identification: the model can't be solved with $(p.names[k]) = $x, a point of the two-sided finite differences (info = $(info[1])). Use " *
                  "analytic derivatives (analytic_derivation_mode = 0) or change its value.")
        end
        return f(dr, context.models[1].Sigma_e)
    end
    return reduce(hcat, map(eachindex(params)) do k
        x1, x0, h = difference_points(params[k], dynatol_x)
        (value(k, x1) - value(k, x0)) ./ h
    end)
end

# the values that mode -1 differentiates: the second moments, and the spectral density
function second_moments_function(J, nlags::Int, o::IdentificationOptions, qz_criterium::Float64)
    return function (dr, Σ)
        o.order == 1 && return second_moments(ObservedSystem(dr, Σ, J.obs, qz_criterium, o.schur_vec_tol), nlags, o.useautocorr)
        return pruned_moments(pruned_state_space_system(dr, Σ, J.obs, nlags; qz_criterium = qz_criterium), nlags, o.useautocorr)
    end
end
function spectral_density_function(J, o::IdentificationOptions, qz_criterium::Float64)
    return (dr, Σ) -> spectral_density(o.order == 1 ? ObservedSystem(dr, Σ, J.obs, qz_criterium, o.schur_vec_tol) :
                                       pruned_observed_system(pruned_state_space_system(dr, Σ, J.obs, 0; qz_criterium = qz_criterium), Σ), o.grid_nbr)
end

# the moments and their Jacobian with nlags lags; J: the system and its derivatives
function identification_moments(context::Context, p::IdentificationParameters, params::Vector{Float64}, J, nlags::Int, o::IdentificationOptions,
                                options::StochSimulOptions, start::Vector{Float64})
    s, d = J.system, J.derivatives
    numerical() = system_differences(second_moments_function(J, nlags, o, options.LRE_options.generalized_schur.criterium), context, p, params, o, options, start)
    if o.order > 1
        P = size(J.pruned.Var_yi, 3) >= nlags ? J.pruned : J.pruned_with_lags(nlags)
        return [P.E_y; pruned_moments(P, nlags, o.useautocorr)],
               [P.dE_y; o.analytic_derivation_mode == -1 ? numerical() : pruned_moments_jacobian(P, nlags, o.useautocorr)]
    end
    second = o.analytic_derivation_mode == -1 ? numerical() : second_moments_jacobian(s, d, nlags, o.useautocorr)
    return [s.mean; second_moments(s, nlags, o.useautocorr)], [d.dmean; second]
end

# the rows that orders 2 and 3 add to the dynamic model and to the reduced form
function higher_order_rows(J, H::HigherOrderParamsDerivs, dr::StochSimulDecisionRule, shocks::Int)
    fields = H.order == 2 ? RULE_ORDER2 : (RULE_ORDER2..., RULE_ORDER3...)
    np = size(J.dREDUCEDFORM, 2)
    rows(q) = (d = getfield(H, Symbol(:d, q)); q == :ghs2 ? d : reshape(d, size(d, 1)*size(d, 2), np))
    tensors = H.order == 2 ? (H.g2,) : (H.g2, H.g3)
    column(x) = ((i, j, v) = findnz(x); sparsevec(i .+ (j .- 1).*size(x, 1), v, length(x)))
    derivatives(t) = reduce(hcat, [column(unfolded(t, view(t.d, :, k))) for k in shocks+1:size(t.d, 2)]; init = spzeros(t.n*t.nc^tensor_order(t), 0))
    return (DYNAMIC = reduce(vcat, [column(unfolded(t, t.v)) for t in tensors]; init = sparsevec(J.DYNAMIC)),
            dDYNAMIC = reduce(vcat, [derivatives(t) for t in tensors]; init = sparse(J.dDYNAMIC)),
            REDUCEDFORM = reduce(vcat, [vec(getfield(dr, q)) for q in fields]; init = J.REDUCEDFORM),
            dREDUCEDFORM = reduce(vcat, [rows(q) for q in fields]; init = J.dREDUCEDFORM))
end

"""
    identification_jacobians(context, p, params, dr, o, options, start; nlags = o.ar) -> named tuple

The five Jacobians at the parameters and solution `dr` of `context` (the matrices that the options leave out are empty, `dMINIMAL` is `nothing` when it can't be
computed). Ported from matlab/+identification/get_jacobians.m. Rows: `dDYNAMIC`: the steady state (order of the decision rule), then the Jacobian of the
model, column by column (equations x variables in the order of `lead_lag_incidence`); `dREDUCEDFORM`: the steady state, `ghx`, the upper triangle of
`ghu*Sigma_e*ghu'`; `dMOMENTS`: the mean, the upper triangle of the covariance matrix, the autocovariances at lags 1 to `nlags` (observed variables in the order
of `varobs`).

At orders 2 and 3 `dDYNAMIC` (a sparse matrix) goes on with the second and third derivatives of the model (`n x nc^2`, `n x nc^3`, the symmetric elements too), `dREDUCEDFORM` with
`ghxx`, `ghxu`, `ghuu`, `ghs2`, `ghxxx`, `ghxxu`, `ghxuu`, `ghuuu`, `ghxss`, `ghuss`; the moments, the spectrum and the mean are those of the pruned state space
([`pruned_state_space_derivatives`](@ref)), and the minimal system is that of order 1 with this mean. Differences from MATLAB, faults at order 3: its `dDYNAMIC` has the derivatives of the
second derivatives twice in place of those of the third ones (pydynare's DYNARE_BUGS.md, #880); its spectrum, in modes 0 and -2, leaves out that `A`, `B`, `C` and `D` depend on the variances
of the shocks, and in all modes takes the innovations of the pruned state space as white noise, which `kron(xf(-1), kron(u, u))` isn't ([`pruned_spectral_form`](@ref)).
"""
function identification_jacobians(context::Context, p::IdentificationParameters, params::Vector{Float64}, dr::StochSimulDecisionRule, o::IdentificationOptions,
                                  options::StochSimulOptions, start::Vector{Float64}; nlags::Int = o.ar)
    m = context.models[1]
    qz_criterium = options.LRE_options.generalized_schur.criterium
    obs = dr.inv_order_var[[context.symboltable[v].orderintype for v in context.work.observed_variables]]
    keywords = (stderr = p.stderr, corr = p.corr, mode = o.analytic_derivation_mode, options = options, steady_state_start = start)
    H = o.order == 1 ? nothing : higher_order_params_derivs(context, p.parameters, dr; keywords...)
    D = H === nothing ? params_derivs(context, p.parameters; dr = dr, keywords...) : H.first
    np = length(params)
    Yss = dr.ys[dr.order_var]
    dDYNAMIC = [D.dYss; reshape(D.dg1, size(D.dg1, 1)*size(D.dg1, 2), length(p.parameters))]
    dREDUCEDFORM = [zeros(m.endogenous_nbr, shocks_nbr(p)) D.dYss; reshape(D.dghx, size(D.dghx, 1)*size(D.dghx, 2), np);
                    reduce(hcat, [identification_vech(view(D.dOm, :, :, k)) for k in 1:np])]
    s = ObservedSystem(dr, m.Sigma_e, obs, qz_criterium, o.schur_vec_tol)
    d = SystemDerivatives(s, D, dr, obs, qz_criterium)
    J = (system = s, derivatives = d, obs = obs, DYNAMIC = [Yss; vec(compact_jacobian(context, dr.ys))], dDYNAMIC = dDYNAMIC,
         REDUCEDFORM = [Yss; vec(dr.ghx); identification_vech(dr.ghu*m.Sigma_e*dr.ghu')], dREDUCEDFORM = dREDUCEDFORM)
    if H !== nothing
        with_lags(n) = pruned_state_space_derivatives(dr, m.Sigma_e, H, obs, n; qz_criterium = qz_criterium)
        P = with_lags(nlags)
        # the minimal system: that of order 1 with the mean of the order
        s = ObservedSystem(s.A, s.B, s.C, s.D, s.Σ, P.E_y, s.V, s.stationary)
        d = SystemDerivatives(d.dA, d.dB, d.dC, d.dD, d.dΣ, P.dE_y, d.dV)
        J = merge(J, higher_order_rows(J, H, dr, shocks_nbr(p)), (system = s, derivatives = d, pruned = P, pruned_with_lags = with_lags))
    end
    MOMENTS, dMOMENTS = o.no_identification_moments ? (Float64[], zeros(0, np)) : identification_moments(context, p, params, J, nlags, o, options, start)
    dSPECTRUM = dSPECTRUM_NO_MEAN = zeros(0, 0)
    if !o.no_identification_spectrum
        n2 = length(obs)^2
        if o.analytic_derivation_mode == -1
            dΩ = system_differences(spectral_density_function(J, o, qz_criterium), context, p, params, o, options, start)
            dSPECTRUM_NO_MEAN = spectrum_gram((M, k) -> M .= view(dΩ, (k-1)*n2+1:k*n2, :), n2, np, o.grid_nbr ÷ 2 + 1)
        else
            dSPECTRUM_NO_MEAN = H === nothing ? spectrum_jacobian(s, d, o.grid_nbr) :
                                                spectrum_jacobian(pruned_observed_system(J.pruned), pruned_system_derivatives(J.pruned), o.grid_nbr)
        end
        dSPECTRUM = dSPECTRUM_NO_MEAN + d.dmean'*d.dmean
    end
    dMINIMAL = o.no_identification_minimal ? nothing : minimal_system_jacobian(s, d)
    return merge(J, (MOMENTS = MOMENTS, dMOMENTS = dMOMENTS, dSPECTRUM = dSPECTRUM, dSPECTRUM_NO_MEAN = dSPECTRUM_NO_MEAN, dMINIMAL = dMINIMAL))
end
