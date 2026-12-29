# Theoretical moments of the pruned state space at order 2 and 3 (stoch_simul with pruning).
# Ported from MATLAB Dynare 7.2 (Copyright © 2019-2025 Dynare Team, GPL-3):
# matlab/+pruned_SS/pruned_state_space_system.m, matlab/moments/disp_th_moments_pruned_state_space.m,
# matlab/+pruned_SS/commutation.m, matlab/missing/mex/disclyap_fast/disclyap_fast.m,
# matlab/moments/compute_variance_decomposition.m.

"""
    pruned_commutation(n, m) -> K

The commutation matrix `K` (`nm x nm`, sparse) with `K*vec(X) = vec(transpose(X))` for an `n x m`
matrix `X`, i.e. MATLAB's `reshape(kron(vec(eye(n)), eye(m)), n*m, n*m)`.
Ported from matlab/+pruned_SS/commutation.m (Dynare 7.2).
"""
function pruned_commutation(n::Int, m::Int)
    # the nonzeros of kron(vec(eye(n)), eye(m)) ((n^2*m) x m): row ((i - 1)*n + i - 1)*m + b,
    # column b, for i in 1:n, b in 1:m; then MATLAB's column-major reshape to (n*m) x (n*m)
    nm = n*m
    rows = Vector{Int}(undef, nm)
    cols = Vector{Int}(undef, nm)
    k = 0
    for i in 1:n, b in 1:m
        k += 1
        L = ((i - 1)*n + i - 1)*m + b + (b - 1)*n^2*m   # linear index in the (n^2*m) x m matrix
        rows[k] = mod(L - 1, nm) + 1
        cols[k] = div(L - 1, nm) + 1
    end
    return sparse(rows, cols, ones(nm), nm, nm)
end

# E[u_{i1} u_{i2} ... u_{ik}] for u ~ N(0, S) (Isserlis' theorem: sum over the pairings)
no_moment(s::Float64) = s == 0
function gaussian_product_moment(S::AbstractMatrix{T}, idx::Vector{Int}) where {T <: Real}
    k = length(idx)
    k == 0 && return one(T)
    isodd(k) && return zero(T)
    i1 = idx[1]
    y = zero(eltype(S))
    for j in 2:k
        s = S[i1, idx[j]]
        no_moment(s) && continue
        rest = [idx[l] for l in 2:k if l != j]
        y += s*gaussian_product_moment(S, rest)
    end
    return y
end

"""
    gaussian_moments_kron(S, k) -> vector

`E[kron(u, u, ..., u)]` (`k` factors, length `nu^k`) for `u ~ N(0, S)`: MATLAB's `QPu*E_u_u_u_u`
(`k = 4`) and `Q6Pu*E_u_u_u_u_u_u` (`k = 6`) of pruned_state_space_system.m, which MATLAB computes
from the unique product moments (prodmom.m); here from Isserlis' theorem. The tensor is symmetric,
so the order of the Kronecker factors does not matter.
"""
function gaussian_moments_kron(S::AbstractMatrix{T}, k::Int) where {T <: Real}
    nu = size(S, 1)
    M = zeros(T, ntuple(_ -> nu, k)...)
    cache = Dict{Vector{Int}, T}()
    for c in CartesianIndices(M)
        key = sort!(collect(Tuple(c)))
        M[c] = get!(() -> gaussian_product_moment(S, key), cache, key)
    end
    return vec(M)
end

"""
    disclyap_doubling(G, V; tol = 1e-16, max_iter = 2000) -> X or nothing

Solves `X = G*X*G' + V` with the doubling algorithm; `nothing` if it does not converge (MATLAB's
`exitflag = 1`). Ported from matlab/missing/mex/disclyap_fast/disclyap_fast.m (Dynare 7.2).
"""
function disclyap_doubling(G::AbstractMatrix{Float64}, V::AbstractMatrix{Float64};
                           tol::Float64 = 1e-16, max_iter::Int = 2000)
    n = size(G, 1)
    P0 = Matrix{Float64}(V)
    A0 = Matrix{Float64}(G)
    P1 = similar(P0)
    A1 = similar(A0)
    T = similar(P0)
    matd = 1.0
    iter = 1
    while matd > tol && iter < max_iter
        mul!(T, A0, P0)
        mul!(P1, T, transpose(A0))
        P1 .+= P0
        mul!(A1, A0, A0)
        matd = 0.0
        @inbounds for k in eachindex(P1)
            d = abs(P1[k] - P0[k])
            # MATLAB's max ignores NaN unless all are NaN
            isnan(d) || (matd = max(matd, d))
        end
        !isempty(P1) && all(isnan, P1) && (matd = NaN)
        P0, P1 = P1, P0
        A0, A1 = A1, A0
        iter += 1
    end
    (iter == max_iter || isnan(matd)) && return nothing
    return (P0 + transpose(P0)) / 2
end

# a vector as a one-column matrix (MATLAB's column vectors in kron)
pruned_col(v::AbstractVector) = reshape(v, :, 1)

# MATLAB: [Var_z, errorflag] = disclyap_fast(A, Om_z, options_.lyapunov_doubling_tol), then
# lyapunov_symm if errorflag
function pruned_lyapunov(A::AbstractMatrix{Float64}, Om::AbstractMatrix{Float64}, order::Int)
    X = disclyap_doubling(A, Om; tol = 1e-16)
    if X === nothing
        println("PRUNED_STATE_SPACE_SYSTEM: error flag in disclyap_fast at order=$order, use lyapunov_symm")
        X = lyapunov_symmetric(A, Om)
    end
    return X
end

"""
    pruned_state_space_system(dr, Sigma_e, indy, nlags; qz_criterium = 1 + 1e-6) -> NamedTuple

The pruned state space `z = c + A*z(-1) + B*inov`, `y = ys + d + C*z(-1) + D*inov` of a decision
rule of order 2 or 3 (Andreasen, Fernández-Villaverde and Rubio-Ramírez, 2018) and the first and
second moments of `y` (rows `indy` of the decision rule, in decision-rule order): `E_y`, `Var_y`,
`Var_yi` (`y x y x nlags`), `Corr_y`, `Corr_yi`. Gaussian shocks with covariance `Sigma_e`.
Ported from matlab/+pruned_SS/pruned_state_space_system.m (Dynare 7.2) with `useautocorr = 1`; its derivatives with respect to the
parameters (`compute_derivs = 1`): [`pruned_state_space_derivatives`](@ref), with the same equations.
"""
function pruned_state_space_system(dr::StochSimulDecisionRule, Sigma_e::AbstractMatrix{Float64},
                                   indy::Vector{Int}, nlags::Int; qz_criterium::Float64 = 1 + 1e-6)
    order = dr.order
    order in (2, 3) || error("pruned_state_space_system: order must be 2 or 3 (got $order)")
    # MATLAB: indx = [M_.nstatic+(1:M_.nspred) M_.endo_nbr+(1:size(dr.ghx,2)-M_.nspred)]
    size(dr.ghx, 2) == dr.nspred ||
        error("pruned_state_space_system: exogenous state variables are not supported")
    return pruned_state_space_equations(dr, Matrix{Float64}(Sigma_e), dr.ys[dr.order_var], indy, nlags, qz_criterium)
end

# The equations of the system for the decision rule `dr`, the covariance `E_uu` of the shocks and the steady state `Yss` (order of the decision rule): numbers, or matrices
# and vectors with their derivatives (DerivedMatrix; the methods for them: pruned_state_space_derivs.jl)
function pruned_state_space_equations(dr, E_uu, Yss, indy::Vector{Int}, nlags::Int, qz_criterium::Float64)
    order = dr.order
    indx = collect(dr.nstatic .+ (1:dr.nspred))
    u_nbr = size(E_uu, 1)
    x_nbr = length(indx)
    y_nbr = length(indy)
    hx = dr.ghx[indx, :]
    gx = dr.ghx[indy, :]
    hu = dr.ghu[indx, :]
    gu = dr.ghu[indy, :]

    # first-order approximation indices for z and inov
    id_z1_xf = 1:x_nbr
    id_inov1_u = 1:u_nbr
    # second-order
    id_z2_xs = last(id_z1_xf) .+ (1:x_nbr)
    id_z3_xf_xf = last(id_z2_xs) .+ (1:x_nbr^2)
    id_inov2_u_u = last(id_inov1_u) .+ (1:u_nbr^2)
    id_inov3_xf_u = last(id_inov2_u_u) .+ (1:x_nbr*u_nbr)
    hxx = dr.ghxx[indx, :]
    gxx = dr.ghxx[indy, :]
    hxu = dr.ghxu[indx, :]
    gxu = dr.ghxu[indy, :]
    huu = dr.ghuu[indx, :]
    guu = dr.ghuu[indy, :]
    hss = dr.ghs2[indx]
    gss = dr.ghs2[indy]

    # first-order state space system (only E_xfxf = Var_z is used at higher orders)
    # MATLAB: lyapunov_symm; a unit root (Schur_u non-empty) raises an error at order > 1
    if x_nbr > 0 && any(abs.(eigvals(pruned_value(hx))) .> 2 - qz_criterium)
        error("pruned_state_space_system: the pruned state space currently does not support unit roots at higher order.")
    end
    # all the variables are stationary
    E_xfxf = pruned_first_order_variance(hx, hu*E_uu*hu')

    # common objects for order > 1
    hx_hx = kron(hx, hx)
    hx_hu = kron(hx, hu)
    hu_hu = kron(hu, hu)
    K_x_x = pruned_commutation(x_nbr, x_nbr)
    E_u4 = gaussian_moments_kron(E_uu, 4)   # MATLAB: QPu*E_u_u_u_u
    E_xfxf_uu = kron(E_xfxf, transpose(E_uu))
    vE_uu = vec(E_uu)

    ## second-order pruned state space system
    # z = [xf; xs; kron(xf,xf)], inov = [u; kron(u,u)-E_uu(:); kron(xf,u)]
    z_nbr = 2*x_nbr + x_nbr^2
    inov_nbr = u_nbr + u_nbr^2 + x_nbr*u_nbr
    A = pruned_blocks(z_nbr, z_nbr,
        (id_z1_xf, id_z1_xf) => hx,
        (id_z2_xs, id_z2_xs) => hx,
        (id_z2_xs, id_z3_xf_xf) => hxx/2,
        (id_z3_xf_xf, id_z3_xf_xf) => hx_hx)
    B = pruned_blocks(z_nbr, inov_nbr,
        (id_z1_xf, id_inov1_u) => hu,
        (id_z2_xs, id_inov2_u_u) => huu/2,
        (id_z2_xs, id_inov3_xf_u) => hxu,
        (id_z3_xf_xf, id_inov2_u_u) => hu_hu,
        (id_z3_xf_xf, id_inov3_xf_u) => hx_hu + K_x_x*hx_hu)
    c = pruned_column(z_nbr, id_z2_xs => hss/2 + huu*vE_uu/2, id_z3_xf_xf => hu_hu*vE_uu)
    C = pruned_blocks(y_nbr, z_nbr,
        (:, id_z1_xf) => gx,
        (:, id_z2_xs) => gx,
        (:, id_z3_xf_xf) => gxx/2)
    D = pruned_blocks(y_nbr, inov_nbr,
        (:, id_inov1_u) => gu,
        (:, id_inov2_u_u) => guu/2,
        (:, id_inov3_xf_u) => gxu)
    d = gss/2 + guu*vE_uu/2
    Varinov = pruned_blocks(inov_nbr, inov_nbr,
        (id_inov1_u, id_inov1_u) => E_uu,
        (id_inov2_u_u, id_inov2_u_u) => reshape(E_u4, u_nbr^2, u_nbr^2) - vE_uu*vE_uu',
        (id_inov3_xf_u, id_inov3_xf_u) => E_xfxf_uu)
    E_xs = (I - hx) \ (hxx*vec(E_xfxf)/2 + c[id_z2_xs])
    E_inovzlag1 = zeros(inov_nbr, z_nbr)   # zero at second order
    Om_z = B*Varinov*B'
    Var_z = pruned_lyapunov(A, Om_z, 2)
    # zero due to Gaussianity
    pruned_zero!(Var_z, id_z1_xf, id_z2_xs)
    pruned_zero!(Var_z, id_z1_xf, id_z3_xf_xf)
    pruned_zero!(Var_z, id_z2_xs, id_z1_xf)
    pruned_zero!(Var_z, id_z3_xf_xf, id_z1_xf)

    if order > 2
        id_z4_xrd = last(id_z3_xf_xf) .+ (1:x_nbr)
        id_z5_xf_xs = last(id_z4_xrd) .+ (1:x_nbr^2)
        id_z6_xf_xf_xf = last(id_z5_xf_xs) .+ (1:x_nbr^3)
        id_inov4_xs_u = last(id_inov3_xf_u) .+ (1:x_nbr*u_nbr)
        id_inov5_xf_xf_u = last(id_inov4_xs_u) .+ (1:x_nbr^2*u_nbr)
        id_inov6_xf_u_u = last(id_inov5_xf_xf_u) .+ (1:x_nbr*u_nbr^2)
        id_inov7_u_u_u = last(id_inov6_xf_u_u) .+ (1:u_nbr^3)
        hxxx = dr.ghxxx[indx, :]
        gxxx = dr.ghxxx[indy, :]
        hxxu = dr.ghxxu[indx, :]
        gxxu = dr.ghxxu[indy, :]
        hxuu = dr.ghxuu[indx, :]
        gxuu = dr.ghxuu[indy, :]
        huuu = dr.ghuuu[indx, :]
        guuu = dr.ghuuu[indy, :]
        hxss = dr.ghxss[indx, :]
        gxss = dr.ghxss[indy, :]
        huss = dr.ghuss[indx, :]
        guss = dr.ghuss[indy, :]

        K_u_xx = pruned_commutation(u_nbr, x_nbr^2)
        K_u_ux = pruned_commutation(u_nbr, u_nbr*x_nbr)
        K_xx_x = pruned_commutation(x_nbr^2, x_nbr)
        hx_hss2 = kron(hx, pruned_col(hss)/2)
        hu_hss2 = kron(hu, pruned_col(hss)/2)
        hx_hxx2 = kron(hx, hxx/2)
        hxx2_hu = kron(hxx/2, hu)
        hx_hxu = kron(hx, hxu)
        hxu_hu = kron(hxu, hu)
        hx_huu2 = kron(hx, huu/2)
        hu_huu2 = kron(hu, huu/2)
        hx_hx_hx = kron(hx, hx_hx)
        hx_hx_hu = kron(hx_hx, hu)
        hu_hx_hx = kron(hu, hx_hx)
        hu_hu_hu = kron(hu_hu, hu)
        hx_hu_hu = kron(hx, hu_hu)
        hu_hx_hu = kron(hu, hx_hu)

        # reuse second-order results
        vE_xfxf = vec(E_xfxf)
        E_xsxs = Var_z[id_z2_xs, id_z2_xs] + E_xs*E_xs'                        # E[xs*xs']
        E_xsxf_xf = Var_z[id_z2_xs, id_z3_xf_xf] + E_xs*vE_xfxf'              # E[xs*kron(xf,xf)']
        E_xf_xfxs = Var_z[id_z3_xf_xf, id_z2_xs] + vE_xfxf*E_xs'              # E[kron(xf,xf)*xs']
        E_xf_xfxf_xf = Var_z[id_z3_xf_xf, id_z3_xf_xf] + vE_xfxf*vE_xfxf'     # E[kron(xf,xf)*kron(xf,xf)']
        E_u4_u_u3 = reshape(E_u4, u_nbr, u_nbr^3)
        E_u4_u3_u = reshape(E_u4, u_nbr^3, u_nbr)
        E_u4_u2_u2 = reshape(E_u4, u_nbr^2, u_nbr^2)
        rhs = hxx*reshape(K_xx_x*vec(E_xf_xfxs), x_nbr^2, x_nbr)*hx' +
              hxu*kron(pruned_col(E_xs), E_uu)*hu' +
              hxxx*reshape(E_xf_xfxf_xf, x_nbr^3, x_nbr)*hx'/6 +
              huuu*E_u4_u3_u*hu'/6 +
              hxxu*kron(pruned_col(vE_xfxf), E_uu)*hu'/2 +
              hxuu*kron(E_xfxf, pruned_col(vE_uu))*hx'/2 +
              hxss*E_xfxf*hx'/2 +
              huss*E_uu*hu'/2
        E_xrdxf = reshape((I - hx_hx) \ vec(rhs), x_nbr, x_nbr)   # E[xrd*xf']

        E_u6 = gaussian_moments_kron(E_uu, 6)   # MATLAB: Q6Pu*E_u_u_u_u_u_u

        ## third-order pruned state space system
        # z = [xf; xs; kron(xf,xf); xrd; kron(xf,xs); kron(kron(xf,xf),xf)]
        # inov = [u; kron(u,u)-E_uu(:); kron(xf,u); kron(xs,u); kron(kron(xf,xf),u); kron(kron(xf,u),u); kron(kron(u,u),u)]
        z_nbr = 3*x_nbr + 2*x_nbr^2 + x_nbr^3
        inov_nbr = u_nbr + u_nbr^2 + 2*x_nbr*u_nbr + x_nbr^2*u_nbr + x_nbr*u_nbr^2 + u_nbr^3

        A = pruned_blocks(z_nbr, z_nbr,
            (id_z1_xf, id_z1_xf) => hx,
            (id_z2_xs, id_z2_xs) => hx,
            (id_z2_xs, id_z3_xf_xf) => hxx/2,
            (id_z3_xf_xf, id_z3_xf_xf) => hx_hx,
            (id_z4_xrd, id_z1_xf) => hxss/2,
            (id_z4_xrd, id_z4_xrd) => hx,
            (id_z4_xrd, id_z5_xf_xs) => hxx,
            (id_z4_xrd, id_z6_xf_xf_xf) => hxxx/6,
            (id_z5_xf_xs, id_z1_xf) => hx_hss2,
            (id_z5_xf_xs, id_z5_xf_xs) => hx_hx,
            (id_z5_xf_xs, id_z6_xf_xf_xf) => hx_hxx2,
            (id_z6_xf_xf_xf, id_z6_xf_xf_xf) => hx_hx_hx)

        B = pruned_blocks(z_nbr, inov_nbr,
            (id_z1_xf, id_inov1_u) => hu,
            (id_z2_xs, id_inov2_u_u) => huu/2,
            (id_z2_xs, id_inov3_xf_u) => hxu,
            (id_z3_xf_xf, id_inov2_u_u) => hu_hu,
            (id_z3_xf_xf, id_inov3_xf_u) => hx_hu + K_x_x*hx_hu,
            (id_z4_xrd, id_inov1_u) => huss/2,
            (id_z4_xrd, id_inov4_xs_u) => hxu,
            (id_z4_xrd, id_inov5_xf_xf_u) => hxxu/2,
            (id_z4_xrd, id_inov6_xf_u_u) => hxuu/2,
            (id_z4_xrd, id_inov7_u_u_u) => huuu/6,
            (id_z5_xf_xs, id_inov1_u) => hu_hss2,
            (id_z5_xf_xs, id_inov4_xs_u) => K_x_x*hx_hu,
            (id_z5_xf_xs, id_inov5_xf_xf_u) => hx_hxu + K_x_x*hxx2_hu,
            (id_z5_xf_xs, id_inov6_xf_u_u) => hx_huu2 + K_x_x*hxu_hu,
            (id_z5_xf_xs, id_inov7_u_u_u) => hu_huu2,
            (id_z6_xf_xf_xf, id_inov5_xf_xf_u) => hx_hx_hu + kron(hx, K_x_x*hx_hu) + hu_hx_hx*K_u_xx,
            (id_z6_xf_xf_xf, id_inov6_xf_u_u) => hx_hu_hu + hu_hx_hu*K_u_ux + kron(hu, K_x_x*hx_hu)*K_u_ux,
            (id_z6_xf_xf_xf, id_inov7_u_u_u) => hu_hu_hu)

        c = pruned_column(z_nbr, id_z2_xs => hss/2 + huu*vE_uu/2, id_z3_xf_xf => hu_hu*vE_uu)

        C = pruned_blocks(y_nbr, z_nbr,
            (:, id_z1_xf) => gx + gxss/2,
            (:, id_z2_xs) => gx,
            (:, id_z3_xf_xf) => gxx/2,
            (:, id_z4_xrd) => gx,
            (:, id_z5_xf_xs) => gxx,
            (:, id_z6_xf_xf_xf) => gxxx/6)

        D = pruned_blocks(y_nbr, inov_nbr,
            (:, id_inov1_u) => gu + guss/2,
            (:, id_inov2_u_u) => guu/2,
            (:, id_inov3_xf_u) => gxu,
            (:, id_inov4_xs_u) => gxu,
            (:, id_inov5_xf_xf_u) => gxxu/2,
            (:, id_inov6_xf_u_u) => gxuu/2,
            (:, id_inov7_u_u_u) => guuu/6)

        d = gss/2 + guu*vE_uu/2

        Varinov = pruned_blocks(inov_nbr, inov_nbr,
            (id_inov1_u, id_inov1_u) => E_uu,
            (id_inov1_u, id_inov4_xs_u) => kron(pruned_col(E_xs)', E_uu),
            (id_inov1_u, id_inov5_xf_xf_u) => kron(pruned_col(vE_xfxf)', E_uu),
            (id_inov1_u, id_inov7_u_u_u) => E_u4_u_u3,
            (id_inov2_u_u, id_inov2_u_u) => E_u4_u2_u2 - vE_uu*vE_uu',
            (id_inov3_xf_u, id_inov3_xf_u) => E_xfxf_uu,
            (id_inov4_xs_u, id_inov1_u) => kron(pruned_col(E_xs), E_uu),
            (id_inov4_xs_u, id_inov4_xs_u) => kron(E_xsxs, E_uu),
            (id_inov4_xs_u, id_inov5_xf_xf_u) => kron(E_xsxf_xf, E_uu),
            (id_inov4_xs_u, id_inov7_u_u_u) => kron(pruned_col(E_xs), E_u4_u_u3),
            (id_inov5_xf_xf_u, id_inov1_u) => kron(pruned_col(vE_xfxf), E_uu),
            (id_inov5_xf_xf_u, id_inov4_xs_u) => kron(E_xf_xfxs, E_uu),
            (id_inov5_xf_xf_u, id_inov5_xf_xf_u) => kron(E_xf_xfxf_xf, E_uu),
            (id_inov5_xf_xf_u, id_inov7_u_u_u) => kron(pruned_col(vE_xfxf), E_u4_u_u3),
            (id_inov6_xf_u_u, id_inov6_xf_u_u) => kron(E_xfxf, E_u4_u2_u2),
            (id_inov7_u_u_u, id_inov1_u) => E_u4_u3_u,
            (id_inov7_u_u_u, id_inov4_xs_u) => kron(pruned_col(E_xs)', E_u4_u3_u),
            (id_inov7_u_u_u, id_inov5_xf_xf_u) => kron(pruned_col(vE_xfxf)', E_u4_u3_u),
            (id_inov7_u_u_u, id_inov7_u_u_u) => reshape(E_u6, u_nbr^3, u_nbr^3))

        E_xrd = zeros(x_nbr)   # due to Gaussianity

        # E[inov*z(-1)'] is not zero at third order, because of kron(kron(xf(-1),u),u)
        E_xsxf_xf_K = reshape(K_xx_x*vec(E_xsxf_xf), x_nbr, x_nbr^2)
        E_xf_xfxf_xf_r = reshape(E_xf_xfxf_xf, x_nbr, x_nbr^3)
        E_inovzlag1 = pruned_blocks(inov_nbr, z_nbr,
            (id_inov6_xf_u_u, id_z1_xf) => kron(E_xfxf, pruned_col(vE_uu)),
            (id_inov6_xf_u_u, id_z4_xrd) => kron(E_xrdxf', pruned_col(vE_uu)),
            (id_inov6_xf_u_u, id_z5_xf_xs) => kron(E_xsxf_xf_K, pruned_col(vE_uu)),
            (id_inov6_xf_u_u, id_z6_xf_xf_xf) => kron(E_xf_xfxf_xf_r, pruned_col(vE_uu)))

        Binovzlag1A = B*E_inovzlag1*A'
        Om_z = B*Varinov*B' + Binovzlag1A + Binovzlag1A'
        Var_z = pruned_lyapunov(A, Om_z, 3)
        # zero due to Gaussianity
        pruned_zero!(Var_z, id_z1_xf, id_z2_xs)
        pruned_zero!(Var_z, id_z1_xf, id_z3_xf_xf)
        pruned_zero!(Var_z, id_z2_xs, id_z1_xf)
        pruned_zero!(Var_z, id_z2_xs, id_z4_xrd)
        pruned_zero!(Var_z, id_z2_xs, id_z5_xf_xs)
        pruned_zero!(Var_z, id_z2_xs, id_z6_xf_xf_xf)
        pruned_zero!(Var_z, id_z3_xf_xf, id_z1_xf)
        pruned_zero!(Var_z, id_z3_xf_xf, id_z4_xrd)
        pruned_zero!(Var_z, id_z3_xf_xf, id_z5_xf_xs)
        pruned_zero!(Var_z, id_z3_xf_xf, id_z6_xf_xf_xf)
        pruned_zero!(Var_z, id_z4_xrd, id_z2_xs)
        pruned_zero!(Var_z, id_z4_xrd, id_z3_xf_xf)
        pruned_zero!(Var_z, id_z5_xf_xs, id_z2_xs)
        pruned_zero!(Var_z, id_z5_xf_xs, id_z3_xf_xf)
        pruned_zero!(Var_z, id_z6_xf_xf_xf, id_z2_xs)
        pruned_zero!(Var_z, id_z6_xf_xf_xf, id_z3_xf_xf)
    end

    # moments of y
    Var_y = order < 3 ? C*Var_z*C' + D*Varinov*D' : (DEC = D*E_inovzlag1*C'; C*Var_z*C' + DEC + DEC' + D*Varinov*D')
    pruned_numerical_zeros!(Var_y)
    sdy = pruned_standard_deviations(Var_y)
    sy = sdy*sdy'
    Var_yi, Corr_yi = typeof(Var_y)[], typeof(Var_y)[]
    Ai = Matrix{Float64}(I, z_nbr, z_nbr)   # A^(i-1)
    hxi = Matrix{Float64}(I, x_nbr, x_nbr)
    E_inovzlagi = E_inovzlag1
    Var_zi = Var_z
    tmp = order <= 2 ? A*Var_z*C' + B*Varinov*D' : A*E_inovzlag1'*D' + B*Varinov*D'
    for i in 1:nlags
        if order <= 2
            push!(Var_yi, C*Ai*tmp)
        else
            Var_zi = A*Var_zi + B*E_inovzlagi
            hxi = hx*hxi
            E_inovzlagi = pruned_blocks(inov_nbr, z_nbr,
                (id_inov6_xf_u_u, id_z1_xf) => kron(hxi*E_xfxf, pruned_col(vE_uu)),
                (id_inov6_xf_u_u, id_z4_xrd) => kron(hxi*E_xrdxf', pruned_col(vE_uu)),
                (id_inov6_xf_u_u, id_z5_xf_xs) => kron(hxi*E_xsxf_xf_K, pruned_col(vE_uu)),
                (id_inov6_xf_u_u, id_z6_xf_xf_xf) => kron(hxi*E_xf_xfxf_xf_r, pruned_col(vE_uu)))
            push!(Var_yi, C*Var_zi*C' + C*Ai*tmp + D*E_inovzlagi*C')
        end
        push!(Corr_yi, pruned_quotient(Var_yi[i], sy))
        Ai = Ai*A
    end
    # the mean of z: zero for xf, xrd, kron(xf, xs) and kron(xf, xf, xf)
    E_z = pruned_column(z_nbr, id_z2_xs => E_xs, id_z3_xf_xf => vec(E_xfxf))
    E_y = Yss[indy] + C*E_z + d
    lags(x) = pruned_stack(x, y_nbr)
    return (indx = indx, indy = indy, A = A, B = B, c = c, C = C, D = D, d = d, Varinov = Varinov,
            Var_y = Var_y, Var_yi = lags(Var_yi), Corr_y = pruned_quotient(Var_y, sy), Corr_yi = lags(Corr_yi), E_y = E_y, E_inovzlag1 = E_inovzlag1)
end

"""
    pruned_spectral_form(nx, A, B, C, D, Varinov, E_inovzlag1, E_uu) -> A, C, Varinov

The pruned state space with innovations that are white noise, for its spectral density (`nx`: the number of states of the model). At order 3 the innovation `kron(xf(-1), kron(u, u))` of [`pruned_state_space_system`](@ref) has the mean
`kron(xf(-1), vec(E_uu))` given the past, so that it is correlated with `z(-1)` (`E_inovzlag1`) and over time. Here this mean is part of the transition: `A` and `C` change in the columns of `xf`, and the
innovation is `kron(xf(-1), kron(u, u) - vec(E_uu))`. `B` and `D` stay. At order 2 nothing changes. (Not in MATLAB, which takes the innovations as white noise as they are: a fault.)
"""
function pruned_spectral_form(nx::Int, A, B, C, D, Varinov, E_inovzlag1, E_uu)
    nu, nz, ninov = size(E_uu, 1), size(A, 1), size(B, 2)
    nz == 2*nx + nx^2 && return A, C, Varinov     # order 2
    xf = 1:nx
    k = nu + nu^2 + 2*nx*nu + nx^2*nu .+ (1:nx*nu^2)
    M = kron(Matrix{Float64}(I, nx, nx), pruned_col(vec(E_uu)))
    return A + pruned_blocks(nz, nz, (:, xf) => B[:, k]*M), C + pruned_blocks(size(C, 1), nz, (:, xf) => D[:, k]*M),
           Varinov - pruned_blocks(ninov, ninov, (k, k) => E_inovzlag1[k, xf]*M')
end

# the matrix m x n with the blocks (rows, columns) => X and zeros elsewhere, the vector with the blocks rows => x (in pruned_state_space_derivs.jl for blocks with derivatives)
function pruned_blocks(m::Int, n::Int, blocks::Pair{<:Tuple, <:AbstractMatrix{Float64}}...)
    X = zeros(m, n)
    foreach(((k, x),) -> X[k...] .= x, blocks)
    return X
end
function pruned_column(n::Int, blocks::Pair{<:AbstractVector, <:AbstractVector{Float64}}...)
    x = zeros(n)
    foreach(((k, b),) -> x[k] .= b, blocks)
    return x
end
pruned_value(x::Matrix{Float64}) = x
pruned_first_order_variance(A::Matrix{Float64}, Q::Matrix{Float64}) = lyapunov_symmetric(A, Q)
pruned_zero!(X::Matrix{Float64}, i, j) = (X[i, j] .= 0; X)
pruned_numerical_zeros!(X::Matrix{Float64}) = (X[abs.(X) .< 1e-12] .= 0; X)
pruned_standard_deviations(V::Matrix{Float64}) = sqrt.(diag(V))
pruned_quotient(a::Matrix{Float64}, b::Matrix{Float64}) = a ./ b
pruned_stack(x::Vector{Matrix{Float64}}, n::Int) = isempty(x) ? zeros(n, n, 0) : cat(x...; dims = 3)

"""
    pruned_theoretical_moments(context, dr, ivar, var_names, options) -> StochSimulMoments

Theoretical moments of the pruned state space of a decision rule of order 2 or 3 (`stoch_simul`
with `pruning` and `periods = 0`), stored as MATLAB stores them in `oo_`: `mean`, `var`,
`contemporaneous_correlation` (option `contemporaneous_correlation`, unless `nocorr`),
`autocorr` (`ar` lags), and at order 2 only (with more than one shock, unless `nodecomposition`)
`variance_decomposition` and `conditional_variance_decomposition`, computed from the first-order
terms of the decision rule.
Ported from matlab/moments/disp_th_moments_pruned_state_space.m and
matlab/moments/compute_variance_decomposition.m (Dynare 7.2).
"""
function pruned_theoretical_moments(context::Context, dr::StochSimulDecisionRule, ivar::Vector{Int},
                                    var_names::Vector{String}, options::StochSimulOptions)
    if options.one_sided_hp_filter > 0 || options.hp_filter > 0 || options.bandpass_filter
        error("disp_th_moments:: theoretical moments incompatible with filtering. Use simulated moments instead")
    end
    model = context.models[1]
    Σ = model.Sigma_e
    nx = model.exogenous_nbr
    nvars = length(ivar)
    nar = options.nar
    indy = dr.inv_order_var[ivar]   # MATLAB's obs_var: position in decision-rule order
    pss = pruned_state_space_system(dr, Σ, indy, nar;
                                    qz_criterium = options.LRE_options.generalized_schur.criterium)
    mom = StochSimulMoments(var_list = var_names)
    mom.mean = pss.E_y
    mom.var = pss.Var_y
    s2 = diag(pss.Var_y)
    i1 = findall(x -> abs(x) > 1e-12, s2)
    if isempty(i1)
        options.display &&
            println("\nAll endogenous are constant or non stationary, not displaying correlations and auto-correlations\n")
        return mom
    end
    if !options.nocorr && options.contemporaneous_correlation
        mom.contemporaneous_correlation = pss.Corr_y
    end
    if nar > 0
        mom.autocorr = [pss.Corr_yi[:, :, i] for i in 1:nar]
    end
    if dr.order == 2 && !options.nodecomposition && nx > 1
        # variance decomposition from the first-order terms (compute_variance_decomposition.m)
        Sigma_m = context.work.Sigma_m
        if !all(iszero, diag(Sigma_m)) && any(v -> v in context.work.observed_variables, var_names)
            error("stoch_simul: the variance decomposition with measurement errors (oo_.variance_decomposition_ME) is not supported yet")
        end
        ns = dr.nspred
        srows = dr.nstatic .+ (1:ns)
        A = dr.ghx[srows, :]
        cs = lower_cholesky_covariance(Σ)
        b1 = dr.ghu[srows, :]*cs
        b2 = dr.ghu[indy, :]*cs
        A_stationary = dr.ghx[indy, :]
        vd = fill(NaN, nvars, nx)
        variance_sum = zeros(nvars)
        for i in 1:nx
            Vi = lyapunov_symmetric(A, b1[:, i]*b1[:, i]')
            vx2 = diag(A_stationary*Vi*A_stationary' + b2[:, i]*b2[:, i]')
            vd[:, i] .= vx2
            variance_sum .+= vx2
        end
        vd ./= variance_sum
        mom.variance_decomposition = 100*vd
        if !isempty(options.conditional_variance_decomposition)
            steps = options.conditional_variance_decomposition
            any(steps .<= 0) && error("Conditional variance decomposition: All periods must be strictly positive")
            mom.conditional_variance_decomposition = conditional_variance_decomposition(dr, Σ, steps, ivar)
            mom.conditional_variance_decomposition_horizons = copy(steps)
        end
    end
    return mom
end
