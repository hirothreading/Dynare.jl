# First-order solution of the k-order solver of MATLAB Dynare (the k_order_perturbation MEX).
# Ported from Dynare 7.2's mex/sources/libkorder/kord/first_order.cc (FirstOrder::solve; C++ source
# of the MEX, not installed with Dynare 7.2: read in the 7.2 tag of the Dynare repository),
# Copyright (C) Dynare Team, GPL-3.

"""
    dynarepp_first_order!(results, jacobian, model, qz_criterium)

The first-order decision rule as MATLAB Dynare computes it when it uses its k-order solver
(`options_.k_order_solver`, set by the preprocessor for `order >= 3`; stochastic_solvers.m calls
k_order_pert.m, whose MEX solves the first order itself and returns `dr.ghx`, `dr.ghu`). It is not
the algorithm of matlab/stochastic_solver/dyn_first_order_solver.m (orders 1 and 2, and
LinearRationalExpectations' `first_order_solver!`), which removes the static variables by a QR
decomposition before the QZ: here the static variables stay in the pencil (size `ny + nboth`).
In variables of the decision-rule order (static, purely predetermined, both, purely forward):
- `D = [f0_pred f0_both 0 f+]`, `E = -[f- f0_static 0 f0_fwrd]`, plus one row per variable that is
  both predetermined and forward-looking linking its current and lead values;
- QZ of `(E, D)` ordered with the eigenvalues `|alpha|^2 < (beta qz_criterium)^2` first (LAPACK `dgges`);
- `g*_y* = Z11 T11^-1 S11 Z11^-1` (general LU solves, as the MEX), static and purely forward rows
  `-Z22^-T Z12^T`;
- `gu` from `(f0 + f+ g**_y* in the state columns) gu = -fu`.
On well-scaled models it agrees with `first_order_solver!` to rounding; on badly scaled or
ill-conditioned ones it differs by as much as the rounding of the QZ allows (1e-9 to 1e-8 relative
on Caldara et al. (2012), Garcia-Cicco et al. (2010) and Kiyotaki and Moore (1997) of DSGE_mod),
and MATLAB's decision rules of order 3 are built on this one.

`results` (LinearRationalExpectationsResults, filled by `first_order_solver!`, which still checks
the Blanchard-Kahn conditions and the 0/0 eigenvalues) gets `g1`, `gs1`, `hs1`, `gns1`, `hns1`
of this solution; `jacobian` is the dynamic Jacobian (`n x (3n + nx)`, declaration order).
"""
function dynarepp_first_order!(results::LRE.LinearRationalExpectationsResults,
                               jacobian::AbstractMatrix{Float64}, model::Model, qz_criterium::Float64)
    ov, nstat, npred, nboth, nforw = dr_ordering(model)
    n = model.endogenous_nbr
    nx = model.exogenous_nbr
    nys = npred + nboth
    nyss = nboth + nforw
    st = ov[1:nstat]
    pr = ov[nstat .+ (1:npred)]
    bo = ov[nstat + npred .+ (1:nboth)]
    fw = ov[nstat + nys .+ (1:nforw)]
    J = Matrix{Float64}(jacobian)
    fyplus = J[:, 2n .+ vcat(bo, fw)]
    N = n + nboth
    D = zeros(N, N)
    E = zeros(N, N)
    D[1:n, 1:npred] .= J[:, n .+ pr]
    D[1:n, npred .+ (1:nboth)] .= J[:, n .+ bo]
    D[1:n, nys + nstat .+ (1:nyss)] .= fyplus
    E[1:n, 1:nys] .= J[:, vcat(pr, bo)]
    E[1:n, nys .+ (1:nstat)] .= J[:, n .+ st]
    E[1:n, nys + nstat + nboth .+ (1:nforw)] .= J[:, n .+ fw]
    for i in 1:nboth
        D[n + i, npred + i] = 1.0
        E[n + i, nys + nstat + i] = -1.0
    end
    E .*= -1.0
    schurws = FastLapackInterface.GeneralizedSchurWs(E)
    # FastLapackInterface's `id`: alphar^2 + alphai^2 < criterium beta^2
    FastLapackInterface.gges!(schurws, 'N', 'V', E, D; select = FastLapackInterface.id,
                              criterium = qz_criterium^2)
    sdim = schurws.sdim[]
    sdim == nys || error("The model is not Blanchard-Kahn stable (k-order solver's first order: " *
                         "$sdim stable eigenvalues for $nys predetermined variables)")
    Z = schurws.vsr
    z11 = Z[1:nys, 1:nys]
    z12 = Z[1:nys, nys+1:N]
    z22 = Z[nys+1:N, nys+1:N]
    sfder = lu(transpose(z22)) \ Matrix(transpose(z12))
    sfder .*= -1.0
    # E and D hold S and T: preder = Z11 T11^-1 S11 Z11^-1
    preder = Matrix(transpose(lu(transpose(z11)) \ Matrix(transpose(E[1:nys, 1:nys]))))
    preder = z11 * (lu(D[1:nys, 1:nys]) \ preder)
    gy = zeros(n, nys)
    gy[nstat .+ (1:nys), :] .= preder
    gy[1:nstat, :] .= sfder[1:nstat, :]
    gy[nstat + nys .+ (1:nforw), :] .= sfder[nstat + nboth .+ (1:nforw), :]
    matA = J[:, n .+ ov]
    matA[:, nstat .+ (1:nys)] .+= fyplus * gy[nstat + npred .+ (1:nyss), :]
    gu = lu(matA) \ (-J[:, 3n .+ (1:nx)])
    # into LinearRationalExpectations' layout: rows in declaration order, state columns in the
    # order of model.i_bkwrd_b
    state_var = ov[nstat .+ (1:nys)]
    p = [findfirst(==(v), model.i_bkwrd_b) for v in state_var]
    results.g1_1[ov, p] .= gy
    results.g1_2[ov, :] .= gu
    ids = model.ids
    results.gs1 .= results.g1_1[ids.backward, :]
    results.hs1 .= results.g1_2[ids.backward, :]
    results.gns1 .= results.g1_1[ids.non_backward, :]
    results.hns1 .= results.g1_2[ids.non_backward, :]
    return results
end
