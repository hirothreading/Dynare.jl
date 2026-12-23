# First-order solution of the k-order solver of MATLAB Dynare (the k_order_perturbation MEX): the
# algorithm is KOrderPerturbations' `korder_first_order` (ported from Dynare 7.2's
# mex/sources/libkorder/kord/first_order.cc, FirstOrder::solve; Copyright (C) Dynare Team, GPL-3).
# This file only builds its inputs from `Model` and stores its result in LinearRationalExpectations'
# layout.

"""
    dynarepp_first_order!(results, jacobian, model, qz_criterium)

The first-order decision rule as MATLAB Dynare computes it when it uses its k-order solver
(`options_.k_order_solver`, set by the preprocessor for `order >= 3`; stochastic_solvers.m calls
k_order_pert.m, whose MEX solves the first order itself and returns `dr.ghx`, `dr.ghu`). It is not
the algorithm of matlab/stochastic_solver/dyn_first_order_solver.m (orders 1 and 2, and
LinearRationalExpectations' `first_order_solver!`), which removes the static variables by a QR
decomposition before the QZ: here the static variables stay in the pencil (size `ny + nboth`).
The solver is `KOrderPerturbations.korder_first_order` (its docstring gives the algorithm), ported
from Dynare 7.2's `mex/sources/libkorder/kord/first_order.cc` (`FirstOrder::solve`).
On well-scaled models it agrees with `first_order_solver!` to rounding; on badly scaled or
ill-conditioned ones it differs by as much as the rounding of the QZ allows (1e-9 to 1e-8 relative
on Caldara et al. (2012), Garcia-Cicco et al. (2010) and Kiyotaki and Moore (1997) of DSGE_mod),
and MATLAB's decision rules of order 3 are built on this one.

`results` (LinearRationalExpectationsResults, filled by `first_order_solver!`, which still checks
the Blanchard-Kahn conditions and the 0/0 eigenvalues) gets `g1`, `gs1`, `hs1`, `gns1`, `hns1`
of this solution; `jacobian` is the dynamic Jacobian (`n x (3n + nx)`, declaration order; columns
of deterministic exogenous variables after these are ignored).
"""
function dynarepp_first_order!(results::LRE.LinearRationalExpectationsResults,
                               jacobian::AbstractMatrix{Float64}, model::Model, qz_criterium::Float64)
    ov, nstat, npred, nboth, nforw = dr_ordering(model)
    n = model.endogenous_nbr
    nx = model.exogenous_nbr
    nys = npred + nboth
    sol = KOrderPerturbations.korder_first_order(jacobian[:, 1:3n + nx],
                                                 ov[1:nstat], ov[nstat .+ (1:npred)],
                                                 ov[nstat + npred .+ (1:nboth)],
                                                 ov[nstat + nys .+ (1:nforw)];
                                                 qz_criterium = qz_criterium)
    # into LinearRationalExpectations' layout: rows in declaration order, state columns in the
    # order of model.i_bkwrd_b
    state_var = ov[nstat .+ (1:nys)]
    p = [findfirst(==(v), model.i_bkwrd_b) for v in state_var]
    results.g1_1[ov, p] .= sol.gy
    results.g1_2[ov, :] .= sol.gu
    ids = model.ids
    results.gs1 .= results.g1_1[ids.backward, :]
    results.hs1 .= results.g1_2[ids.backward, :]
    results.gns1 .= results.g1_1[ids.non_backward, :]
    results.hns1 .= results.g1_2[ids.non_backward, :]
    return results
end
