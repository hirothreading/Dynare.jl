# Where the sweep's gaps of the ill-conditioned models are born (diagnostic scripts, 2026-12-23)

Hand-written diagnostics, no expected values: every number they print is computed from MATLAB Dynare 7.2's
own output (dumped at full precision, `%.17g`) and Dynare.jl's. They were run on the Apple M4 (MATLAB R2026a,
Dynare 7.2-arm64, Julia 1.12) on Caldara et al. (2012), Garcia-Cicco et al. (2010) and Kiyotaki and Moore
(1997); the findings are in `PORTING_STATUS.md` (DSGE_mod sweep). Nothing here is run by the test suite.

Workflow, for a model `<id>` of `../models.csv`, in a temporary folder `<dir>` holding a copy of
`../models/<id>/*` and the MATLAB scripts:

1. `dump.m` (MATLAB; env `CASES=o1,o2,o3`): runs each case and writes `dump_<case>/`: `params`, `ys`, the
   dynamic Jacobian at `ys` (`g1`, n x (3n+nx), as `stochastic_solvers.m` evaluates it), `order_var`, the
   static and dynamic residuals at `ys`, every decision-rule field, `|eigval|`.
2. `replay1.m` (MATLAB): replays `dyn_first_order_solver.m` after `dynare o1`, checks that the replay gives
   `oo_.dr.ghx`, `ghu` bit for bit, and writes its intermediate objects (`jacobia`, `aa` = Q'·jacobia after
   the static QR, the pencil `D`, `E`, the QZ output `ss`, `tt`, `w`, `gx`, `hx`) into `replay_o1/`.
3. `repeat3.m` (MATLAB): calls `k_order_pert` 6 times on the same inputs and prints how far each call's fields
   are from the first call's (does MATLAB's order-3 solution repeat? which part does not?).
4. `fo.jl <dir> <case> [<id>]` (Julia, `--project` = the checkout): stages 1 to 3 at first order: parameters
   and steady state, Jacobian at each side's steady state and at MATLAB's, LinearRationalExpectations'
   `first_order_solver!` fed MATLAB's Jacobian; the exact solution for MATLAB's Jacobian (Newton on the
   matrix quadratic equation in 256-bit BigFloat) and every solution's error against it (MATLAB order 1/2,
   the x86_64 fixtures of `../fixtures/<id>.csv`, MATLAB order 3, Julia, Julia on the row-equilibrated
   Jacobian); componentwise and normwise forward-error bounds.
5. `inj.jl <dir>`: MATLAB's pencil `D`, `E`, and its QZ output `ss`, `tt`, `w`, fed into the steps of
   `PolynomialMatrixEquations.gs_solver!`: which step makes the gap.
6. `qrtest.jl <dir>`: the static-elimination QR (`aa = Q'·jacobia`) of MATLAB against Julia's (explicit Q
   then product, and `geqrf` + `ormqr` as `LinearRationalExpectations.remove_static!`).
7. `proto.jl <dir>`: an independent prototype of the first-order solver of the `k_order_perturbation` MEX
   (Dynare++ `FirstOrder::solve`), compared with MATLAB's order-3 `ghx`, `ghu` and with the exact solution.
   (The version used by Dynare.jl is `KOrderPerturbations.korder_first_order`, called by `src/korder_first_order.jl`.)
8. `ho.jl <dir> o2|o3`: the higher orders re-solved by KOrderPerturbations from (a) Julia's own inputs,
   (b) MATLAB's steady state, parameters and Jacobian with Julia's first order, (c) the same with MATLAB's
   first order of that run, (d) with the exact first order: is the gap of order 2 or 3 inherited from
   order 1 or born in the higher-order step?
9. `g23.m` (MATLAB) writes MATLAB's second and third derivatives at the steady state into `dump_o3/` (index
   tuples and values); `ho3.jl <dir>` compares them with Dynare.jl's and solves orders 2 and 3 from MATLAB's
   first order with Julia's and with MATLAB's derivatives.
