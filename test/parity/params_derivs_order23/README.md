# Derivatives of the decision rule of orders 2 and 3 with respect to the parameters

`src/params_derivs_order23.jl` against MATLAB Dynare 7.2: `+identification/get_perturbation_params_derivs.m` at orders 2 and 3, without its second derivatives (`d2flag = 0`), in its modes
(`analytic_derivation_mode`) 0, -2 and -1. Mode 1 (Kronecker products) exists at order 1 only: MATLAB goes back to mode 0 with a message, and so does Dynare.jl. Order 1: `../params_derivs`.
The derivatives of the pruned state space: `../identification_order23`.

| File | What it is |
|---|---|
| `cases.txt` | the cases: model, macro variables, orders, standard errors, correlations, parameters, modes |
| `as2007_nonlinear.mod` | An and Schorfheide (2007), not linearized, with three correlated shocks and parameters that are not identified (`SOURCE.md`) |
| (`../params_derivs/nkm.mod`, `../identification/kim2.mod`, `BrockMirman.mod`, `fs2000_corr.mod`) | the NKM without its constraint, the main case; Kim (2003); Brock and Mirman (1972), whose decision rule is known; fs2000 with correlated shocks |
| `make_fixtures.m`, `corrected_derivs.m`, `run_matlab.sh` | write the files below (M4 Mac mini, MATLAB R2026a: about two minutes) |
| `<case>_<order>.mat` | the point, the decision rule, the derivatives in each mode, and how far those of the modes with finite differences move |
| `gaps.csv`, `stock.csv`, `info.csv` | a mode against mode 0; the stock file against the corrected one; times, and the difference of two solutions in a row |
| `test_params_derivs_order23.jl` | the test |

Smets and Wouters (2007) is not here: its model is linear, so that its second derivatives are zero and there is no decision rule of order 2 (MATLAB goes back to order 1). Purely forward and
purely backward models: neither program solves them at order 2.

## The reference: Dynare 7.2 with one correction

`corrected_derivs.m` changes one matrix by an exact text replacement in a copy of the file. In the equation of `ghuss` the term `g2*(zuup ⊗ zup)` needs the columns `(u1, u2, u3)` and `(u1, u3, u2)`: the two future shocks
exchanged. The matrix `P_uu_u` of the stock file has the cyclic permutation `[1,3,4,2]` in place of `[1,3,2,4]` (which `P_xu_u`, the same for the states, has). So with two or more shocks `dghuss` is wrong in modes 0 and -2.
The evidence is MATLAB's own mode -1, the finite differences of `ghuss`: the largest gap between modes 0 and -1, over the largest element, is 2.8e-3 for `as2007` with the stock file and 1.5e-8 with the corrected
one. The error of the stock file (`stock.csv`): 0.4 % for the NKM, 0.3 % for `as2007`, 5 % for `fs2000_corr`. Not in pydynare's `DYNARE_BUGS.md`. Nothing else of the stock file differs. (The other rows of `stock.csv` are
the last bits, below; `brock_mirman` has `ghs2 = ghxss = ghuss = 0`, whose derivatives are rounding errors.)

## What is compared

- Every element of `dYss`, `dghx`, `dghu`, `dghxx`, `dghxu`, `dghuu`, `dghs2`, at order 3 `dghxxx`, `dghxxu`, `dghxuu`, `dghuuu`, `dghxss`, `dghuss`, and of the derivatives of the model `dg2` and `dg3`, at 1e-9 of the largest element
  of the array; and the derivatives with respect to each parameter at 1e-5 of their own largest element, because those of the parameters of one model can be a million times smaller than the others' (the largest gap of this kind, 1.1e-6, is that of `varphip` in the NKM at order 3: MATLAB's
  own `dghxx` differs by 6e-7 between orders 2 and 3, whose decision rules come from two solvers; at order 2 Dynare.jl agrees with it within 1e-9). The fixtures keep one of the columns
  that are equal by symmetry (`make_fixtures.m` checks that they are); the test checks the symmetry of Dynare.jl's.
- **The modes with finite differences** (-1 and -2) have the measured-noise criterion (`../measured_noise.jl`), listed by their cause: the rounding errors of the solution (or of the model's derivatives) are divided by the
  distance of the two points, 2e-5. The moves of MATLAB's own results are in the `.mat` files (`noise_m1`, `noise_m2`). An element that may not be listed keeps the plain tolerance, 1e-9 of the scale.
- The decision rule itself at 1e-9, and that nothing in the context changes.

## Where the modes disagree (`gaps.csv`)

- `nkm`: its `steady_state_model` block sets two parameters, which mode 0 holds constant (as at order 1).
- `as2007_kept`: with an estimated correlation mode -1 keeps the other calibrated covariances constant, modes 0 and -2 the correlations (as at order 1): `dghs2`, `dghxss`, `dghuss` of the standard errors.

## MATLAB's last bits at order 3

The decision rule of order 3 comes from a multi-threaded MEX file (`k_order_perturbation`). Two solutions in a row differ by up to 3.5e-15 of the largest element (`info.csv`; 3.7e-13 for `kim2`), order 2 not at all. So the `*_3.mat`
fixtures differ in their last bits from one run of the script to the next: the derivatives of mode 0 by the rounding errors, those of mode -1 by up to 1.6e-11 of the scale (`stock.csv`, whose rows for mode -1 are this).
