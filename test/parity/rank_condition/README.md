# Parity test: the rank condition of Blanchard and Kahn (error 5)

With as many explosive roots as forward-looking variables, the model has a unique stable solution only if the forward-looking variables
can offset the explosive roots. MATLAB Dynare 7.2 tests `rcond(Z22) < 1e-9` (`matlab/stochastic_solver/dyn_first_order_solver.m`,
`info(1) = 5`, `info(2) = -log(rcond)`; message in `matlab/get_error_message.m`). `resol.m`, `dsge_likelihood.m` and
`+occbin/IVF_posterior.m` pass it on: the objective is `Inf`, the penalty `info(4) = info(2)`, or 0.1 if that is infinite.
In Dynare.jl: `check_rank_condition` and `schur_rcond` in `src/perturbations.jl`, exception `RankConditionException`.

## Models

| model | what it is |
| --- | --- |
| `rc_toy` | `rc_toy.mod`: roots set by the parameters `b` and `rho`, two forward-looking variables |
| `rc_scalar` | the same file with `-DSCALAR=1`: one forward-looking variable. `rcond` of a 1 x 1 block is 1 unless it is exactly zero, so MATLAB accepts a solution of 6e10 (`tiny_z22`); so does Dynare.jl |
| `rc_nk` | `rc_nk.mod`: three-equation New Keynesian model; `kapv` sets the size of `rcond(Z22)` |
| `nkm` | `../occbin_nkm/NKM_common.inc` with its constraint, piecewise Kalman filter (`pkf`) and inversion filter (`ivf`) |
| `sw` | `../sw2007/sw2007_common.inc`, linear Kalman filter |

In `nkm` and `sw` the prior of the persistence of one shock (`rhos`, `crhoa`) is made uniform on [0, 1.5], and the lower bound of `crpi` 0.1:
with their own priors that root can't be explosive. An explosive shock and a passive monetary policy then give the right number of
explosive roots and no stable solution. `coupling` (0, 1e-13, 0.5) is the coefficient of inflation in the equation of that shock: with 0
`rcond(Z22)` is zero or rounding error, with 1e-13 it is between 1e-14 and 5e-13, with 0.5 the condition holds.

## Points

`points.csv` (chosen by hand) and 20 random points for `nkm` and `sw` that `make_fixtures.m` draws. No point is near the threshold:
where the condition fails `rcond` is at most 1.1e-12 (900 times below 1e-9), where it holds at least 1.1e-5. The test checks this.

## Tolerance

Codes and messages exactly; values `|Julia - MATLAB| <= 1e-9 max(1, |MATLAB|)`. Not compared:
- the penalty of code 5 where the coupling is 1e-13 or 0 (only that it is positive and finite; printed). `rcond` in the 1-norm depends on the
  basis of the decomposition; the penalties differ by at most 0.36 of about 31. Where MATLAB's `rcond` is exactly zero both give 0.1;
- the decision rule at `tiny_z22` and `rcond_above` (coefficients of 6e10 and 3e5): only the code.

A coupling of 1e-2 was tried first and replaced by 0.5: the likelihood there is ill conditioned (MATLAB's own value moves by up to 2.3e-6
relative in `nkm`, `pkf`, and 3.5e-2 in `sw`, when one parameter is nudged by 1e-13 relative; with 0.5 by at most 5.8e-12). With 1e-2 the values of the two
programs were up to 2.6e-4 apart at one point of the piecewise Kalman filter (the agent's first run, not kept as a fixture).

The messages of the codes 3 and 4 in `stoch_simul` are the solver's exceptions, not MATLAB's (`../covariance_checks/README.md`, "Known differences").
With `order >= 3` or `k_order_solver` MATLAB's message is "k_order_pert was unable to compute the solution"; Dynare.jl stops with that of code 5.

## Regenerate

`run_matlab.sh` (one minute): stock Dynare 7.2 (`../_common/use_stock_dynare72.m`), with one line added to a copy of `dyn_first_order_solver.m` in the
temporary folder that stores `rcond(Z22)`. Fixtures written on the M4 Mac mini, MATLAB R2026a (headers).
