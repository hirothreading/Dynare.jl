# Parity test: `analytic_standard_errors` and `analytic_jacobian` of `method_of_moments(mom_method = GMM)` at orders 2 and 3

Order 1: `../mom_analytic`, whose test this one follows.

## Task notes

MATLAB Dynare 7.2 files ported (`<DYNARE_REF>/matlab/`): `+mom/objective_function.m` (the derivatives of the moments and of the objective at `order > 1`), `+mom/standard_errors.m`, `+mom/run.m`,
`+mom/mode_compute_gmm_smm.m`, on `+identification/get_perturbation_params_derivs.m` (`../params_derivs_order23`) and `+pruned_SS/pruned_state_space_system.m` with `compute_derivs = 1`
(`../identification_order23`). In Dynare.jl: `higher_order_moments_derivatives` and `moments_jacobian` (`src/mom/moments_derivatives.jl`), `pruned_moments_derivatives` (`src/pruned_state_space_derivs.jl`).

## Models

The models, data and moments of `../gmm_smm` and the growth rates of `../particle_filters/sw_growth.inc` (origins and licences: the `SOURCE.md` there), read from these folders.

| `.mod` | what it covers |
| --- | --- |
| `sw_growth2` | Smets and Wouters (2007) with the exact growth rates, order 2: 9 parameters, 22 centered moments; csminwel, 2 iterations (each evaluation with the derivatives takes MATLAB several seconds) |
| `nkm_order2`, `nkm_order3` | Dynare's NKM without its constraint, whose `steady_state_model` block sets the parameter `chi`; no search |
| `ansch_stages2` | An and Schorfheide, order 2, without the option `pruning` (GMM sets it): standard errors, a correlation and parameters; centered moments; three stages; csminwel |
| `ansch_prior2` | the penalized estimator, order 2, uncentered moments, **`analytic_jacobian` alone** (the standard errors by finite differences); csminwel |
| `ansch_stages3` | order 3, two stages of csminwel, 8 iterations in each |
| `rbc_order2`, `rbc_order3` | an RBC with one shock at its calibration, **`analytic_standard_errors` alone**; no search |

`matlab_behaviour.txt`: variations of a small nonlinear model at orders 2 and 3 (each option alone, both, neither, `k_order_solver`, calibrated correlations, a steady state that sets parameters, what MATLAB refuses).
The points of `points_*.csv` are evaluated with and without `prefilter`.

**Size.** Smets and Wouters (2007) itself is linear: MATLAB stops at orders 2 and 3 (`Unrecognized field name "ghxx"`; `linear`, `linear_order3` in `matlab_behaviour.txt`), Dynare.jl gives the derivatives of order 1, as the
objective gives its moments. With the exact growth rates it has 20 states and 7 shocks: the pruned state space has 440 states at order 2 and 8860 at order 3, where one matrix of
`8860 x 8860` takes 628 MB, its derivatives for 9 parameters 5.7 GB and one product 1.4e12 operations, of which one evaluation of the derivatives needs about two hundred
(ten right-hand sides, about ten doublings, two products each). Not run at order 3. The largest model at order 3 is
the NKM (7 states, 3 shocks, 462 pruned states).

## The reference: stock Dynare 7.2 at order 2 (but for one case), with corrections at order 3

`corrected_moments.m` changes copies of Dynare's files by exact text replacements. Every case also runs with the other files, and `stock_<case>.csv` has what they change and how far each is from MATLAB's own two-sided
finite differences of the moments, which don't depend on them.

| Fault of Dynare 7.2 (number in pydynare's `DYNARE_BUGS.md`) | Correction | Reaches |
| --- | --- | --- |
| `+mom/default_option_mom_values.m` (#884): `method_of_moments` stops at order 3 and with `k_order_solver`, `Unrecognized field name "verbosity"` | the field, as in `../gmm_smm` | everything at order 3 |
| `get_perturbation_params_derivs.m`: `dghuss` with two or more shocks (`../params_derivs_order23`) | the permutation matrix `P_uu_u` | order 3, two or more shocks: the variances and autocovariances |
| `pruned_state_space_system.m` (#879): the last standard error or correlation is left out of the derivative of the fourth moments in that of `E[xrd xf']` | `jp2 <=` for `jp2 <` | order 3: the variances and autocovariances, the derivatives with respect to that parameter |
| `pruned_state_space_system.m` (#879): the derivative of the autocovariances multiplies `dA` by the variance of the next lag | the two lines exchanged | order 3: the autocovariances, all the parameters of the model |
| `matrix_solver/sylvester3.m` (#101): the terms of the columns already solved are left out where a 2 x 2 block of the Schur form starts at column `n`, the number of equations | `i == 1` for `i == n` | orders 2 and 3, where rounding puts such a block there: `nkm_order2` |

The other two corrections of `../identification_order23` (the spectrum, the Jacobian of the model) don't reach the moments. The means (first moments) and, at order 2, all the moments are those of the stock files but for the
last row.

Largest gaps over the parameters, relative to the largest derivative with respect to the same parameter (`stock_<case>.csv`):

| | stock files against finite differences | reference against finite differences | stock against reference | standard errors, stock against reference |
| --- | --- | --- | --- | --- |
| `ansch_stages3` | 1.5e-2 | 4.1e-9 | 1.5e-2 | 2.6 % |
| `nkm_order3` | 1.2e-2 | 5.1e-5 (`varphip`; the others 7.3e-8) | 1.2e-2 | 41 % |
| `rbc_order3` | 9.4e-3 | 1.7e-7 | 9.4e-3 | 10 % |
| `nkm_order2` | 5.1e-5 (`varphip`) | 5.1e-5 (`varphip`; the others 7.3e-8) | 3.5e-7 (`varphip`) | 2e-9 |
| the other cases of order 2, at the estimates | 1.8e-7 at most | the same | 0 | 0 |

(The finite differences have the step 1e-5 of `standard_errors.m`, too small for `varphip = 100`: their noise is large there.) With the gradient of the stock files the search of `ansch_stages3` ends at another point (`Q` 0.0395 against 0.0370;
both have the limit of 8 iterations in each stage). The last fault also occurs at some points of the searches of `ansch_stages2` and `ansch_prior2`, which are those of the stock files: with the
correction of `sylvester3.m` the end of the first has `Q` 0.0303 in place of 0.0258, that of the second the same `Q` within 2e-11. Such an end is ill conditioned (below).

`sylvester3a.m` hides most of the last fault: it improves the solution by fixed-point iterations until they move by less than 1e-8, which leaves an error of about that size in `dghxx`. It matters for `varphip` in the NKM, whose
derivatives are small. High-order differences of Dynare.jl's moments confirm the corrected value (the gap falls from 3.5e-7 to 2.5e-10, the noise of the differences).

## Regenerate

`run_matlab.sh` (`make_fixtures.m`), `run_matlab.sh make_behaviour` (`matlab_behaviour.txt`, `behaviour_data.csv`), then, on the machine of the fixtures, `run_matlab.sh make_replay_noise`, `run_matlab.sh make_behaviour_noise` and
`run_matlab.sh make_noise`. Written on the 2013 Mac Pro (MATLAB R2025b, x86_64):

    DYNARE_REF=/Applications/Dynare/7.2-x86_64 MATLAB=/Applications/MATLAB_R2025b.app/bin/matlab ./run_matlab.sh

The script starts one MATLAB process for each kind of Dynare's files: a change of these files unloads the MEX files, and MATLAB crashed some seconds after it unloaded one whose threads had run. MATLAB also crashes at exit, after the
last line of a script (`Killed: 9` in the messages): each process is judged by that line.

**At order 3 a second run gives other last bits**: the decision rule comes from a multi-threaded MEX file (`../params_derivs_order23/README.md`). This concerns the `*_stages3`, `*_order3` files, the lines of
`matlab_behaviour.txt` with `order3` and the rows of `noise.csv` for these cases. The files of order 2 are the same bit for bit.

## Tolerances

Those of `../mom_analytic`:

- The derivatives of the moments: each entry within 1e-9 of the largest derivative with respect to the same parameter; the gradient of the objective 1e-9 of the larger of 1 and the sum of the absolute values of its terms.
- The standard errors 1e-8 (relative), with the weighting matrix of the last stage, the identity, the diagonal and the full optimal matrix and a matrix given by the user; the covariance matrix 1e-8 of the product of the
  standard errors. The value, the moments, the error codes, the J test: 1e-9. The comparison table: MATLAB's text.
- Listed as ill conditioned, by cause (the measured-noise criterion of `../measured_noise.jl`): the replays of csminwel, the ends of Dynare.jl's own searches (also those of the small model; not the end of the two iterations
  of `sw_growth2`: the plain rule, 1e-9), and the J test of the RBC, whose
  moments are collinear up to 1e-7. The moves are measured by the scripts here. At order 3 the base of the moves is the committed fixture.
  The check of the end of `ansch_stages2` asserts little: MATLAB's own perturbed runs end at `Q` 0.0258 or 0.0369 (Dynare.jl: 0.0369), because csminwel gives up before the minimum, and the
  bound of its J statistic is larger than the value. Its replay asserts the logic, within 1e-10.
- Where MATLAB's analytic derivatives are wrong in the small model (below), Dynare.jl's standard errors are compared with those that MATLAB computes by finite differences, to 1e-6, as at order 1.

## MATLAB's other faults, as at order 1

- **A calibrated correlation beside an estimated one** (`correlation_estimated`, `order3_correlation_estimated`): the objective keeps the calibrated covariance constant, the derivatives the correlation. The standard error of the estimated
  correlation is 0.0448 with `analytic_standard_errors` and 0.0419 by finite differences at order 2, 0.0989 and 0.1045 at order 3. Dynare.jl gives the latter: the derivatives of `ghs2`, `ghxss` and `ghuss` take those of the
  covariance matrix that the objective uses.
- **A parameter that isn't estimated, set by the `steady_state_model` block** (`steady_state`, `order3_steady_state`): `run.m` tests only the estimated ones, and holds it constant in the derivatives: 0.0316 against 0.0423 at order 2,
  0.0443 against 0.0502 at order 3 (`stderr u`). Dynare.jl switches to `analytic_derivation_mode = -2` and gives the latter. In the NKM the parameter `chi` doesn't move the matched moments, and the two modes agree.
- **An estimated parameter changed by the steady state** (`steady_state_estimated`): MATLAB stops, `Unrecognized field name "dynatol"`.
