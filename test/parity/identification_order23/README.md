# The command `identification` at orders 2 and 3, and the derivatives of the pruned state space

`src/identification/` and `src/pruned_state_space_derivs.jl` against MATLAB Dynare 7.2: `+identification/run.m`, `analysis.m`, `get_jacobians.m`, `numerical_objective.m`, `checks.m`, `display.m` with `order = 2` and `3`, and
`+pruned_SS/pruned_state_space_system.m` with `compute_derivs = 1` (with `prodmom_deriv.m`). Order 1: `../identification` and `../identification_strength`; the derivatives of the decision rule: `../params_derivs_order23`.

What the orders change (Mutschler, 2015; the manual says the same): the moments and the spectrum are those of the pruned state space; the reduced form has `ghxx`, ..., `ghuss` and the dynamic model its second and third derivatives; the
minimal system is that of order 1 with the mean of the order; the strength always comes from simulated moments, which MATLAB simulates with the model of order 1.

| File | What it is |
|---|---|
| `cases.txt`, `pruned_cases.txt` | the cases: model, macro variables, options of the command; the cases of the pruned state space called directly |
| `nkm.mod`, `as2007.mod`, `kim2.mod`, `BrockMirman.mod`, `fs2000_corr.mod`, `sw2007.mod` | files that include the models of the other folders (`SOURCE.md`) |
| `make_fixtures.m`, `make_pruned.m`, `ident_store23.m`, `IDENT_OUT_seconds.m`, `corrected_order23.m`, `run_matlab.sh` | write the files below (M4 Mac mini, MATLAB R2026a: about a minute and a half, and a minute). They use the scripts of `../identification_strength` and `../_common` |
| `<case>.mat`, `pruned_<case>_<order>.mat` | MATLAB's results |
| `stock.csv`, `pruned_stock.csv` | where the stock files give another result, or fail |
| `gaps.csv` | the finite differences of mode -1 against the analytic derivatives, in MATLAB, with the stock and with the corrected files |
| `margins.csv`, `seconds.csv` | how far the ranks and the choice of the rows are from rounding; the time of each command |
| `test_identification_order23.jl` | the test |

## The reference: Dynare 7.2 with corrections

`corrected_order23.m` changes copies of Dynare's files by exact text replacements; the corrections of `../identification_strength` (`recorded_identification.m`: the minimal system #729, the sample) are applied too. Every case also runs with the
stock files. All but the last of these faults are at **order 3** only: at order 2 the stock results differ in the minimal system (#729) alone.

| Fault of Dynare 7.2 (number in pydynare's `DYNARE_BUGS.md`) | Correction |
|---|---|
| `get_perturbation_params_derivs.m`: `dghuss` with two or more shocks (not in the list; `../params_derivs_order23`) | the permutation matrix `P_uu_u` |
| `pruned_state_space_system.m` (#879): the derivative of the fourth moments of the last standard error or correlation is left out of that of `E[xrd xf']` | `jp2 <=` for `jp2 <` |
| `pruned_state_space_system.m` (#879): the derivative of the autocovariances multiplies `dA` by the variance of the next lag | the two lines exchanged |
| `get_jacobians.m` (#880): `dDYNAMIC` has the derivatives of the second derivatives of the model twice, those of the third ones not at all; and `DYNAMIC` has the third derivatives without their symmetric elements, `dg3` with them | `dg3` in its place; `unfold_g3` |
| `get_jacobians.m`, modes 0 and -2: the spectrum takes only the covariance of the innovations as dependent on the standard errors and correlations of the shocks; at order 3 `A`, `B`, `C`, `D` depend on them too, by `ghs2`, `ghxss` and `ghuss` (not in the list) | the formula of the other parameters |
| the spectrum at order 3 (all modes) takes the innovations of the pruned state space as white noise, but `kron(xf(-1), kron(u, u))` has the mean `kron(xf(-1), vec(Sigma_e))` given the past (not in the list; the function that computes the moments takes it into account, `E_inovzlag1`) | this mean goes into `A` and `C`, and out of the innovation's variance (`white` in the fixtures; `pruned_spectral_form` in Dynare.jl) |
| a model whose second derivatives are zero stops (#979: `sw_2`) | none: Dynare.jl analyses it at order 1, with a message |

The evidence is MATLAB's own mode -1, finite differences of the moments and of the spectrum (`gaps.csv`): with the stock files the Jacobian of the moments of `as2007` at order 3 is off by 54 % of the largest element of a column, that of the spectrum
by 9 %, that of the moments of `brock_mirman` by 160 %; with the corrected files by less than 1e-5, 1e-5 and 1e-7 (the noise of the finite differences, which changes from one run to the next at order 3). **The faults change the answers**: at order 3 stock MATLAB says that all five parameters of the Brock and Mirman model are identified by the
moments (rank 5) although the standard error of the shock and `sigA` enter it only as a product (the corrected rank is 4, as at order 2 and in every other criterion), and gives `as2007` the rank 19 in place of 18.

The two faults of the spectrum are separate: finite differences of MATLAB's own spectral density can show the first one only, because the density is wrong too. Its evidence is that the integral of a spectral density is the variance: with Dynare's formula at order 3 it is
1.57, 1.39 and 1.13 times the variance of `y`, `p` and `R` in `as2007` and 0.70 times that of `C` and `K` in `brock_mirman` (at order 2: 1). With the corrected system it is the variance (a check of the test, on all the pruned cases). The largest effect on the Gram
matrix: 69 % (`as2007_3`), 71 % (`brock_3`); 6e-5 for the NKM.

## What is compared

- **The Jacobians** of the moments, the reduced form, the dynamic model (every element that is not zero) and the minimal system, and the Gram matrix of the spectrum: 1e-8 of the largest element of each column (not below 1e-6 of that of the matrix).
  The ranks, sets, rows, flags and the whole report exactly.
- **Listed as ill conditioned, by cause** (the measured-noise criterion of `../measured_noise.jl`; MATLAB's own moves are in the `.mat` files, `noise`; an element that may not be listed keeps the plain tolerance):
  - *the modes with finite differences* (-1 and -2), whose steps divide the rounding errors of the solution by 2e-5. Where a parameter is not identified its column is made of this noise, which decides the sets of parameters: there only the ranks, the number of sets and the
    rows are compared, and the report up to its first criterion;
  - *order 3*, whose decision rule comes from another solver in MATLAB (`k_order_perturbation`) than order 2: its `ghxx` of the NKM differs from that of order 2 by 2e-14 of the scale, and that is enough to move MATLAB's own
    `dghxx` with respect to `varphip` by 6e-7 of its largest element (the derivative is small and the difference of large terms). At order 2 Dynare.jl agrees with MATLAB within 1e-12. Not the case with the strength (`fs2000_3`), whose random numbers would be others.
- **The pruned state space**: every matrix, the moments and their derivatives at 1e-9 of the largest element of the array; of the largest models `dA`, `dB` and `dVarinov` for some parameters only (the size of the file). MATLAB's `dCorr_y` has the derivatives of the
  variances on its diagonal, Dynare.jl's zeros. The values are also compared with those of the function that GMM uses, at 1e-12.
- The strength from MATLAB's own normal numbers and the sample from its draws of the priors (`IdentificationDraws`): the information matrix 1e-6 of `sqrt(H_ii H_jj)`, the strengths 1e-6 relative.
- Not compared, by cause: collinearity coefficients and condition numbers of a matrix without full rank; the Jacobian of a minimal system with fewer states than the solution (an arbitrary basis: its singular values and
  rank are); the checks of the spectrum in `as2007_3_spectrum_m1`, where the smallest singular values are the noise of the finite differences, and in `as2007_3_spectrum_1`, where the rounding errors of MATLAB's Kronecker
  products decide whether two proportional columns count as collinear. The matrices themselves are.
- `dREDUCEDFORM` of the NKM at order 3 for five parameters (the size of the file); all of them are in `../params_derivs_order23`.

The options of the commands keep the decisions away from rounding (`margins.csv`): `tol_rank` between the noise and the smallest singular value, `tol_deriv = 1e-5` where rows of the reduced form are made of rounding errors.
**A second run of the scripts** gives the same files at order 2, bit for bit. At order 3 they differ in the last bits (`../params_derivs_order23/README.md`), at most 1e-13 of the scale in `pruned_*_3.mat`; so what is made of rounding errors is another number each time, all of it in
fields that are not compared: `cond` of the matrices without full rank, and in `as2007_3_mode_m1`, `as2007_3_spectrum_m1` and `brock_3_mode_m1` the sets of parameters (`indno`, `jweak`) and the report.
