# The command `identification` at order 1: the strength, the Monte Carlo sample and the figures

`src/identification/` (`strength.jl`, `sample.jl`, `graphs.jl`, and the report of `display.jl`) against MATLAB Dynare 7.2: `+identification/analysis.m` (the identification strength),
`simulated_moment_uncertainty.m`, `run.m` (the sample of `prior_mc > 1`), `display.m`, `plot.m`, and `+gsa/monte_carlo_filtering_analysis.m`, `stability_mapping_univariate.m`, `smirnov_test.m`,
`stability_mapping_bivariate.m`, `scatter_mcf.m`. The Jacobians and the checks at one point are compared in `../identification`.

| File | What it is |
|---|---|
| `cases.txt` | the cases: model, macro variables, options of the command |
| `sw2007.mod`, `nkm.mod`, `as2007.mod`, `kim2.mod`, `fs2000_corr.mod`, `unit_root.mod` | Smets and Wouters, the NKM without its constraint, and models of `../identification` (its `SOURCE.md`) |
| `switch.mod` | a small model, written for the limit cases: for some values of a parameter a variable has no shock |
| `make_fixtures.m`, `ident_store.m`, `ident_record.m`, `recorded_identification.m`, `inverse_form.m`, `fixed_minimal.m` | write all the files below |
| `inputs.csv`, `fixtures.csv`, `figures.csv`, `reports.txt` | MATLAB's random numbers, its results, the data of its figures, what it prints |
| `margins.csv`, `stock.csv` | how far decisions are from rounding; where the stock files give another result or fail |
| `run_matlab.sh` | runs `make_fixtures` (M4 Mac mini, MATLAB R2026a: about four minutes) |
| `test_identification_strength.jl` | the test |

## Random numbers

The information matrix of the strength is that of a *simulated* sample: the sample enters it, by the derivatives of the predicted state. So the test gives Dynare.jl MATLAB's samples, the
normal numbers of the simulated moments (rounded to six decimals in MATLAB too, for a short file) and the draws from the priors (`IdentificationDraws`), and checks that it uses all of
them. Dynare.jl's own runs use its own generator with a fixed seed.

## The reference: Dynare 7.2 with corrections

`recorded_identification.m` puts copies of Dynare's files into the temporary folder, changed by exact text replacements. Some only record what Dynare doesn't save. The others correct the faults
below; the fixtures are those of the corrected files, and `make_fixtures.m` runs every case with the stock files too: `stock.csv` says where they differ or stop
(the norms of the NKM in it differ in the last bits only: another order of the products).

| Fault of Dynare 7.2 (pydynare's `DYNARE_BUGS.md`) | Seen in |
|---|---|
| `min(eig(AHess)) < -tol_rank` compares with the characters of `'robust'` (#102), and with a number is absolute, whatever the size of the matrix: here relative to it (`sqrt(eps)`) | no case (by reading) |
| One identified parameter: the reduced form keeps one row (#107) | `switch_one` |
| A singular information matrix (Smets and Wouters at the prior mean, whose two collinear pairs are in the header of its file): the variance of a row that depends on an unidentified combination is a number divided by a rounding error, about 1e16 or negative; it is infinite, the weight of the row 0 (`inverse_form.m`) | `sw_*`, `kim2_*` |
| The error code of the likelihood of the simulated sample replaces that of the solution (#982) | no case (by reading) |
| `lik_init > 2` (the diffuse filter): the derivatives of the initial variance are zero in the information matrix, which is wrong (`../analytic_derivation`): the simulated moments, as the manual says | `unit_root` |
| `useautocorr = 1` with simulated moments: the variance of the autocovariances with the Jacobian of the autocorrelations | `as2007_simulated_autocorr` |
| The sample: the first draw has no minimal system (#105); the minimal systems of the draws have different sizes (#826) | `sw_mc`, `switch_first_draws` |
| ... without the reduced form (#106); with `checks_via_subsets` (#981); lags added at the point (#978) | `switch_mc_no_reducedform`, `switch_mc_subsets`, `switch_mc_lags` |
| ... `normalize_jacobians = 0`: `ind_dMINIMAL` and `ind_dSPECTRUM` are not defined for the draws | `as2007_mc_raw` |
| ... a row of a Jacobian that is zero at a draw is divided by zero | `switch_mc` |
| ... `prior_range` with a prior whose support is infinite: the draw never ends (between infinite bounds; `prior_trunc` is applied afterwards) | `as2007_mc_range` |
| ... a criterion that a condition rules out at the point (too few moments) is computed for the draws, with the rows of the point | `switch_first_draws` |
| ... saved in several files (`MaxNumberOfBytes`): the norms of all but the last file are lost | no case (by reading) |
| ... `display.m` never reports the minimal system | all the samples with one |
| The derivatives of a minimal system smaller than the solution (#729) | `../identification` |

`checks_via_subsets` with several draws in `display.m` (#114) is not reachable.

No asymptotic matrix without priors (#103: `prior_bounds.m` or `dsge_likelihood.m` stops, and the moments are simulated): reproduced, both are estimates of the same thing. With fewer shocks than observed
variables (`kim2`) the variance of the forecast errors is singular, and MATLAB's univariate filter ends with an error or with a matrix by the sign of a rounding error (here an error:
`stock.csv`, FALLBACK): Dynare.jl always simulates the moments there.

Which rows of the reduced form and of the dynamic model the strength keeps: MATLAB, those whose variance isn't exactly zero, so that a rounding error of 4e-17 in a derivative that is zero keeps a row; here those
with a derivative above `tol_deriv` for an identified parameter. The same rows in all the cases.

## What is compared

- **The information matrix** `AHess`: 1e-9 of `sqrt(H_ii H_jj)`; 1e-6 (the rule of `../hessian`) with finite differences (`analytic_derivation_mode = -2`: the NKM by default) and from simulated moments.
- **The strengths** 1e-6 relative; the sensitivities `deltaM`, the norms `si_*norm` 1e-8 relative; ranks, sets, rows, flags, the parameters selected by the Smirnov tests and the correlations, and the
  whole report exactly; condition numbers 1e-6 (or 1e-13 on their inverse); collinearity coefficients 1e-9 (1e-7 for the information matrix).
- **The figures**: titles, legends, names and numbers at 1e-8 (after the logarithm where MATLAB draws logarithms); the scatter plots of the parameters behind large condition numbers by their selection; the
  singular vectors of the information matrix at 1e-8 plus what the distance to the next singular value allows for rounding errors.
- With a singular information matrix a parameter all of whose rows depend on an unidentified combination has a norm made of rounding errors: compared at 1e-8 of the largest norm.
- `V`: the singular vectors of the sample are compared by their medians and intervals in the figure, the singular values in the fixtures.

Listed as ill conditioned, by cause, and not compared: `Mco`, `Pco` and `cond` of a matrix without full rank (the rank and sets are); `cond` and `Mco` of a minimal system with fewer states than the
solution (an arbitrary basis). A null space of two or more dimensions: no comparison of its vectors.

`nkm_mode_0` takes the parameter that the `steady_state_model` block computes as constant (`analytic_derivation_mode = 0`, as MATLAB): only for the kernel. The sample has the default, -2: with mode 0 elements that
don't move over the draws have a derivative, and their norms are divided by zero.
