# `model_comparison`: parity with MATLAB Dynare 7.2

`test_model_comparison.jl` compares the command `model_comparison` (matlab/estimation/model_comparison.m) with `fixtures.csv`
(`oo_.Model_Comparison`), `info.csv` (errors) and `tables.txt` (what the command prints), written by `make_fixtures.m` (run with
`run_matlab.sh`) on the stock Dynare 7.2 files. Machine, versions and date: headers of the files. Sources of the models:
`SOURCE.md`.

1. **The densities of MATLAB.** The cases of `cases.txt` run through `dynare()`; the densities are read from MATLAB's results files
   (`matlab_results/`), so both programs start from the same numbers. Every field of `oo_.Model_Comparison`:
   `|Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)`; the printed table or message: the same text (but MATLAB's "I cant't find"). `cmp_a_results.mat` is the file as Dynare
   saves it; of the others the script keeps `oo_.MarginalDensity` and `oo_.mle_mode` only.
2. **Estimations of Dynare.jl at MATLAB's modes** (`mode_file`, `mode_compute = 0`): Smets and Wouters (2007) with four
   estimated parameters and 80 observations, and with one of them, the response of the interest rate to inflation, fixed at its prior mean; NKM with the piecewise Kalman filter
   against NKM without the bound. Same tolerance, that of `../sw2007` and `../occbin_nkm` for the Laplace approximation.
3. **Estimations of Dynare.jl with their own mode search** (`cmp_a`, `cmp_b`, `cmp_compare`): the Laplace approximations within 1e-2 of
   MATLAB's, the tolerance of `../hessian/test_hessian.jl` for a command that ends at its own mode, and so the probabilities. The modified
   harmonic mean comes from other draws than MATLAB's: only that the command takes the densities of the estimations is checked
   (its value is compared with MATLAB's in `../mcmc`).

Where Dynare.jl differs from MATLAB on purpose:

| Case | MATLAB | Dynare.jl |
| --- | --- | --- |
| `extension` (`'cmp_a.mod'`) | error: it looks for `cmp_a/Outputcmp_a_results.mat` | reads the results of `cmp_a` |
| `folder` (`'sub/cmp_a'`) | error: it looks for `sub/cmp_a/Output/sub/cmp_a_results.mat` | reads `sub/cmp_a/Output/cmp_a_results.mat` |
| `current_name_in_folder` (`'sub/cmp_compare'` in `cmp_compare.mod`) | takes the current model without a word | reads the results of `sub/cmp_compare` |
| `same_model_twice` | the preprocessor stops | the same |
| `estimator_reset` | the models of an earlier `model_comparison` stay in `oo_.Model_Comparison` | the results are those of the last command |
