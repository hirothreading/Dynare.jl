# Parity test: DSGE-VAR (`estimation(dsge_var, dsge_varlag)`)

MATLAB Dynare 7.2: `estimation/dsge_var_likelihood.m`, `estimation/check_dsge_var_model.m`, `var_sample_moments.m`, `utilities/dataset/makedataset.m` (the initial
observations), the DSGE-VAR parts of `estimation/dynare_estimation_init.m`, `dynare_estimation_1.m`, `dynare_estimation.m`, `check_list_of_variables.m` and
`estimation/PosteriorIRF.m`, `PosteriorIRF_core1.m`, `PosteriorIRF_core2.m`. Dynare.jl: `src/estimation/dsge_var.jl`.

## Cases (`cases.txt`)

| Case | Model | Weight, lags | What |
|---|---|---|---|
| `rabanal_calibrated` | Dynare's test suite | 0.8, 4 | csminwel, MCMC (1 chain of 400), posterior IRFs (30 draws, 12 periods) |
| `rabanal_estimated` | Dynare's test suite | estimated, 4 | csminwel, MCMC (2 chains of 300), posterior IRFs (10 draws, 8 periods: too few for HPD intervals, `NaN`) |
| `rabanal_infinite` | the first | `inf`, 4 | newrat (`mode_compute = 5`) |
| `rabanal_prefilter` | the first | 1.2, 1 | `prefilter = 1`, fixed points |
| `sw_calibrated` | Smets and Wouters (2007) | 1, 4 | csminwel, smoother |
| `sw_estimated` | Smets and Wouters (2007) | estimated, 2 | csminwel |
| `levels`, `loglinear` | `growth.mod` | 0.9, 3 and 2 | a steady state that depends on a parameter, in levels and with `loglinear`, fixed points |

The commands of the test suite have `optim=('NumgradAlgorithm',3)` and `silent_optimizer`, which Dynare.jl's `estimation` doesn't support, 2000 draws and a data file
`.m`, which `datafile` doesn't read: `cases.txt` replaces the command (default gradient, shorter chains, the same data as `.csv`), for MATLAB and for Julia.

## Checks and tolerances

`|Julia - MATLAB| <= 1e-9 max(1, |MATLAB|)` unless another tolerance is given.

- Starting values, bounds, number of observations, sample moments (`mYY`, `mYX`, `mXX`).
- The objective at fixed points (`points_*.csv`): value, error code, penalty, log prior density, and at some of them the VAR (`PHI_tilde`, `SIGMA_u_tilde`, `iXX`,
  `PHI_star`, `SIGMA_u_star`). Points: the starting values, the mode, four points around it, outside each bound (codes 41, 42), indeterminacy (4), a
  unit root (3), and, for a calibrated weight, the weights 0.9 and 1.05 times the smallest one for a proper prior (code 51 below it), 1.7, 25 and `inf`.
- At MATLAB's mode: the Hessian, the standard deviations and the Laplace approximation with the tolerances of `../hessian` (1e-6 of the scale of each entry, 1e-5
  relative, 1e-4), and `oo_.dsge_var.posterior_mode`. At a mode on a bound (`rabanal_infinite`: a standard deviation at the upper bound of its prior) the Hessian has infinite
  and `NaN` entries: the same ones as MATLAB's.
- The mode searches, `rabanal_*`: a replay (Dynare.jl's optimizer gets MATLAB's value at each point it asks for, and must ask for MATLAB's points in order and end where MATLAB ends), and
  Dynare.jl's own objective at every point of MATLAB's search, with the codes and penalties. newrat gets no contributions per period from this objective, as in
  MATLAB, hence no outer product of the gradients.
- The end of Dynare.jl's own search: the criteria of `../newrat` and `../hessian` (0.01 posterior standard deviation, 1e-6 for the log posterior; 1e-2 for the standard
  deviations and the Laplace approximation).
- The MCMC on MATLAB's random numbers (as `../mcmc`: draws 1e-10, log posterior 1e-6, modified harmonic mean 1e-8).
- The posterior IRFs of the DSGE model and of the VAR on MATLAB's parameter draws and normal numbers: mean, median, variance, HPD interval, deciles.
- The smoother of the DSGE model at MATLAB's mode (`sw_calibrated`), on the sample with its initial observations.
- `behaviour_cases.txt`, `matlab_behaviour.txt`, `behaviour_noise.csv`: other options and what MATLAB rejects. Where a case runs, the value of the objective at the starting values is compared: it is a point of the likelihood of `growth.mod`, listed as ill conditioned below, so with the measured-noise criterion and MATLAB's own move at that point (`behaviour_noise.csv`, written by `make_behaviour.m`; 6.3e-7 for the four cases with three lags, where the plain tolerance is 4.2e-7; the case without lags moves by 1.5e-11 and keeps the plain rule). MATLAB's messages are compared as text (its dates `1Y`, `2Y` of a file without
  dates are the numbers of the rows here).

## Listed as ill conditioned

These checks use the measured-noise criterion (`../measured_noise.jl`) with MATLAB's own moves (`noise.csv`, `make_noise.m`), in addition to their plain tolerance. They are
listed by their cause:

- the Hessian of the two cases of Smets and Wouters, and the standard deviations and the Laplace approximation from it. The likelihood inverts the second moments of
  the regressors of a VAR in seven variables, nearly collinear in the DSGE model; rounding moves the objective by about 1e-11, and the second differences of `hessian.m` divide
  that by the product of two small steps;
- the end of the search of `rabanal_infinite` by newrat, which works with finite differences and stops when the improvement is small, here with a parameter on its bound;
- the objective and the VAR at the points of `levels` and `loglinear`: the moments of a DSGE-VAR are not centred, and these variables move by about 2% around their
  means, so that the covariance matrix of the innovations is a difference of numbers 1e4 times larger. The likelihood multiplies the logarithm of its determinant by the weight times the
  number of observations (2500 for the weight 25).

Not compared: the codes 52 and 53 (a covariance matrix of the innovations that is not positive definite) at a point. Both matrices are
Schur complements of second moments, positive semidefinite in exact arithmetic, so that only rounding can give these codes. Their messages are compared.

## Regenerate

`./run_matlab.sh make_inputs` (the data), `./run_matlab.sh` (fixtures, two minutes; `fixed_points.m` and `evaluate_point.m` are its functions shared with `make_noise.m`), `./run_matlab.sh make_noise`, `./run_matlab.sh make_behaviour`, on the same machine
(`DYNARE_REF`, `MATLAB` and `OUT_DIR` can be overridden).
