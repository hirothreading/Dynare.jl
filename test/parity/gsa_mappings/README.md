# The command sensitivity: restrictions, reduced form and fit

`src/gsa/{restrictions,calibration,reduced_form,fit}.jl` against MATLAB Dynare 7.2 (`matlab/+gsa/run.m`, `stability_mapping.m`, `map_calibration.m`, `reduced_form_mapping.m`,
`monte_carlo_filtering.m`, `endogenous_prior_restrictions.m`, `estimation/prior_posterior_statistics_core.m`). The samples and the stability mapping have their own test,
`../gsa_stability`, whose models are used here.

## Cases (`cases.txt`)

- Smets and Wouters (2007): restrictions on responses and moments, the reduced form, and the fit of seven variables, over the ranges of the priors (`sw_fit`) and near the mode;
- the NKM without its constraint: responses relative to the shock, a saved sample (`load_stab = 1, stab = 0`), all the endogenous variables, a part of the observed variables;
- `ls2003`: other thresholds for a loaded sample, demeaned data, the neighbourhood of the calibration, `lik_only`; `data_ca1.csv`: the numbers of Dynare's `tests/gsa/data_ca1.m` (`../gsa_stability/SOURCE.md`);
- `toy`: a unit root (moments that don't exist, the diffuse filter), a range with few, none, nearly all or all the coefficients, restrictions together with the fit, after an `estimation`.

## What is compared

MATLAB's permutations (`inputs.csv`) are replayed.

- exactly: the draws in each group, the error codes, which restriction each draw violates, the parameters selected and the correlated pairs, the order of the draws by fit, and what the
  command prints (without empty lines);
- within `1e-9 max(1, |MATLAB|)`: the decision rules (the first draw and the sum), the responses and moments, the log posterior kernel and likelihood, the RMSE and the R2 (the first 40
  draws and the sums over all), the p-values and statistics of the tests;
- with the measured-noise criterion (`../measured_noise.jl`): the likelihood and the fit in `sw_fit`, `ls_fit` and `ls_lik_only`. Their draws are spread over the priors, also far from
  the mode, where the log likelihood reaches -1e5; `make_noise.m` measured how far MATLAB's own numbers move there. The same numbers in the printed tables get the same bound.
  Every entry that doesn't move that much keeps the plain tolerance, and so does `sw_fit_near_mode`.

`run_matlab.sh` runs `make_fixtures.m`, `run_matlab.sh make_noise` the other script. `GS_ONLY=toy,nkm` runs the test for some models.

## Corrections of MATLAB in the fixtures

Named corrections in the copies of Dynare's files (`make_fixtures.m`); the stock files give no result or a wrong one there:

1. `reduced_form_mapping.m` stops ("Index exceeds array bounds") with `threshold_redform` unless `options_.TeX` is set: it reads the TeX names of the variables, which are empty. Found here;
2. `monte_carlo_filtering.m` reshapes the one-step ahead forecasts at the `mode_file` in the place of transposing them, which mixes the variables and the periods (pydynare's DYNARE_BUGS.md, #124);
3. `lik_only = 1` always stops at the scatter plot of the R2, which are not computed (#122).

## Other differences

- MATLAB stops at a figure when all the best draws violate a restriction (equal limits of an axis at minus infinity); Dynare.jl goes on;
- both smoothers stop the command with "F is singular" when the reciprocal condition number of a forecast error variance is below `kalman_tol`; at a draw near that limit one program can stop
  and the other not. Seen once, in 512 draws over the ranges of Smets and Wouters: MATLAB stopped, Dynare.jl went on (5e-10 there, the limit is 1e-10);
- a variable whose fit is the same at all the draws: its column shifts the others in MATLAB's tables (#123), not here (from reading; no case);
- MATLAB keeps the data of the first `sensitivity` with `rmse = 1` of a session (persistent variables of `evaluate_likelihood.m`): a second one with another data file or sample gets the
  likelihood of the first data. Not here (from reading; the scripts clear the function);
- a restriction with the bound 0 on a response that has died out is decided by the sign of a rounding error, in both programs;
- `load_stab` and `stab = 0` take the sample of an earlier command of the same session, not of a file; the `.mat` files are not written;
- with an MCMC of the same model before, MATLAB takes the posterior mean in the place of the mode of the `mode_file`: not here (from reading);
- the figures are drawn with Plots.jl; those of a run with `nograph` are not drawn at all (#120).
