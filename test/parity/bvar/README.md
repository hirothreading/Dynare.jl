# Parity test: BVAR models à la Sims (`bvar_density`, `bvar_forecast`, `bvar_irf`)

`src/bvar.jl` against MATLAB Dynare 7.2's `matlab/+bvar/{toolbox,density,irf,forecast}.m` (stock files).

## Files

| File | Content |
|---|---|
| `cases.txt`, `bvar_and_dsge.mod` | the cases: variables and commands (sources: `SOURCE.md`) |
| `make_fixtures.m`, `bvar_case.m`, `run_matlab.sh` | the MATLAB scripts |
| `fixtures.csv`, `info.csv`, `draws.csv` | their output: the results of each command; the errors; the random draws |
| `bvar_sample.csv`, `with_missing.csv`, `make_data.sh`, `bvar_data.mat` | the data |

## The draws

Before each random command the MATLAB script sets the generator to `rng(1, 'twister')`. Afterwards it checks that the generator is in the state
that `randn(n, 1)` leaves, with `n` the number of draws that the code asks for: the draws of every command are the first numbers of the one
sequence of `draws.csv`. The Julia functions take the source of their draws as an argument (`normal`), and the test gives them that sequence.
The eigenvectors and singular vectors of the algorithm have no free sign in what it computes, so nothing else depends on the LAPACK library.

## What is compared

- `bvar_density`: the log marginal densities; `df`, `S`, `XXi`, `PhiHat` of the prior and of the posterior at each number of lags.
- `bvar_forecast`: every statistic of `oo_.bvar.forecast`, with and without shocks, the RMSE, and the last draw of the simulations.
- `bvar_irf`: every statistic of `oo_.bvar.irf`, and the last draw.
- The errors: a case that fails in MATLAB fails in Dynare.jl, with Dynare's message, or Dynare.jl's own where MATLAB stops with an
  indexing error or the like (`BVAR_OTHER_MESSAGES`).
- `error_missing_value`: with a missing observation MATLAB's posterior is `NaN`, and yet it prints a finite marginal density (`chol` of a `NaN` matrix
  returns an empty factor, which density.m takes for the factor). Dynare.jl stops.

Tolerance: `|Julia - MATLAB| <= 1e-9 max(1, |MATLAB|)`; for a quantity whose values are all below 1, relative to the largest of them. No case is
listed as ill conditioned.

With Dynare.jl's own draws (20001): mean and variance of the forecast of the first period against their exact values.

## Where Dynare.jl doesn't give MATLAB's result

`forecast = 1` (`sw3_one_period`): forecast.m calls `squeeze` on a 1 × 1 × draws array, which gives a column, and takes the statistics along the
second dimension. `with_shocks.Mean` and `Median` are then the draws themselves, and `Var` (also of `no_shock`) zeros. Dynare.jl returns
the mean, the median and the variance; the test checks MATLAB's values against the draws.

An improper prior (`sw3_no_lambda`, `sw3_negative_lambda`, `pyd_lambda0`, `pyd_negative`): with `bvar_prior_lambda <= 0`, a constant and no
training sample, the prior has no information on the constant. MATLAB's prior is `NaN`, and it prints a finite marginal density for the same reason as with a
missing observation. Dynare.jl gives `NaN` and a message. The posterior, which is proper, is compared.

MATLAB's faults that Dynare.jl reproduces (the responses of `bvar_irf` after the first period; the RMSE with `prefilter`; `bvar_replic + 1` draws
in `bvar_forecast`) are in `PORTING_STATUS.md`, Known discrepancies.
