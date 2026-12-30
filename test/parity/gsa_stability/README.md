# The command sensitivity: samples and stability mapping

`src/gsa/` against MATLAB Dynare 7.2 (`matlab/+gsa/run.m`, `stability_mapping.m`, `prior_draw.m`, `monte_carlo_filtering_analysis.m`, `stability_mapping_univariate.m`,
`stability_mapping_bivariate.m`, `smirnov_test.m`). The generator of the default sample has its own test, `../gsa_sobol`.

## Models and cases (`cases.txt`)

- `sw2007`: Smets and Wouters (2007), 36 estimated parameters: the default command (2048 draws), the priors, the shuffled sequence;
- `nkm`: the NKM of the OccBin tests without its constraint: the default, the priors, the neighbourhood of the calibration and of a mode file, the normal distribution around a mode file;
- `ls2003`: the model of Dynare's own test (`SOURCE.md`); with `SHAPES = 1` a prior of every shape, also shifted, correlations, a measurement error, in an order that MATLAB changes;
- `toy`: every way in which a solution can fail (no steady state, explosive, indeterminate, rank condition), parameters without priors, a unit root, after an `estimation`.

`nkm_point.mat` (`make_point.m`) and `toy_data.csv` are inputs of both programs, not results.

## What is compared

MATLAB's random numbers (`inputs.csv`: the permutations and the normal numbers) are replayed.

- exactly: which draws have a unique stable solution, which are explosive, indeterminate, without solution, the error code of every draw, the parameters selected and the correlated pairs,
  and what the command prints from its title on (without empty lines);
- within `1e-9 max(1, |MATLAB|)`: the sample (the first 60 draws, and the means and mean squares of all), the steady states, the p-values and statistics of the Smirnov tests, the parameter vector
  `x0`, and the moduli of the eigenvalues (`1/|λ|` where `|λ| > 1`: some are infinite). The largest gap measured is given in `PORTING_STATUS.md`.

Fixtures: `make_fixtures.m`, run by `run_matlab.sh`, stock Dynare 7.2; the header of each file names the machine. Two files are copied with text replacements that only record. `timings.txt`
is not a fixture. `GS_ONLY=toy,nkm` runs the test for some models, `GS_VERBOSE=1` prints every gap.

## What MATLAB does and is not reproduced

- the eigenvalues (`egg`) of the draws before the first one with a solution are set to zero there (`stability_mapping.m` allocates the matrix again); here they are kept, and the test skips
  these draws. Nothing else depends on them;
- the steady state of a draw without one is `NaN` here, the numbers of the failed attempt there;
- the `.mat` files of the folder `<model>/gsa` are not written (`Dynare.sensitivity_results` has their contents); the figures are drawn with Plots.jl;
- the warning that `order = 2`, Dynare's default, is reset to 1.

Reproduced although surprising: the roots are compared with `1 - 1e-6` before any `estimation` and with `1 + 1e-6` after one; a draw that fails the rank condition counts as explosive; the
tables of correlations are not printed (`noprint`), only the messages that there are none; without a restriction on moments or IRFs all the stable draws are still compared with an
empty group (p-value 1: left out of the results here).
