# Smets and Wouters (2007): MATLAB Dynare 7.2 reference fixtures

The model is the general functionality test of the port. This folder holds the clean model files
and the MATLAB Dynare 7.2 results that Dynare.jl has to reproduce. **There is no Julia test yet;
these fixtures are its targets.**

## Source

Smets, Frank and Wouters, Rafael (2007), "Shocks and Frictions in US Business Cycles: A Bayesian
DSGE Approach", American Economic Review 97(3). The Dynare version of Frank Smets, Raf Wouters
and Johannes Pfeifer is `Smets_Wouters_2007_45.mod` in `../../models/DSGE_mod/Smets_Wouters_2007/`
(a read-only snapshot of the DSGE_mod fork; commit and licence in `../../models/DSGE_mod/SOURCE.md`).
The data (`usmodel_data.mat`) and the mode files (`usmodel_mode.mat`, `usmodel_shock_decomp_mode.mat`)
are in the same folder. Nothing in the snapshot was edited.

## Files

| File | What it is |
|---|---|
| `sw2007_common.inc` | Header comment (authors, GPL-3), `var` ... `varobs`, copied exactly (lines 1-402 of `Smets_Wouters_2007_45.mod`). No estimation command, no MATLAB code. |
| `sw2007_default.mod` | `@#include` + `estimation(datafile='usmodel_data.csv', mode_file=usmodel_mode, mode_compute=0, first_obs=1, mh_replic=0, plot_priors=0, nograph, nodiagnostic, smoother, consider_all_endogenous, filter_step_ahead=[1:4], smoothed_state_uncertainty)`: Dynare's default filter (`lik_init=1`), no presample. |
| `sw2007_original.mod` | The original options: `presample=4, lik_init=2, prefilter=0, mh_nblocks=2, mh_jscale=0.20, mh_drop=0.2`, plus `smoother, consider_all_endogenous`, then `shock_decomposition y;`. |
| `sw2007_stoch_simul.mod` | `stoch_simul(order=1, irf=20, nograph);` at the calibration of the file (see below). |
| `usmodel_data.csv` | The 230 observations of the 7 series of `usmodel_data.mat` (`dc dinve dy labobs dw pinfobs robs`, the file's order; `varobs` is `dy dc dinve labobs pinfobs dw robs`), `%.17g`. No date column. |
| `usmodel_mode.mat` | Copy of the snapshot's mode file (`xparam1`, `hh`; no `parameter_names`), next to the models because `mode_file=usmodel_mode` is looked up there. |
| `usmodel_mode_point.csv` | `name,usmodel_mode,usmodel_shock_decomp_mode`: the parameter vectors of the two mode files, in Dynare's order. |
| `make_inputs.m`, `make_inputs_check.txt` | Write the CSVs and check the clean models against the untouched original. |
| `make_fixtures.m`, `eval_point.m` | Write the fixtures below. `eval_point.m` is Dynare's objective (`dsge_likelihood`) at a given vector. |
| `make_mode_fixtures.m` | The two mode searches. |
| `run_matlab.sh` | Runs a script in a temporary folder (batch mode, output redirected). |
| `fixtures_*.csv`, `mode_search.txt` | Results, see below. |
| `supported_today.md` | Static reading of what Dynare.jl accepts today (no Julia was run). |

## How it was run

MATLAB R2026a (26.1.0.3276743, Update 3), Dynare 7.2 (arm64), Apple M4 Mac mini, 2026-12-20, one
MATLAB session at a time, batch mode, on copies in a temporary folder.

```
./run_matlab.sh make_inputs          # about 15 s; needs the snapshot (default SOURCE_DIR)
./run_matlab.sh make_fixtures        # about 20 s including start-up (the script itself: 14 s)
MODE_COMPUTE=4 ./run_matlab.sh make_mode_fixtures                # 19 s
MODE_COMPUTE=5 APPEND=1 ./run_matlab.sh make_mode_fixtures       # 190 s
```

(Run `make_mode_fixtures` with 4 first: it creates the files; `APPEND=1` adds to them.)

## Check of the clean models against the original (`make_inputs_check.txt`)

The untouched `Smets_Wouters_2007_45.mod` needs a figure window: for the batch run only the block
`all_positive = false; ... plot(xi,f);` (`prior_function` loop, `ksdensity`, `figure`; lines
404-414) was removed. `tex`, `optim`, `write_latex_prior_table` and `shock_decomposition y` ran as
in the original, with `usmodel_data.mat`. That run sits in its own folder inside the temporary
one: with `usmodel_data.csv` next to the `.mat`, `datafile=usmodel_data` is ambiguous and Dynare
stops. Result, all `==` (exact, not a tolerance):

- the CSV read back equals the `.mat` data, and Dynare loads the same 230x7 matrix in both runs;
- the 36 estimated parameters come in the same order, and the mode used is `xparam1` of `usmodel_mode.mat`;
- minus the log posterior kernel at the mode-file point: original 1762.5079631076642, clean `sw2007_original.mod` 1762.5079631076642;
- Laplace approximation of the log data density: original and clean -1844.098558722098;
- the smoothed variables (40), smoothed shocks (7) and the whole `oo_.shock_decomposition` array (40 x 9 x 230) are identical.

The default set-up gives a different number at the same point (-1884.9767830784422): it is a
different objective (see below).

## Fixtures

Every number comes from `make_fixtures.m` / `make_mode_fixtures.m`; two `#` header lines give what
the file is, the script, Dynare and MATLAB versions, `computer`, date.

**Likelihood** (`fixtures_likelihood.csv`: `setup,point,quantity,value`, 42 rows; `fixtures_points.csv`:
`point,name,value`, 108 rows; `fixtures_steady_state.csv`: `point,name,value`, 120 rows).
Setups `default` and `original`; points `mode_file` (`xparam1` of `usmodel_mode.mat`),
`initial_values` (the initial values in `estimated_params`, from `set_prior`) and `prior_mean`.
Quantities: `logprior`, `loglik`, `logpost` (= `-` the value of `dsge_likelihood`), `loglik_full`,
`logpost_full` (with `riccati_tol=-1`, the full Kalman filter in every period; Dynare.jl's default is
MATLAB's 1e-6 since 2026-12-22, and the test computes both, setting -1 explicitly for the `_full` ones),
`info`, `info_full` (the `info(1)` of `dsge_likelihood`; 0 everywhere, so no penalty rows). The
parameter names are in MATLAB's order (`stderr ea` ... `calfa`). The objective is `dsge_likelihood`
with the bounds of `dynare_estimation_init` (prior bounds intersected with the bounds of
`estimated_params`). `loglik` equals what `evaluate_likelihood` returns, and `logpost` at the mode
equals the value implied by the estimation command's own Laplace approximation (the script
asserts both, difference 0).

| Setup | Point | log likelihood | log prior | log posterior kernel |
|---|---|---|---|---|
| default | mode_file | -1779.3921175162586 | -23.994069947749836 | -1803.3861874640083 |
| default | initial_values | -2136.3977291015931 | -30.35543092750834 | -2166.7531600291013 |
| default | prior_mean | -96932.224757372664 | 32.799439075343855 | -96899.425318297319 |
| original | mode_file | -1738.5138931599145 | -23.994069947749836 | -1762.5079631076642 |
| original | initial_values | -2023.5085112485906 | -30.35543092750834 | -2053.863942176099 |
| original | prior_mean | -81718.65184309952 | 32.799439075343855 | -81685.852404024175 |

`loglik` and `loglik_full` are identical to the last bit at all six points: with this model the
filter never reaches the steady-state switch of `riccati_tol=1e-6` within 230 periods.
`fixtures_steady_state.csv` is the steady state `dsge_likelihood` used at each point (the model is
`model(linear)`, observables have non-zero steady states, e.g. `dy = ctrend`).

**Smoother** (`fixtures_smoother_default.csv`, `fixtures_smoother_original.csv`, format of
`../smoother/fixtures_fs2000.csv`: `field,name,step,period,name2,value`). Run at the mode-file point
with `riccati_tol=-1` set in a `verbatim` block of a copy of the `.mod` (as the fs2000 smoother
fixture; the likelihood fixtures use the unmodified files). Values are in levels, as Dynare
stores them. **Thinned** to keep the folder small (the full arrays are 4.3 MB):

- `SmoothedVariables`: 14 variables, the 7 observed (`dy dc dinve labobs pinfobs dw robs`) and `y c inve pinf w r lab`;
- `UpdatedVariables`, `FilteredVariables` (default set-up only: MATLAB stores it only when `filter_step_ahead` is given), `FilteredVariablesKStepAhead` (default only, steps 1 and 4, 234 periods): the 7 observed and `y`;
- `State_uncertainty`: the diagonal, for the 14 variables above (default only);
- `SmoothedShocks`: all 7 shocks.

**Shock decomposition** (`fixtures_shock_decomposition.csv`, `variable,component,period,value`, `y`
only, original set-up). `oo_.shock_decomposition` is (endogenous variable) x (9 columns) x (230
periods); columns 1-7 are the shocks in `M_.exo_names` order (`ea eb eg eqs em epinf ew`), 8 is
`initial_values` (smoothed minus the sum of the shocks), 9 is `smoothed` (the smoothed variable in
deviation from its steady state). `options_.shock_decomp.init_state` is 0; the parameter set is the
posterior mode (the mode file's `xparam1`).

**First-order solution** (`fixtures_stoch_simul.csv`, `quantity,name,name2,index,value`) from
`sw2007_stoch_simul.mod`. It is the calibration of the file: the `parameters` assignments
(for example `calfa=.24`, `csigma=1.5`, `cfc=1.5`, `cgy=0.51`,
`constepinf=0.7`, `constebeta=0.742`, `ctrend=0.3982`) and the `shocks` block, **not** the
`estimated_params` initial values. The file lists them as `param` and `stderr` rows; `ccs`, `cinvs`
and `crdpi` are never initialised (NaN, unused). Quantities: `param`, `stderr`, `steady_state`
(from `oo_.dr.ys`), `order_var` (decision-rule position and declaration index), `ghx` (rows in
decision-rule order, columns the 20 state variables `endo(order_var(nstatic+1:nstatic+nspred))`),
`ghu`, `eigval_real`/`eigval_imag`, `variance` (all 40 variables), `correlation` (the 14 variables
above, derived from `oo_.var`), `autocorr` (the diagonal, lags 1 to 5, all variables;
`oo_.autocorr{k}(i,i)`), `variance_decomposition` (percent, `oo_.variance_decomposition`, all 40 x 7) and `irf` (`oo_.irfs`, 20
periods, the 14 variables times 7 shocks). Thinned: the covariance matrix and the off-diagonal
autocorrelations are not written.

**Mode search** (`fixtures_mode.csv`, `mode_search.txt`): from the initial values, default set-up, no
mode file. `mode_compute=5` (newrat): 85 iterations, 17213 evaluations, 166 s, exit flag 1, log
posterior kernel -1527.6583164552148, Laplace approximation -1614.3126753514032, Hessian positive
definite (smallest eigenvalue 0.75, largest 2.8e5). `mode_compute=4` (csminwel) stopped after 19
iterations (841 evaluations, 4 s, "normal step", exit flag 0) at -1547.4922221654149, a worse
point: `cprobp` is on its lower bound (0.50000004), the Hessian diagonal is `Inf` there and the
Laplace approximation is NaN. The two searches differ by up to 2.6 (`csadjcost`); newrat is the
reference for a mode (its value is higher). Both start at -2166.7531600291013.

## Surprising or worth knowing

- `usmodel_mode.mat` has no `parameter_names` and Dynare says it "has been generated using an older
  version". Its point is a mode of the **original** set-up only as far as the file says so: the
  default set-up's posterior kernel there (-1803.4) is far below what newrat finds from the
  initial values (-1527.7, default set-up), so the file's point is not a mode of the default set-up.
  I did not test whether it is a stationary point of the original objective.
- `usmodel_shock_decomp_mode.mat` is a different point (all 36 entries differ, the largest by 1.43 in `constelab`: -0.103 vs 1.326;
  `make_inputs_check.txt` lists every entry). Its `parameter_names` use the older spelling (`ea`, not `stderr ea`).
- `cbeta=.9995;` in the file is not a declared parameter: the preprocessor makes a `native`
  statement of it, MATLAB just sets a workspace variable. Harmless, but a `.mod` reader must not
  choke on it.
- `stoch_simul` leaves `oo_.steady_state` at zeros when `steady` has not run; the steady state of
  the solution is `oo_.dr.ys`, which the fixture uses.
- Dynare's data order is that of `varobs`, not that of the `.mat` file.
- The estimation prints a warning that `ccs cinvs crdpi` have no value; the likelihood does not use them.
- `FilteredVariables` is absent from `oo_` in the original set-up (no `filter_step_ahead`).
- At the three points no likelihood failed; the fixtures contain no penalty case.
- The kernel at the prior mean is hugely negative (-96899) and the prior at its mean is positive
  (+32.8, a density above 1 for the inverse-gamma shocks), as expected.
- The file `estimated_params` initial value for `stderr eb` (0.1818513) differs from the `shocks`
  block (1.8513), which is why the `initial_values` point is not the calibration.
