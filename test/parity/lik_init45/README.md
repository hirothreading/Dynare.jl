# Parity test: `lik_init = 4` and `lik_init = 5`

The initial variance of the state in `estimation`: 4, the solution of the Riccati equation of the Kalman filter; 5,
`Harvey_scale_factor` (10) on the unit roots and the unconditional variance of the stationary variables. Linear likelihood,
OccBin likelihoods (piecewise Kalman filter PKF, inversion filter IVF) and the smoothers after `estimation(mode_compute = 0)`.
Reference: stock MATLAB Dynare 7.2 (`../_common/use_stock_dynare72.m`), **MATLAB R2025b on the 2013 Mac Pro (x86_64)**, the
machine where Dynare's Riccati solver runs (below).
Tolerance: `|Julia - MATLAB| <= 1e-9 max(1, |MATLAB|)`.

## What the reference is for `lik_init = 4`: read this first

`kalman_steady_state` is a mex file of Dynare. **The one of the macOS arm64 package of Dynare 7.2 (and of 7.1) can't be
loaded**: it needs the symbol `sb02od_` of the SLICOT library, which no file of the package provides (`nm -m` lists it as
undefined, "dynamically looked up"; `dlopen`: "symbol not found in flat namespace '_sb02od_'"). On an M-series Mac MATLAB
then

- in the likelihood prints "I am not able to solve the Riccati equation, so I switch to lik_init=1!" in every evaluation and
  uses the unconditional variance (with `qz_criterium = 1 + 1e-6`: zero variance along the unit roots);
- in `DsgeSmoother.m`, which has no such fallback, stops with the error of the mex file: `estimation(lik_init = 4)` ends in an
  error after the mode search, OccBin with the piecewise smoother included.

The x86_64 package's mex file loads, so the fixtures of this folder come from the Mac Pro (`mex,mex,loads` is 1 in
`fixtures_info.csv`; the first fixtures, from the M4, held the fallback only). They hold two kinds of runs:

| Fixtures | `kalman_steady_state` | What the comparison shows |
|---|---|---|
| `lik4`, cases `mex` | Dynare's mex file | Dynare.jl's solver against Dynare's, and everything that starts from its variance |
| `lik4s`, cases `substitute` | a `.m` file written by `make_fixtures.m`: the variance recursion iterated to its fixed point | Dynare.jl's solver against another method in MATLAB, and stock Dynare's filters and smoothers started from that variance |

Dynare.jl's initial variance agrees with the mex file's to 5.0e-14 (largest gap, NKM with a unit root and measurement
errors; 3.5e-14 on Smets and Wouters (2007) where both switch to `lik_init = 1`, 3.2e-14 with measurement errors), the
linear likelihoods to 1.0e-11 and the piecewise filter's to 9.0e-10, but for the case of the next section.

On a machine where the mex file doesn't load, the same script writes the fallback in the `lik4` rows, and the test then runs
Dynare.jl with `Dynare.set_riccati_solver!(context, false)`, which behaves as that MATLAB.
`../occbin_filter_options/fixtures_likelihood.csv` (M4) has such `lik4` values on NKM, compared that way.

## Where the Riccati equation has no usable solution

With observed growth rates of stationary variables and no measurement errors, the pencil of the Riccati equation has
eigenvalues on the unit circle (Smets and Wouters (2007): 8 within 2e-8 of it, from `dy`, `dc`, `dinve`, `dw`), and with an
unobserved unit root too. Rounding puts them inside or outside at random, and Dynare's solver then finds a solution or
doesn't ("The computed dimension of the solution does not equal n!"), from one parameter vector to the next. On the Mac
Pro, case `sw`: it switches to `lik_init = 1` at the prior mean and at `draw_2`, and finds a solution at the mode and at
`draw_1` (minus the log posterior 1958.35 instead of 1803.39 at the mode); with every parameter moved by 1e-13 the outcome
changes in 3, 1, 2 and 3 of 4 runs at these four points (rows `switch_noise`, measured at every `lik4` point of part a:
0 of 4 everywhere else), and where it finds a solution the value moves by 2e-7 (relative).

Dynare.jl counts eigenvalues within 1e-6 of the circle as on it and switches to `lik_init = 1`, always: a deterministic
objective. Without that tolerance its solver flips too, but not at MATLAB's points (tried: a solution at the prior mean,
none at the mode and at `draw_1`). So **on Smets and Wouters (2007) without measurement errors `lik_init = 4` can't agree
with MATLAB point by point**: where MATLAB's base run found a solution the comparison is `@test_broken` (4: the mode and
`draw_1`, `kalman_algo` 0 and 2), where it switched it is tested. With measurement errors (`sw_me`) there is a solution, the
same in both. The smoother (`sw_4`) stops in both.

## `lik_init = 5` in the likelihood: a bug of Dynare 7.2, reproduced

`dsge_likelihood.m` starts from `Pstar = Harvey_scale_factor*eye(nunit)`, `nunit` being the number of unit roots, where
`DsgeSmoother.m` has `eye(np)`, the size of the state vector. The assignment `Pstar(stable, stable) = ...` that follows makes the
matrix grow, with zeros. With the state vector in MATLAB's order (that of the decision rules):

- a nonstationary variable gets 10 only if it is among the first `nunit` variables (`u_zyc`), otherwise **zero** variance: the
  opposite of a diffuse start (`u_yzc`; `ylev` and `zrw` of `nkm_rw.inc`);
- if the last variables are nonstationary the matrix is too small and MATLAB stops in `kalman_filter.m` with an error on
  matrix sizes (`u_ycz`, `tr1`). Dynare.jl raises an error that says why.

What was meant is the smoother's version. `make_fixtures.m` rebuilds `Pstar` from the stock lines and checks that
`kalman_filter` started from it gives the objective of `dsge_likelihood` (rows `filter_check`). On a stationary model both
versions are the unconditional variance: `lik_init = 5` is `lik_init = 1`.

## Zero variances

Where a unit root gets no variance (`lik5` where the bug bites; `lik4` on a machine without the solver) and there are no
measurement errors, the forecast error variance of period 1 is singular: the multivariate filter gives up (info 50 with
`nouni`, and the check of the starting values stops the `estimation` command) and the univariate filter skips the
observation, unless rounding makes its variance slightly negative: then the result is NaN (info 45). `make_fixtures.m` runs
every such evaluation four more times with the parameters moved by 1e-13 (`nan_noise`: runs whose code changes, smallest and
largest value). Where MATLAB's base run is NaN and a perturbed run is not, the test accepts a value
(`measured_noise_nan_check` of `../measured_noise.jl`; no point of the Mac Pro's run: its code never changes).

## Ill-conditioned points

The variances of the OccBin smoother with `lik_init = 5` on NKM with a unit root (cases `rw*_pkf_5*`: initial variance 10 for `ylev`
and `zrw`, states with standard deviations near 0.005) are compared with the measured-noise criterion of
`../measured_noise.jl`, as `lik_init = 2` in `../occbin_filter_options`: MATLAB's own movement under perturbations of 1e-13 of the parameters
is in the rows `variance_move`. The smoothed variables and shocks keep the plain tolerance.

The OccBin piecewise filter from the solution of the Riccati equation (`lik4` and `lik4s`, every point of part b): without
measurement errors that solution is `R Q R'`, singular, and the forecast error variances lose digits. MATLAB's movement is in
the rows `move` and `dlik_move`; the criterion keeps the plain tolerance wherever ten times the movement doesn't exceed it.
(First only `lik4s` was listed; with Dynare's solver the largest gap of `lik4` was 9.0e-10, and the cause is the same.)

## Files

`run_matlab.sh` runs `make_fixtures.m` (`PART`, `ONLY`, `OUT_DIR`: its header). The fixtures here were written on the Mac Pro:
`DYNARE_REF=/Applications/Dynare/7.2-x86_64 MATLAB=/Applications/MATLAB_R2025b.app/bin/matlab OUT_DIR=<folder> ./run_matlab.sh`
(about 10 minutes).

- `cases_likelihood.txt` (part a): Smets and Wouters (2007) without and with measurement errors (`l45_sw.inc`), a small model
  with a random walk declared first, second or last (`l45_unit.inc`), the trend model of `../likelihood_filters`; missing
  observations, correlated measurement errors, `kalman_algo = 2`, no univariate fallback (`nouni`: info 50), `presample = 4`.
- Part b (`make_fixtures.m`): NKM and NKM with a unit root (`../occbin_filter_options/nkm_rw.inc`), with a point that fails the
  Blanchard-Kahn conditions (`bk`). MATLAB's `lik4` and `lik5` values
  on NKM are in `../occbin_filter_options/fixtures_likelihood.csv` (made on the M4, whose mex file doesn't load, so its `lik4` is
  the fallback).
- `cases_smoother.txt` (part c): the smoothers; `smoother_redux`, `kalman_algo = 2`, missing observations.
- `fixtures_info.csv` (`part,case,quantity,text`) and `fixtures_values.csv` (ragged rows `part,case,object,values`): `objective`
  is `info(1), info(4), fval`; `dlik` the terms of the periods; `Pstar` one row per state, in MATLAB's order (`states`).

# `calib_smoother` after `estimation(lik_init = 4 or 5)`

`test_lik_init45_calib.jl`; the same tolerance. MATLAB keeps `options_.lik_init` after the estimation command, and `calib_smoother`
(`kalman/evaluate_smoother.m`, then `kalman/DsgeSmoother.m`, or with OccBin constraints `+occbin/DSGE_smoother.m` or
`+occbin/IVF_posterior.m`) uses it; so does `shock_decomposition`. What the runs show:

- It is the smoother of the estimation command: with the same sample and options the smoothed variables are equal to the last bit
  (rows `gap_with_estimation`, measured in the two linear cases `*_same`). With 5, 10 for *every* nonstationary variable: the bug of the likelihood
  (above) is not in the smoother. With 4 and no solution of the Riccati equation, `calib_smoother` stops (it has no fallback).
- `diffuse_filter` and `kalman_algo = 3` in `calib_smoother` turn 4 and 5 into 3, also for the next command (`*_ka3_twice`).
- `smoothed_state_uncertainty`, which is not an option of `calib_smoother`, holds from the estimation command. So do
  `filter_step_ahead`, `filter_covariance`, ... in MATLAB; in Dynare.jl these must be given again (as with `lik_init = 1`).
- With the inversion filter `calib_smoother` doesn't store the regimes: `oo_.occbin.smoother.regime_history` stays that of the
  estimation. The test compares its first periods (the filter runs forward) with Dynare.jl's, which are those of `calib_smoother`.
- Without an OccBin constraint, Dynare.jl raises an error for `kalman_algo = 4`, and for any other option than `datafile`,
  `first_obs`, `nobs` and `kalman_algo = 3` with the diffuse filter.

`run_matlab_calib.sh` (about 5 minutes) runs `make_fixtures_calib.m` on the runs of `cases_calib.txt` and writes
`fixtures_calib_info.csv` (`case,quantity,text`) and `fixtures_calib_values.csv` (ragged rows `case,object,values`). It runs unchanged on both
machines; on the Mac Pro, with a folder outside the checkout for the fixtures:
`DYNARE_REF=/Applications/Dynare/7.2-x86_64 MATLAB=/Applications/MATLAB_R2025b.app/bin/matlab OUT_DIR=<folder> ./run_matlab_calib.sh`
Both files must come from the same run; their headers name the machine and the MATLAB version. **The committed files are from the 2013 Mac Pro**
(MATLAB R2025b Update 7, stock Dynare 7.2 x86_64, 2026-12-25, the lead's run), where the mex file loads, as the other fixtures of this folder: all
475 checks pass against them with Julia 1.12 on the M4, the 11 cases of kind `mex` included. They were first written on the M4 Mac mini (MATLAB
R2026a, arm64), where those 11 cases hold MATLAB's error: 399 checks then, largest gap 1.4e-10 (shocks of `rw_pkf_4s`).

The first line after the header, `mex,loads`, says whether Dynare's `kalman_steady_state` loads there, and the test reads it:

- it doesn't (the macOS arm64 package): the cases `*_4*` of kind `mex` hold MATLAB's error, and the test only checks that Dynare.jl
  runs (finite smoothed variables and shocks);
- it does: they hold MATLAB's numbers, which are compared at the tolerance;
- on either machine the cases of kind `substitute` (`*_4s*`: `kalman_steady_state` replaced by the fixed point of the variance recursion, as
  above) and those with `lik_init = 5` or the inversion filter are compared.

`yzc_me_4_nosolution` has a unit root without shocks: Dynare.jl stops. If a MATLAB with the solver finds a solution there (rounding on the
unit circle, see above), the test marks it `@test_broken`.

The test also runs `calib_smoother` against the smoothers with `lik_init = 4` of `fixtures_values.csv` (Mac Pro, Dynare's own solver):
`yzc_me_4`, `nkm_pkf_4`, `rw_pkf_4`, `nkm_ivf_4`, `rw_ivf_4`. That comparison takes for granted that MATLAB's two smoothers are the same (measured
on the linear cases only).

Ill-conditioned: as above, the variances of the OccBin smoother with `lik_init = 5` on NKM with a unit root (every case `rw*_pkf_5*`), with
MATLAB's movement at each of them in the rows `variance_move`.
