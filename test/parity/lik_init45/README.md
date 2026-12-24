# Parity test: `lik_init = 4` and `lik_init = 5`

The initial variance of the state in `estimation`: 4, the solution of the Riccati equation of the Kalman filter; 5,
`Harvey_scale_factor` (10) on the unit roots and the unconditional variance of the stationary variables. Linear likelihood,
OccBin likelihoods (piecewise Kalman filter PKF, inversion filter IVF) and the smoothers after `estimation(mode_compute = 0)`.
Reference: stock MATLAB Dynare 7.2 (`../_common/use_stock_dynare72.m`), MATLAB R2026a, M4 Mac mini.
Tolerance: `|Julia - MATLAB| <= 1e-9 max(1, |MATLAB|)`.

## What the reference is for `lik_init = 4`: read this first

**Dynare's own Riccati solver never runs on this machine.** `kalman_steady_state` is a mex file, and the one of the macOS
arm64 package of Dynare 7.2 (and of 7.1) can't be loaded: it needs the symbol `sb02od_` of the SLICOT library, which no file
of the package provides (`nm -m` lists it as undefined, "dynamically looked up"; `dlopen`: "symbol not found in flat
namespace '_sb02od_'"). MATLAB then

- in the likelihood prints "I am not able to solve the Riccati equation, so I switch to lik_init=1!" in every evaluation and
  uses the unconditional variance (with `qz_criterium = 1 + 1e-6`: zero variance along the unit roots);
- in `DsgeSmoother.m`, which has no such fallback, stops with the error of the mex file: `estimation(lik_init = 4)` ends in an
  error after the mode search, OccBin with the piecewise smoother included.

So the fixtures hold two kinds of runs, and neither is Dynare's solver:

| Fixtures | `kalman_steady_state` | What the comparison shows |
|---|---|---|
| `lik4`, cases `mex` | the mex file (does not load) | the fallback of the likelihood; Dynare.jl runs with `set_riccati_solver!(context, false)` |
| `lik4s`, cases `substitute` | a `.m` file written by `make_fixtures.m`: the variance recursion iterated to its fixed point | Dynare.jl's solver against another method in MATLAB, and stock Dynare's filters and smoothers started from that variance |

**The solution of Dynare's mex file has not been compared with Dynare.jl's.** `make_fixtures.m` records whether the mex file
loads (`mex,mex,loads`); on a machine where it does (perhaps the x86_64 package: not checked), the same script writes its
results in the `lik4` rows, and the test then runs Dynare.jl's solver against them.

## Where the Riccati equation has no usable solution

With observed growth rates of stationary variables and no measurement errors, the pencil has eigenvalues on the unit circle
(Smets and Wouters (2007): 8 within 2e-8 of it, from `dy`, `dc`, `dinve`, `dw`), and with an unobserved unit root too. Rounding
puts them inside or outside at random. Dynare.jl counts eigenvalues within 1e-6 of the circle as on it and switches to
`lik_init = 1`, always; what the mex file does there is not known. With measurement errors (`sw_me`) there is a solution.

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

Where a unit root gets no variance (`lik4` without a solver, `lik5` where the bug bites) and there are no measurement errors, the
forecast error variance of period 1 is singular: the multivariate filter gives up (info 50 with `nouni`, and the check of the
starting values stops the `estimation` command) and the univariate filter skips the observation, unless rounding makes its
variance slightly negative: then the result is NaN (info 45). `make_fixtures.m` runs every such evaluation four more times
with the parameters moved by 1e-13 (`nan_noise`: runs whose code changes, smallest and largest value). Where MATLAB's base run
is NaN and a perturbed run is not, the test accepts a value (`measured_noise_nan_check` of `../measured_noise.jl`; no point of
this run). Two points are `@test_broken` (`L45_KNOWN_NAN` in the test):

- `u_yzc`, `lik4`, prior mean: a discrepancy. MATLAB returns NaN, also in its 4 perturbed runs; Dynare.jl returns the value that
  MATLAB gives with `lik5`, where the variance is an exact zero.
- `tr2`, `lik4`, `draw_2`: not determined. MATLAB returns a value, and NaN in 2 of its 4 perturbed runs; Dynare.jl NaN. MATLAB flips in
  2 of 4 runs at `tr2` prior mean and `gamma_half` too, where Dynare.jl agrees on the M4: another machine can disagree there.

## Ill-conditioned points

The variances of the OccBin smoother with `lik_init = 5` on NKM with a unit root (cases `rw*_pkf_5*`: initial variance 10 for `ylev`
and `zrw`, states with standard deviations near 0.005) are compared with the measured-noise criterion of
`../measured_noise.jl`, as `lik_init = 2` in `../occbin_filter_options`: MATLAB's own movement under perturbations of 1e-13 of the parameters
is in the rows `variance_move`. The smoothed variables and shocks keep the plain tolerance.

The OccBin piecewise filter from the solution of the Riccati equation (`lik4s`, every point of part b): without measurement errors
that solution is `R Q R'`, singular, and the forecast error variances lose digits. MATLAB's movement is in the rows `move` and
`dlik_move`; the criterion keeps the plain tolerance wherever ten times the movement doesn't exceed it.

## Files

`run_matlab.sh` runs `make_fixtures.m` (`PART`, `ONLY`, `OUT_DIR`: its header).

- `cases_likelihood.txt` (part a): Smets and Wouters (2007) without and with measurement errors (`l45_sw.inc`), a small model
  with a random walk declared first, second or last (`l45_unit.inc`), the trend model of `../likelihood_filters`; missing
  observations, correlated measurement errors, `kalman_algo = 2`, no univariate fallback (`nouni`: info 50), `presample = 4`.
- Part b (`make_fixtures.m`): NKM and NKM with a unit root (`../occbin_filter_options/nkm_rw.inc`), with a point that fails the
  Blanchard-Kahn conditions (`bk`). MATLAB's `lik4` and `lik5` values
  on NKM are in `../occbin_filter_options/fixtures_likelihood.csv` (made with the same mex file, so its `lik4` is the fallback).
- `cases_smoother.txt` (part c): the smoothers; `smoother_redux`, `kalman_algo = 2`, missing observations.
- `fixtures_info.csv` (`part,case,quantity,text`) and `fixtures_values.csv` (ragged rows `part,case,object,values`): `objective`
  is `info(1), info(4), fval`; `dlik` the terms of the periods; `Pstar` one row per state, in MATLAB's order (`states`).
