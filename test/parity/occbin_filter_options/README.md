# Parity test: OccBin estimation with `kalman_algo`, `lik_init`, `diffuse_filter` and `presample`

The options of the Kalman filter in `estimation` with an occasionally binding constraint, for the piecewise Kalman
filter (PKF), the inversion filter (IVF) and the smoothers that follow. Reference: stock MATLAB Dynare 7.2
(`../_common/use_stock_dynare72.m`), MATLAB R2026a, M4 Mac mini.

## Task notes

MATLAB files read: `estimation/dynare_estimation_init.m` (lines 151-158: `diffuse_filter`, `kalman_algo` 3 and 4 imply
`lik_init = 3`), `estimation/initial_estimation_checks.m`, `estimation/dsge_likelihood.m` (stock text; section 3, the
initial condition), `kalman/likelihood/kalman_filter_d.m`, `missing_observations_kalman_filter_d.m`,
`univariate_kalman_filter_d.m`, `missing_observations_kalman_filter.m` (the OccBin branch), `+occbin/kalman_update_engine.m`,
`kalman_update_algo_1.m`, `kalman_update_algo_3.m`, `IVF_posterior.m`, `DSGE_smoother.m`, `kalman/DsgeSmoother.m`,
`missing_DiffuseKalmanSmootherH3_Z.m`, `stochastic_solver/select_qz_criterium_value.m`.
Ported in `src/occbin/diffuse.jl` (initial states, diffuse periods), `pkf.jl`, `ivf.jl` and `smoother.jl`.

What MATLAB does ("same" = the same number bit for bit, measured in MATLAB: rows `same_as_default` and
`difference_with_*` of the fixtures):

| Option | PKF likelihood | IVF likelihood | PKF smoother | IVF smoother |
|---|---|---|---|---|
| `kalman_algo = 1` | same as the default | same | same | same |
| `kalman_algo = 3`, `lik_init = 3`, `diffuse_filter` (the same thing) | stationary model: the default up to rounding (1e-12); unit roots: diffuse periods | same | stationary model: within 2e-13 of the default; unit roots: diffuse smoother | same |
| `lik_init = 2` | initial variance 10 I in period 0 | same | initial variance 10 I | same |
| `lik_init = 4`, `5` | run; same as the default on NKM | same | run | same |
| `presample = p` | every period filtered, the first p left out of the sum and of DLIK | idem | same | same |

- `lik_init` other than 1 also sets `qz_criterium = 1 + 1e-6` instead of `1 - 1e-6`: another penalty where the
  Blanchard-Kahn conditions fail (NKM, `phipi = 0.5`: 1.0900781 instead of 1.0900739), and models with unit roots can
  be estimated, also with the IVF (error 3 with `lik_init = 1`).
- Errors: `lik_init = 2` with `diffuse_filter` or `kalman_algo = 3` ("contradictory settings"); `lik_init = 3` with
  `kalman_algo = 1` ("The model requires Diffuse filter ...") with the PKF only: the IVF runs, as `IVF_posterior.m`
  doesn't read the option; `kalman_algo` 2 and 4 with the PKF ("OccBin is incompatible with the selected univariate
  Kalman filter").
- With `d > 0` diffuse periods MATLAB ignores the constraint in periods 1 to `d + 1`: they are filtered with the
  reference regime, and the piecewise update starts in period `d + 2`.

NKM is stationary, and so are the models of `../../models/dynare_master_occbin/` that Dynare 7.2 runs and the
installed `rbc_occbin.mod`. `nkm_rw.inc` is NKM with a unit root: a random walk `zrw` and a fourth observed variable
`ylev = zrw + y/steady_state(y) - 1`.

## Fixtures

`run_matlab.sh` (about 20 minutes) runs `make_fixtures.m`; `PART=a`, `b` or `c` runs one part
(MATLAB R2026a may crash at exit, status 137, after `make_fixtures: done`: see CLAUDE.md section 6).

- `occopt_rw_*.csv`: NKM's data and a level `ylev` (`full`: all observed, one diffuse period, univariate diffuse
  filter as `Finf` is singular; `late`: `ylev` unobserved in periods 1 and 2; `start`: only `ylev` observed in period 1, so
  that the multivariate diffuse filter runs, and other missing observations; `gap`: nothing observed in periods 2 and 20).
- Part a, `cases_commands.txt`, `fixtures_commands.csv`: 18 `estimation` commands × PKF and IVF, how each ends.
- Part b, `fixtures_likelihood.csv`: `info(1)`, `info(4)` and the objective of `dsge_likelihood` and
  `occbin.IVF_posterior` for 12 settings on NKM (complete data; 4 of them with missing observations) and 7 on NKM with a
  unit root (3 data files; 2 settings with measurement errors, 3 with `gap`), at the prior mean, the mode-file point,
  MATLAB's mode of `../occbin_nkm`, prior draws of `../occbin_nkm/pkf_branch_scan.csv` (2, 5, 13, 16, 24, 46, 51: the constraint
  binds; 13, 24, 46 and 51 fail with the PKF, 24 and 46 with the IVF) and a point where the Blanchard-Kahn
  conditions fail; `move`: MATLAB's own movement when all parameters are perturbed by 1e-13 (the criterion of
  `../measured_noise.jl`). `fixtures_dlik.csv`: the terms of each period (`DLIK`, PKF) at the three named points.
- Part c, `cases_smoother.txt`, `fixtures_smoother*.csv`: the smoother of the `estimation` command at the mode-file
  point, 75 observations (the constraint binds in 41 to 68): smoothed, updated, 1 and 4 steps ahead
  variables, shocks, variances, regimes and flags of 21 runs.

## Criteria

`|Julia - MATLAB| <= 1e-9 max(1, |MATLAB|)`, equal codes, regimes and flags. The points of the piecewise Kalman filter with `lik_init = 2`
(`ofo_ill_conditioned`) use the measured-noise criterion: an initial variance of 10 for states whose standard
deviations are near 0.005 costs up to 10 digits in the forecast error variances of the first periods.
Every such point is listed, the objective and the terms of the periods; MATLAB's own objective moves there by 2e-6 to 1e-2
(rows `move`, measured at every point), and the criterion keeps the plain rule wherever ten times the measured movement
doesn't exceed it. (At first only the points that missed the plain tolerance on the Apple M4 were listed; on the 2013 Mac
Pro two other points with that setting missed it under Julia 1.13 and seven checks under Julia 1.10, with gaps of 2.5e-9
to 4.1e-9 where MATLAB's own movement is 1.6e-9 to 3.6e-9 relative.) The smoothed variances of three runs
(`OFO_ILL_CONDITIONED_VARIANCES`, rows `variance_move`) are compared the same way.

## Results (M4 Mac mini, 2026-12-24)

Codes, penalties, regimes and flags are all equal but for the known difference below. Largest gap of the points not listed: 4.5e-10
(objectives); 3.7e-10 (smoother with `lik_init = 2`), 6.1e-13 (every other smoother run). Listed points: gap at most
0.66 of the bound.

## Known differences (`@test_broken`)

- `rw`, `lik_init = 1`, the Blanchard-Kahn point (3 data files × 2 filters): MATLAB's code is 5 (rank condition),
  Dynare.jl's objective returns 50, with the same penalty (0.1).

`lik_init` 4 and 5 raise an error in Dynare.jl (part a tests it).

