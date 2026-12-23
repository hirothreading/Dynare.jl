# Parity test: the graphs the shock decompositions draw through the smoother

Dynare.jl against MATLAB Dynare 7.2 for what `shock_decomposition`, `realtime_shock_decomposition` and
`initial_condition_decomposition` draw through matlab/kalman/evaluate_smoother.m (which goes through
estimation/dynare_estimation_init.m and plot_classical_smoother_results.m, and with OccBin through
+occbin/DSGE_smoother.m). Test: `test_shock_decomposition_graphs.jl`.

## What MATLAB draws (established by these runs)

- **No prior density and no smoother graph.** The three commands set `options_.nograph = true` and
  `options_.plot_priors = 0` on their copy of `options_` before calling evaluate_smoother.m
  (shock_decomposition.m lines 113-114, realtime_shock_decomposition.m 109-110,
  initial_condition_decomposition.m 99-100), with or without `estimated_params`, at `prior_mean`,
  `calibration` or after an estimation (`sdg_sw_*`: the only graph files besides the decompositions' own
  charts are those of the estimation command before it). The setting doesn't persist (local copy).
- **With OccBin, the "OccBin smoothed shocks" figures** of DSGE_smoother.m (`../occbin_smoother_plots`), which
  ignore `nograph`: one set at each smoother run, so `realtime_shock_decomposition` draws one per vintage (119
  for 120 observations: its presample is `max(1, options_.presample - 1)`, whatever the command's `presample`,
  which only lowers it), each saved over the same file `<model>_smoothedshocks_occbin1`; the file left is the
  last vintage's. `nodisplay` and `graph_format` are MATLAB's `options_` ones (as earlier commands left them),
  not the decomposition's own `nodisplay` (`plot_shock_decomp.nodisplay`): `sdg_nkm_icd(nodisplay)` shows them.
- The decompositions' own charts (plot_shock_decomposition.m, graph_decomp.m) are written too
  (`<model>_shock_decomposition_<var>_<parameter set>`, `<model>_initval_decomposition_<var>_SCREEN_<set>`):
  not compared here (see the `plot_shock_decomposition` row of PORTING_STATUS.md).

## Cases (`make_fixtures.m`, through `run_matlab.sh`; format: `../occbin_smoother_plots/osp_run_cases.m`)

| Case | What |
|---|---|
| `sdg_sw_sd` | Smets and Wouters (2007), `shock_decomposition(parameter_set=prior_mean, nobs=60) y c` (priors in the model, no `nograph`) |
| `sdg_sw_sd_calib` | `stoch_simul(irf=0)` then `shock_decomposition(parameter_set=calibration, nograph)` |
| `sdg_sw_sd_est` | `estimation(mode_file=usmodel_mode, mode_compute=0, smoother, nodisplay)` then `shock_decomposition` |
| `sdg_sw_rt` | `realtime_shock_decomposition(parameter_set=prior_mean, nobs=40, presample=37, nograph)` |
| `sdg_sw_icd` | the estimation of `sdg_sw_sd_est`, then `initial_condition_decomposition(nodisplay)` (no `parameter_set` option in 7.2) |
| `sdg_nkm_sd` | NKM with OccBin: `shock_decomposition(parameter_set=calibration, nobs=120, nograph)` |
| `sdg_nkm_rt` | NKM: `realtime_shock_decomposition(parameter_set=calibration, nobs=120, presample=117, nograph)`: 119 smoother runs |
| `sdg_nkm_icd` | NKM: `estimation(mode_file, mode_compute=0, smoother, nograph)` then `initial_condition_decomposition(nodisplay)` |

## How the test compares

Each `.mod` file is run in Dynare.jl. Every OccBin figure, in order, value by value as in
`../occbin_smoother_plots` (`Dynare.occbin_smoother_plot_results`: one entry per smoother run), with its
`nodisplay` and formats; the graph files other than the decompositions' charts against `files.csv` (eps as PNG,
Dynare.jl's names); and that MATLAB saved no prior or smoother figure beyond those of a preceding estimation.

## Tolerance

`|Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)` for every number drawn and the x limits; structure exact.

## Results

MATLAB R2026a, Dynare 7.2 (arm64), Apple M4 Mac mini, 2026-12-23 (stock files of the install; `sdg_nkm_rt`
takes 523 s in MATLAB: 119 smoother runs and 119 eps saves; not broken down). Julia 1.12, `--check-bounds=yes --threads=4`:
5164 checks pass. Largest gaps: 6.0e-13 (`sdg_nkm_sd`, `sdg_nkm_rt`), 4.0e-13 (`sdg_nkm_icd`).
