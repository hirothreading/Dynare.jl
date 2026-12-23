# Parity test: posterior IRF, posterior smoother, forecast and calib_smoother graphs

Dynare.jl against MATLAB Dynare 7.2 for the graphs that `../posterior_graphs` leaves out: the posterior IRFs
of `estimation(bayesian_irf)` (PosteriorIRF.m), the smoothed, updated and filtered variables, shocks,
constant, trend and forecasts after an MCMC (pm3.m as prior_posterior_statistics.m calls it), the forecasts
of the `forecast` command and of the `forecast` option of `estimation` without MCMC (+forecasts/graph.m), and
the smoother graphs of `calib_smoother` (evaluate_smoother.m calls plot_classical_smoother_results.m). Test:
`test_posterior_graphs2.jl`.

## Task notes

MATLAB files ported (Dynare 7.2, `matlab/`), in `src/estimation/posterior_graphs2.jl`:
`estimation/PosteriorIRF.m` (graph part), `estimation/PosteriorIRF_core2.m`, `estimation/pm3.m` (which
quantities are drawn, early returns), `estimation/pm3_core.m`, `estimation/prior_posterior_statistics.m` (the
pm3 calls: titles, names, variable lists), `estimation/prior_posterior_statistics_core.m` (the smoothed constant
and trend, added to `src/estimation/posterior_smoother.jl`), `+forecasts/graph.m`, `+forecasts/run.m`,
`kalman/evaluate_smoother.m`, `dyn_figure.m`, `dyn_saveas.m`.

Each graph is described by a `Dynare.GraphFigure` (figure name, subplot grid, panels with their position, title,
lines and areas and the limits MATLAB sets), stored in `context.workspaces` and then drawn with Plots.jl:
`posterior_irf_graph_results`, `posterior_smoother_graph_results`, `forecast_graph_results`; calib_smoother's
in `smoother_graph_results` as the estimation command's smoother graphs.

## What MATLAB records (`make_fixtures.m`, through `run_matlab.sh`)

`make_fixtures.m` writes a copy of `dyn_saveas.m` into MATLAB's current folder that, before saving a figure,
records it with `pg2_record_figure.m`: the file name, the figure's name, and for each axes in creation order
the subplot grid (its Position compared with the positions MATLAB's own `subplot` gives for the grids 1×1,
2×1, 3×1, 2×2, 3×2, 3×3, 3×4), the title, the limits and whether they are automatic, and every line and area
(type, line style, colour, width, BaseValue, XData, YData). Copies of `get_posterior_subsample.m` and
`prior_posterior_statistics_core.m` record MATLAB's random numbers (the uniforms of each sub-draw, the parameter
draws, the shocks of each PointForecast path), as `../mcmc_options/make_fixtures_sw2007.m` does. Each copy does
what the original does.

| Case | Model | What |
|---|---|---|
| `pg2_sw` | `pg2_sw.mod`: Smets and Wouters (2007) (`../sw2007/sw2007_common.inc`) at the mode of `../mode_file/sw_newrat_mode.mat`, MCMC 2 × 60 draws (`mh_jscale = 0.3`), `sub_draws = 25`, `mh_conf_sig = 0.8`, `bayesian_irf, irf = 6, smoother, filtered_vars, forecast = 4`, ten variables (`dy robs pinfobs y c pinf r yf w lab`: two figures a shock, `yf` with zero responses to some shocks) | every figure; the random numbers; the `metropolis` folder, copied to `metropolis_pg2_sw/` |
| `pg2_irf` | `pg2_sw.mod` with `mh_replic = 0, load_mh_file`, `sub_draws = 8` (too few draws for HPD intervals at `mh_conf_sig = 0.9`: no band), `irf = 5, relative_irf, irf_shocks = (ea, em), irf_plot_threshold = 0.5` | the IRF figures, the random numbers |
| `pg2_v_*` | `pg2_sw.mod` with `mh_replic = 0, load_mh_file, sub_draws = 10` and `nograph`, `posterior_nograph`, `posterior_graph`, `nodisplay`, `graph_format = pdf`; `pg2_v_ss_nograph`: without a graph option, after `stoch_simul(nograph)` | the files written (none after `stoch_simul(nograph)`: MATLAB's `options_.nograph` persists) |
| `pg2_cs`, `pg2_cs_ng` | `calib_smoother` on SW2007 at its calibration, 60 observations; `pg2_cs_ng` after `stoch_simul(nograph)` | the smoother figures; no file after `nograph` (MATLAB's `options_.nograph` persists) |
| `pg2_fc`, `pg2_fc_ng` | the `forecast` command on SW2007 (13 variables: two 3×4 figures); `pg2_fc_ng` after `stoch_simul(nograph)` | the forecast figures; no file |
| `pg2_fc_me` | the `forecast` command with measurement errors (fs2000 as `../forecast/fs_fc_me.mod`), `conf_sig = 0.8`, `graph_format = (eps, pdf)` | the forecast figures with and without the measurement errors |
| `pg2_est_fc` | `estimation(forecast = 4, smoother)` without MCMC on SW2007 at the mode file's point | the forecast figure, the files (with the classical smoother's) |

Files: `<case>.csv` / `<case>.f64` (format in the header of `make_fixtures.m`), `files.csv` (the graph files of
each run in `<model>/graphs` and `<model>/Output`), `metropolis_pg2_sw/`. None of the runs reaches the locally
patched lines of the Dynare 7.2 install (no OccBin: no OccBin PKF likelihood, no OccBin solver failure; no
`mh_recover`).

## How the test compares

The posterior figures on MATLAB's own numbers: the context of `pg2_sw.mod` with MATLAB's chains loaded
(`load_mh_file, mh_replic = 0`), MATLAB's sub-draws replayed from its uniforms, its PointForecast shocks; then
`posterior_irf`, `posterior_smoother` and the figure builders `posterior_irf_figures`,
`posterior_smoother_figures`. The forecast and calib_smoother figures through the `.mod` files (deterministic).
The graph files through the `.mod` files (Dynare.jl's own random sub-draws: the files do not depend on them).

Dynare.jl's file names: everything in `<model>/graphs`; MATLAB's `<model>_` prefix dropped, `Name<k>` → `Name_<k>`
for the numbered figures (`forcst<k>` → `forcst_<k>`, `forcst_ME<k>` → `forcst_ME_<k>`); MATLAB's posterior IRFs
are in `<model>/Output/<model>_Bayesian_IRF_<shock>_<k>`, Dynare.jl's in `<model>/graphs/Bayesian_IRF_<shock>_<k>`;
pm3's `<model>_<name3>_<last variable of the figure>` → `<name3>_<last variable>`. eps and fig are PNG files.

## Tolerance

`|Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)` for every number drawn and every limit MATLAB sets (NaN where MATLAB
has NaN); figure names, file names, grids, panel positions, titles, object types, colours, line styles and widths
equal; automatic limits (MATLAB's tick algorithm) are not compared; the sets of files equal.

## Results

MATLAB R2026a, Dynare 7.2 (arm64), Apple M4 Mac mini, 2026-12-23; `./run_matlab.sh` (14 runs of Dynare, 263 s of
Dynare runs in all, most of it saving eps figures; each run's time is in the header of its `.csv`). Julia 1.12,
`--check-bounds=yes --threads=4`: 2913 of 2913 checks pass (29 s after compilation).

- Posterior IRFs: `pg2_sw` (10 figures, bands at `mh_conf_sig = 0.8`: 132 areas) within 7.4e-14, `pg2_irf`
  (`relative_irf`, `irf_shocks`, `irf_plot_threshold = 0.5`, no band at 8 draws: no area; 3 figures) within 3.4e-13,
  the tight y limits included. The threshold of `pg2_irf` leaves out only the zero responses (`yf` to `em`): a
  threshold that cuts a non-zero response is not compared.
- pm3's figures after the MCMC (14 figures: smoothed variables, shocks, constant, trend, updated and filtered variables,
  mean and point forecasts) within 2.0e-11.
- Files: the default run, `nograph`, `posterior_nograph`, `posterior_graph`, `nodisplay`, `graph_format = pdf` write
  MATLAB's files (in Dynare.jl's names); after `stoch_simul(nograph)` none, as MATLAB.
- `calib_smoother`: the prior densities within 1.4e-13, the smoother graphs within 3.8e-11, the files equal; after
  `stoch_simul(nograph)` none, as MATLAB.
- Forecasts: `pg2_fc` within 2.8e-14, `pg2_fc_me` (with and without the measurement errors) 4.6e-16, `pg2_est_fc`
  7.2e-13; files equal; after `stoch_simul(nograph)` none, as MATLAB.

Not compared with MATLAB: the OccBin regime figures and the measurement-error figures after an MCMC (no fixture model),
a threshold of 0 (the shocks outside `irf_shocks` drawn as zeros), a forecast horizon of 1.

## Discrepancies between MATLAB's code and its manual (or common sense)

- The posterior IRF figures go to `<model>/Output`, every other figure to `<model>/graphs`.
- pm3's files are named after the last variable of each figure (`Trend_lab` holds the observed variables only, `lab`
  has no panel), and its figure names change after the first ("Smoothed variables 1", "SmoothedVariables 2").
- MATLAB's `options_.nograph`, `nodisplay`, `graph_format` and `plot_priors` persist from one command to the next
  (`pg2_cs_ng`, `pg2_fc_ng`); `calib_smoother` has no graph option of its own and draws the prior densities.
