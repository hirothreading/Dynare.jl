# Parity test: the OccBin smoother's own plots

Dynare.jl against MATLAB Dynare 7.2 for the figures that the OccBin smoother draws at its end
(matlab/+occbin/DSGE_smoother.m, lines 577-682, with `options_.occbin.smoother.plot`, default true): the
figures "OccBin smoothed shocks", after `calib_smoother` and `estimation` on Dynare 7.2's `NKM.mod`
(`../occbin_nkm/NKM_common.inc`, unchanged). Test: `test_occbin_smoother_plots.jl`.

## What MATLAB draws (established by these runs)

- One figure kind only: "OccBin smoothed shocks", nine panels a figure on a 3 × 3 grid, one panel for each
  shock whose OccBin smoothed values reach 1e-8 in absolute value somewhere (declaration order). A panel holds
  the linear smoother's shock (solid, the first colour of MATLAB's default colour order, width 2), the OccBin
  smoother's (red, dashed, width 2) and a black dashed zero line from 0 to `nobs` (width 0.5); x limits
  `[0, nobs]`, y limits automatic, title the shock's name. Two text boxes under the panels: "Linear" (blue)
  and "Piecewise" (red). File `<model>/graphs/<model>_smoothedshocks_occbin<k>`.
- No regime figure and no figure of smoothed variables: `+occbin/plot_regimes.m` is called by no Dynare 7.2
  code; DSGE_smoother.m draws only the shocks. Nothing is drawn during the iterations: the figures come after
  them, once.
- When: the smoother stored its results (`(~is_changed || is_periodic || (smoother_debug && iter > 1))` and
  `error_flag == 0`), called with the dataset (`nargin == 12`): from `calib_smoother` (evaluate_smoother.m),
  the estimation's classical smoother (dynare_estimation_1.m with `mode_compute = 0` and no mode file;
  save_display_classical_smoother_results.m after a mode search or a mode file, or after an MCMC without the
  `smoother` option: at the posterior mean) and the shock decompositions (`../shock_decomposition_graphs`).
  Not after an MCMC with `smoother` (prior_posterior_statistics_core.m sets `plot = false`), not with
  `smoother_inversion_filter` (IVF_posterior.m draws nothing), not after error 322 (`osp_cs_err322`).
- `nograph` does not stop them (DSGE_smoother.m doesn't test it; pydynare DYNARE_BUGS.md #71 confirmed:
  `osp_cs_ng`, `osp_est_mf`); `nodisplay` and `graph_format` apply (`osp_cs_pdf`: set by an earlier
  `stoch_simul`, they persist; `osp_est_pdf`: the estimation's `graph_format = (pdf, eps)`, `nodisplay`).
  `options_.occbin.smoother.plot = false;` (a MATLAB line in the `.mod` file) turns them off
  (`osp_cs_noplot`); `occbin_setup(smoother_plot)` does not exist for MATLAB 7.2 (setup.m ignores it).
- `smoother_debug` also saves `Occbin_smoother_debug_regime_history.mat` in the current folder (not a graph;
  Dynare.jl doesn't: `@test_broken`). With `TeX` and eps, MATLAB writes a LaTeX loader
  `<model>/latex/<model>_OccBin_smoother_plots.tex` (not run here; Dynare.jl's estimation rejects `TeX`).
- When the realtime pass fails, MATLAB leaves the waitbar windows "OccBin: Piecewise Kalman Filter." open
  (`osp_cs_err322`, `osp_cs_warn320`, `osp_cs_warn322`: `openfig` rows); they are not graphs and are saved
  nowhere.

## Cases (`make_fixtures.m`, through `run_matlab.sh`)

| Case | What |
|---|---|
| `osp_cs` | `stoch_simul(irf=0)` then `calib_smoother`: prior densities, smoother graphs and the OccBin figure |
| `osp_cs_ng` | the same after `stoch_simul(nograph)`: the OccBin figure only |
| `osp_cs_pdf` | after `stoch_simul(nograph, nodisplay, graph_format=pdf)`: the OccBin figure in PDF, not shown |
| `osp_cs_ivf` | `occbin_setup(smoother_inversion_filter)`: no OccBin figure |
| `osp_cs_debug` | `occbin_setup(smoother_debug)`: the figure, and MATLAB's debug `.mat` file |
| `osp_cs_noplot` | `options_.occbin.smoother.plot = false;`: no figure |
| `osp_cs_err322`, `osp_cs_warn320`, `osp_cs_warn322` | calib_smoother at draws 13, 63, 241 of `../occbin_nkm/smoother_branch_scan.csv`: error 322 (no figure), warning 320 (converged to other regimes, 7 iterations), warning 322 (the realtime fallback) |
| `osp_est_mf` | `estimation(mode_file, mode_compute=0, mh_replic=0, smoother, nograph)` |
| `osp_est_pdf` | the same with `nodisplay, graph_format=(pdf,eps)` and without `nograph` |
| `osp_est0` | `estimation(mode_compute=0, smoother)` without a mode file (dynare_estimation_1.m line 202) |
| `osp_mcmc` | an MCMC (40 draws) with `smoother`: no OccBin figure (files only) |
| `osp_mcmc_nosm` | the same without `smoother`: the classical smoother at the posterior mean draws it (files only) |

`osp_run_cases.m` (shared with `../shock_decomposition_graphs`) writes a copy of `dyn_saveas.m` into MATLAB's
current folder that, before saving, records the figure (`osp_record_figure.m`: name, Visible, formats, text
boxes, the subplot grid and title of each axes, every line with its XData, YData, style, colour, width, the
axis limits). It calls `use_stock_dynare72()` first (the stock files of the install; the text is in each
fixture header). Output format: the header of `osp_run_cases.m`. `files.csv`: every file in `<model>/graphs`,
`latex`, `Output` and the debug file, per case.

## How the test compares

Each `.mod` file is run in Dynare.jl; `Dynare.occbin_smoother_plot_results(context)` holds the figures of each
smoother run (`OccbinSmootherPlotResults`: `GraphFigure`s, text boxes, files, `nodisplay`, `graph_format`).
Figure names, file names (MATLAB's, kept by Dynare.jl as for `occbin_graph`), grids, panel positions, titles,
colours, line styles and widths, text boxes (string, colour) are compared exactly; every drawn number and the x
limits within the tolerance; MATLAB's y limits are automatic (Dynare.jl sets none); `nodisplay` against the
figure's Visible property; the set of graph files against `files.csv` (eps and fig as PNG; the other graphs in
Dynare.jl's names, as `../posterior_graphs2`); the OccBin smoother's `error_flag` and `warning_flag`. The MCMC
cases compare the number of OccBin figures and the files only (Dynare.jl's draws are its own).

## Tolerance

`|Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)` for every number drawn and the x limits; structure exact.

## Results

MATLAB R2026a, Dynare 7.2 (arm64), Apple M4 Mac mini, 2026-12-23 (stock files of the install). Julia 1.12,
`--check-bounds=yes --threads=4`: 468 checks pass, 1 broken (the debug `.mat` file). Largest gaps: 6.0e-13
(calib_smoother), 4.6e-13 (estimation), 1.2e-12 (warning 320), 5.4e-10 (warning 322, the realtime fallback:
the OccBin smoothed `epsg` of period 63, 0.249, an absolute gap; `../occbin_nkm/test_occbin_smoother.jl` finds
3.4e-10 in the smoothed shocks at the same point, draw 241). That point is the closest to the tolerance: at risk
on another machine or Julia version.

Not compared: a model with more than nine shocks above the threshold (the paging into several figures and the
"Linear" box of a full figure only with the linear smoother) and a shock below 1e-8 (skipped): NKM has three
shocks, all nonzero. The line colour is R2026a's default (another MATLAB release may differ). The TeX loader file.
