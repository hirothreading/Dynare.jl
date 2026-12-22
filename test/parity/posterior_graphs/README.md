# Parity test: the graphs of the `estimation` command (posterior graphs)

Dynare.jl against MATLAB Dynare 7.2 for what the `estimation` command draws and the numbers behind
each curve: the prior densities (`plot_priors`), the posterior densities (`oo_.posterior_density`,
`oo_.prior_density`, the figures `PriorsAndPosteriors`), the graphs of the classical smoother at the
end of the estimation (`SmoothedShocks`, `SmoothedObservationErrors`, `HistoricalAndSmoothedVariables`),
trace plots and autocorrelations of the MCMC draws (`trace_plot`, `generate_trace_plots`,
`mh_autocorrelation_function`), and which graph files the options `nograph`, `nodisplay`,
`posterior_nograph`, `plot_priors` and `graph_format` leave. Test: `test_posterior_graphs.jl`.

## Task notes

MATLAB files ported (Dynare 7.2, `matlab/`), in `src/estimation/posterior_graphs.jl`:
`estimation/plot_priors.m`, `estimation/draw_prior_density.m`, `pltorg.m` (as `matlab_pltorg`: Dynare.jl's
own `pltorg` lays out fewer than 9 panels differently and is kept for its other callers),
`estimation/PlotPosteriorDistributions.m`, the density of `estimation/posterior_moments.m` (as
`estimation/GetPosteriorParametersStatistics.m` calls it: 512 points, rule-of-thumb bandwidth, gaussian
kernel), `kernel_density_estimate.m`, `mh_optimal_bandwidth.m`, `kalman/plot_classical_smoother_results.m`
(called by `kalman/save_display_classical_smoother_results.m`), `estimation/trace_plot.m`,
`estimation/generate_trace_plots.m`, `estimation/mh_autocorrelation_function.m`, `sample_autocovariance.m`,
`name2index.m`, `get_the_name.m`, `dyn_saveas.m` (the formats).

Pictures can't be compared with MATLAB's: the parity is on the arrays drawn and on the names of the files
written. Dynare.jl saves `<model>/graphs/<Name>_<k>.<ext>` where MATLAB saves
`<model>/graphs/<model>_<Name><k>.<format>` (as the other Dynare.jl graphs), and `TracePlot_<name>_blck_<chains>`,
`MH_Autocorrelation_<name>` as MATLAB; MATLAB's eps and fig are PNG files, pdf PDF files, none nothing.
The test maps MATLAB's names to Dynare.jl's and compares the sets of files.

## Cases (`make_fixtures.m`, through `run_matlab.sh`)

| Case | Model | What MATLAB records |
|---|---|---|
| `pg_sw` | `pg_sw.mod`: Smets and Wouters (2007) (`../sw2007/sw2007_common.inc`), mode of `../mode_file/sw_newrat_mode.mat` (`mode_compute = 0`), MCMC 2 × 500 draws (`mh_jscale = 0.3`), `nodiagnostic`, default graph options | `oo_.posterior_density`, `oo_.prior_density`, `oo_.posterior_mode` (the vertical line), the bandwidth of each density (`mh_optimal_bandwidth` on the sorted kept draws), `draw_prior_density` of each parameter, `pltorg(1:30)`; the seven kernels with the rule-of-thumb bandwidth and the plug-in bandwidth (gaussian, triweight, cosinus) on the draws of `stderr ea`; the series of the smoother graphs; six `trace_plot` calls (posterior density and parameters, one chain and two, a moving-average window of 50) and two `mh_autocorrelation_function` calls; the files written (by the estimation, by these calls, by `generate_trace_plots(1)` and `generate_trace_plots([1 2])`). The `metropolis` folder is copied to `metropolis_pg_sw/`. |
| variants | `pg_sw.mod` with `mh_replic=0, load_mh_file` (MATLAB's draws) and `nograph`, `nodisplay`, `posterior_nograph`, `plot_priors=0`, `graph_format=pdf`, `graph_format=(eps,pdf)`, `graph_format=none` | the files written; whether `oo_.prior_density` and `oo_.posterior_density` exist |
| `pg_priors` | `pg_priors.mod`: the SW2007 model (`../priors_shocks/ps_model.inc`) with the prior shapes SW2007 lacks: inverse gamma 2, inverse gammas with an infinite variance, Weibull (with and without a shift), uniform (by its bounds and by mean and standard deviation), normal truncated by `p3`, `p4` (and by `p3` alone), a gamma whose density exceeds 10 at the end of its grid (MATLAB's `NaN`), and the standard deviations of two measurement errors; `mode_compute = 0` at `pg_priors_mode.mat` (written by the script: the initial values of `estimated_params`, Hessian = identity), no MCMC | MATLAB's prior hyperparameters (`pshape`, `p3`, `p4`, `p6`, `p7`), `draw_prior_density` of each parameter, the smoother graphs with measurement errors, the files written |

Recording: `make_fixtures.m` writes copies of `kalman/plot_classical_smoother_results.m` (`yf`,
`dataset_info.rawdata`, `oo_.SmoothedShocks`, `oo_.SmoothedMeasurementErrors`, the measurement errors
plotted), `estimation/trace_plot.m` (the draws, the moving average and its half-window) and
`estimation/mh_autocorrelation_function.m` (the autocorrelations) into MATLAB's current folder; each
draws what the original draws. The other numbers come from `oo_` or from calls of Dynare's functions in
the script. None of the runs reaches the locally patched lines of the Dynare 7.2 install (no OccBin, no
`mh_recover`).

Files: `pg_sw.csv`/`.f64`, `pg_priors.csv`/`.f64` (rows `quantity,values...`; `names`, `plot_names`
in MATLAB's order of the parameters; `array,<name>,<offset>,<rows>,<columns>` an index of the float64
arrays of the `.f64` file, little endian, column-major), `files.csv` (`variant,file`),
`metropolis_pg_sw/`, `pg_priors_mode.mat`.

The Julia test runs `pg_sw.mod` with `load_mh_file, mh_replic = 0` on MATLAB's files, so that both
sides use the same draws; the trace plots and autocorrelations are called through the MATLAB
statements a `.mod` file can hold (`trace_plot(options_,M_,estim_params_,...)`,
`generate_trace_plots(...)`, `options_.trace_plot_ma = ...;`) and through the Julia functions.

## Tolerance

`|Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)` for every number (NaN where MATLAB has NaN); the sets of
files equal.

## Results

MATLAB R2026a (26.1.0.3276743, Update 3), Dynare 7.2 (arm64; MATLAB's Statistics Toolbox `gaminv`,
`betainv`, `norminv`, `wblinv`), Apple M4 Mac mini, 2026-12-22; `./run_matlab.sh` (7.5 minutes, measured while a
Julia test ran beside it: 12 MATLAB runs of Dynare, about 40 s each for SW2007, most of it saving eps figures). Julia 1.12, `--check-bounds=yes --threads=4`: 91 of 91 checks pass (27 s after
compilation), 2026-12-22.

- Prior grids (`draw_prior_density`, every shape) within 1.4e-13 on SW2007 and on `pg_priors`, MATLAB's
  hyperparameters `p3`, `p6`, `p7` recovered from Dynare.jl's priors; `pltorg(1:30)` equal.
- `oo_.posterior_density` within 2.7e-14, bandwidths within 1.7e-16, `oo_.prior_density` within 1.4e-13,
  the mode line equal; the seven kernels and the plug-in bandwidth within 2.9e-15 (one complex plug-in
  bandwidth: see below).
- Smoother graphs: `yf` within 5.5e-14, the data equal, smoothed shocks within 3.9e-13 (SW2007, after the
  MCMC at the posterior mean); with measurement errors (`pg_priors`, at the mode file's point) within
  1.9e-13, and the same measurement errors plotted.
- Trace plots (draws, moving averages over 401 and 101 draws, two chains) within 1.8e-15,
  autocorrelations within 3.0e-15.
- Files: the default run, the trace plots and autocorrelations, `generate_trace_plots(1)` and
  `generate_trace_plots([1 2])` (37 files each), the seven option variants and `pg_priors` write MATLAB's
  files (in Dynare.jl's names); `oo_.prior_density` exists in the same runs as MATLAB's. A `trace_plot`
  statement in a `.mod` file after an estimation with `nograph` writes its file, as MATLAB.

## Discrepancies between MATLAB's code and its manual (or common sense)

- The plug-in bandwidth of `mh_optimal_bandwidth.m` (`bandwidth = -1`) can be complex (DYNARE_BUGS.md
  #795): on the 500 kept draws of `stderr ea` with the triweight kernel MATLAB gets a complex bandwidth
  and goes on with a complex convolution, of which `kernel_density_estimate.m` keeps the real part.
  Dynare.jl raises an error. The estimation command never reaches it: the posterior densities of the
  parameters always use the rule-of-thumb bandwidth.
- `bandwidth = -2` fails in MATLAB (`n` undefined, #790); Dynare.jl raises an error too.
- `mh_autocorrelation_function` has no posterior-density type: without a name MATLAB stops with "Not
  enough input arguments", with one it draws nothing. Dynare.jl does the same.
- `oo_.prior_density` is set only when the posterior densities are plotted (not with `nograph`), as in
  MATLAB; `oo_.posterior_density` always after an MCMC.
- `posterior_nograph` governs only the graphs of `bayesian_irf` and of the posterior smoother and
  forecasts (PosteriorIRF.m, pm3.m), which Dynare.jl doesn't draw; it leaves every graph of this test,
  as in MATLAB.
