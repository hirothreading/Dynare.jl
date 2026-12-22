# Parity test: the MCMC convergence diagnostics of the `estimation` command

Dynare.jl against MATLAB Dynare 7.2 for what `dynare_estimation_1.m` computes after an MCMC unless
`nodiagnostic` (`oo_ = mcmc_diagnostics(options_, estim_params_, M_, oo_)`): the inefficiency
factors, Geweke's and Raftery and Lewis's diagnostics, and the Brooks and Gelman diagnostics behind
the `_udiag<k>` and `_mdiag` figures. Test: `test_mcmc_diagnostics.jl`.

## Task notes

MATLAB files ported (Dynare 7.2, `matlab/`; `src/estimation/mcmc_diagnostics.jl`):
`convergence_diagnostics/mcmc_diagnostics.m`, `mcmc_diagnostics_core.m`, `mcmc_ifac.m`,
`geweke_moments.m`, `geweke_chi2_test.m`, `raftery_lewis.m`, and the call and its conditions in
`estimation/dynare_estimation_1.m` (lines 475-479). The draws each diagnostic uses come from
`CutSample.m` and `GetAllPosteriorDraws.m` (inefficiency factors: the kept draws) and from the
`metropolis` files (Geweke, Brooks and Gelman: all draws of each chain; Raftery and Lewis: the last
file of each chain).

Options: `nodiagnostic`, `taper_steps`, `geweke_interval`, `raftery_lewis_diagnostics`,
`raftery_lewis_qrs`, `brooks_gelman_plotrows`, `graph_format` (the figures of the diagnostics),
`nograph` (draws them all the same, as MATLAB), `nodisplay`, `mh_drop`, `mh_nblocks`.

Model: Smets and Wouters (2007), `../sw2007/sw2007_common.inc` (default set-up), at the mode and
inverse Hessian of `../mode_file/sw_newrat_mode.mat` (`mode_compute = 0`), MATLAB's default options
(`riccati_tol = 1e-6`), MATLAB's serial sampler. Machine: Mac mini M4 (MACA64), MATLAB R2026a,
Dynare 7.2 (`/Applications/Dynare/7.2-arm64`). The runs reach none of the three locally patched
lines of the install (no OccBin, no `mh_recover`).

## Randomness

None: the diagnostics are deterministic functions of the stored draws. The MATLAB run keeps its
`metropolis` files (`metropolis_<case>/`: the history file and the draw files of each chain), and
Dynare.jl computes the diagnostics from the same draws: through its functions (the draws read with
`read_matlab_mh_files`), and through the `estimation` command with `load_mh_file, mh_replic = 0`,
which loads MATLAB's draws.

The Brooks and Gelman arrays (`UDIAG`, `MDIAG`, the iterations `xx`) are only drawn by MATLAB:
`make_fixtures.m` writes a copy of `convergence_diagnostics/mcmc_diagnostics.m` into MATLAB's current
folder, which MATLAB then uses, with one `setappdata` after the last change of each array.

## Cases

The MCMC of each case is run once by `dynare(<case>, 'noclearall', 'nograph')`; the variants call
`CutSample.m` and `mcmc_diagnostics.m` again on the same draws with other options.

| Fixture | Draws | Options | Compared |
|---|---|---|---|
| `sw_diag` | 2 chains × 2100 | `raftery_lewis_diagnostics`, MATLAB's defaults | all diagnostics; through the estimation command too |
| `sw_diag_drop0` | same draws | `mh_drop = 0`, `taper_steps = [2 5 10 20 50]`, `geweke_interval = [0.1 0.7]`, `raftery_lewis_qrs = [0.1 0.02 0.8]` | all diagnostics |
| `sw_diag_invalid` | same draws | `mh_drop = 0.3`, invalid `geweke_interval = [0.6 0.2]` and `raftery_lewis_qrs = [0.005 0.025 0.95]` (MATLAB's defaults replace them) | all diagnostics |
| `sw_diag1` | 1 chain × 2100, in 3 files of at most 800 draws (`MaxNumberOfBytes`) | `raftery_lewis_diagnostics` | inefficiency factors, Geweke, Raftery and Lewis on the last file (DYNARE_BUGS.md #65) |
| `sw_diag1_b` | same draws | `mh_drop = 0.2`, `taper_steps = [3 6]`, `geweke_interval = [0.25 0.45]`, `raftery_lewis_qrs = [0.05 0.01 0.9]` | same |
| `sw_short` | 2 chains × 300 | MATLAB's defaults | inefficiency factors only (2000 draws or fewer: MATLAB's warning, nothing else); through the estimation command too |
| `sw_short_tiny` | same draws | `mh_drop = 0.99` (3 kept draws) | inefficiency factors of `-Inf` (DYNARE_BUGS.md #72) |
| `kernel_ifac.csv` | first `n` draws of a chain of `sw_short` | `mcmc_ifac(x(1:n), Nc)` for 13 values of `n`, several `Nc` | 88 values |
| `kernel_raftery_lewis.csv` | chain 1 of `sw_short`; a 0/1 series | `raftery_lewis` for three `qrs` | 109 cases |

Smoke tests through the estimation command: the figures `<model>/graphs/sw_diag_udiag1` to `12` and
`sw_diag_mdiag` (MATLAB's names; MATLAB's default `eps` saved as `png`); with `nograph` the same
figures (MATLAB draws them whatever `nograph`, DYNARE_BUGS.md #1000: the fixture lists the 13 `.eps`
files MATLAB wrote under `nograph`) and `graph_format = (pdf, eps)` adds the `pdf` files; with
`nodiagnostic` no diagnostics and no figures.

## Fixture files

`<tag>.csv`: two `#` lines (what, Dynare and MATLAB versions, machine, date), then rows
`quantity,values...` (options given to `mcmc_diagnostics.m`, before its replacement of invalid
values; `MAX_nruns`, files per chain, `KeepedDraws`; whether each diagnostic exists), `names` (MATLAB's
get_the_name.m), `graph_files` (the diagnostics figures in `<case>/graphs` after the dynare run),
`which,<function>,<path>` (MATLAB's `quantile`, `chi2cdf`, `norminv`: MATLAB's own, Statistics
Toolbox), and an index `array,<name>,<offset>,<rows>,<columns>` of the arrays of `<tag>.f64`
(float64, little endian, column-major): `ifac` (nblck × npar), `geweke_<b>` (npar × columns: mean,
std, nse_iid, rne_iid, nse and rne per taper step, pooled mean, pooled NSE and p-value with no taper
then each taper step), `raftery_lewis_<b>` (npar × M_burn, N_prec, k_thin, k_ind, I_stat, N_total),
`xx`, `udiag` (iterations × 6 npar: the 6 columns of parameter 1, then 2, ...), `mdiag`.

Regenerate with `run_matlab.sh` (about 2 minutes; `DG_ONLY=sw_diag` for one case).

## Tolerance and results (2026-12-22)

`|Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)` for every number (NaN and infinities equal where
MATLAB's are). Largest gaps (Julia 1.12, 4 threads, `--check-bounds=yes`): inefficiency factors
4.6e-13, Geweke 8.8e-11 (in `rne_iid`, whose variance `mean(x^2) - mean^2` cancels), Raftery and Lewis exact (integers, and `I_stat`), Brooks and Gelman 7.0e-15
(univariate) and 4.3e-13 (multivariate), `mcmc_ifac` kernel 3.7e-15 (88 cases), `raftery_lewis`
kernel exact (109 cases). No quantity needs the measured-noise rule.

`kernel_raftery_lewis.csv` (`DG_ONLY=kernel`, after `sw_short`): `raftery_lewis.m` on chain 1 of
`metropolis_sw_short` (300 draws, every parameter) for `qrs = [0.025 0.005 0.95]`, `[0.1 0.02 0.9]`,
`[0.5 0.05 0.95]`, and on a series of 16 values 0/1. `raftery_lewis([1;0;0;1], 0.5, 0.1, 0.95)` never
returns in MATLAB R2026a (checked 2026-12-22: still running after 3 minutes, stopped; the thinned
chain reaches one draw and the independence test of one draw is `+Inf`; DYNARE_BUGS.md #840 reports
the Octave variant of the same loop): Dynare.jl raises an error there, which the test checks.

A parameter that never moves: MATLAB's `geweke_moments.m` then returns rounding noise, complex where
the variance comes out negative (checked on `0.1*ones(2100,1)`); Dynare.jl returns NaN there, and
the test checks that the diagnostics run to the end. Figure pages with a remainder
(`brooks_gelman_plotrows` 7 and 10 on 36 parameters) are smoke-tested through
`plot_mcmc_diagnostics`.
