# Local patches of the Dynare 7.2 install: stock target, fixes in Dynare.jl

Since 2026-12-22 the Dynare 7.2 installs of the Mac mini and the Mac Pro carry three local patches
made by the user for another project, each with the stock file beside it as `<name>.orig-72`
(PORTING_STATUS.md, "Local patches in the Dynare 7.2 installs"). The user's decision of
2026-12-22: "Initially, we can make stock 7.2 the target. But we should implement the fixes." So
the parity reference stays stock Dynare 7.2, and Dynare.jl implements the three fixes, each
compared with MATLAB with the patch.

| Patched file | Stock 7.2 | With the patch | Dynare.jl |
|---|---|---|---|
| `matlab/+occbin/solver.m` | returns resol's info vector, e.g. `[24 NaN]`; `if info` in `+occbin/kalman_update_engine.m` then raises "NaN values cannot be converted to logicals" | returns its first element | error codes are integers; a failed update ends in an infinite likelihood (no fix needed; tested) |
| `matlab/estimation/dsge_likelihood.m` | with the OccBin likelihood, a value with `abs(likelihood) > 1e7` is returned with `info = 0` | rejected: `fval = Inf`, `info(1) = 50`, `info(4) = 0.1`, `exit_flag = 0` | rejected (the default); `options_.occbin.likelihood.trap = false;` or `set_occbin_likelihood_trap!(context, false)` gives stock 7.2 |
| `matlab/estimation/posterior_sampler_core.m` | `mh_recover` fails (i) when the interrupted run was a `load_mh_file` continuation, (ii) for chains that completed the interrupted run after the first incomplete chain | both work | Dynare.jl's own files: both work (tested in `../mcmc_options/test_mcmc_options.jl`) |

## Running stock 7.2 on a patched install: `../_common/use_stock_dynare72.m`

Called at the top of a fixture script (run in a temporary folder, as every `run_matlab.sh` does),
`use_stock_dynare72()` copies the `.orig-72` copies under their real names into the current folder
(`+occbin/solver.m` into `./+occbin/`), which precedes every folder of the path, also after
dynare's own `addpath` calls; it puts the install's folders on the path (`dynare_config`, as
dynare does), clears the loaded functions, and checks with `which` that MATLAB will call the
copies. It returns the text for the fixture header, `stock files (...)` or `install not patched`,
and errors if it can't guarantee the stock code (a file marked `LOCAL PATCH` without a stock
copy, a copy that doesn't shadow it, a current folder inside the install). It never writes under
the install. `use_stock_dynare72('off')` removes the copies (the install as it is).

Evidence (`stock_switch_check.txt`, written by `make_fixtures.m`, which runs stock, then patched,
then stock again in one MATLAB session): the files in memory are the copies of the temporary
folder with the stock setting and the installed files without; at the three points below,
`fval` is 6.2e7, 6.7e7 and 1.1e8 with `info = 0` (stock), `Inf` with `info(1) = 50`,
`info(4) = 0.1` (patched), and the stock values again bit for bit; `occbin.solver` with
`gbar = NaN` returns `[24 NaN]` and `if out.error_flag` raises "NaN values cannot be converted to
logicals" (stock), `24` and no error (patched); the short MCMC of `nkm_pkf_mh.mod` ran
`posterior_sampler_core.m` from the temporary folder (stock) and from the install (patched).

## Files

| File | What it is |
|---|---|
| `make_fixtures.m` | Writes `fixtures_trap.csv`, `fixtures_solver_flag.csv`, `stock_switch_check.txt` (about 3 minutes). |
| `scan_stock.m` | Looked for points of NKM where stock 7.2 gives a finite objective above 1e7 with `info = 0` after a failed regime search, or raises an error: uniform draws in a wide box inside the prior support, 8 minutes. Found none (177 draws: 129 with `info = 0`, all small; 24 with info 4, 24 with 320): `scan_stock.txt`, `scan_stock.csv` (header only). Kept as the record of the search. |
| `nkm_pkf_mh.mod` | NKM with the PKF and a 10-draw MCMC from the 7.2 test's mode file, to see which `posterior_sampler_core.m` runs. |
| `trace_stock_points.m` | Writes `stock_trace.csv`: stock MATLAB's per-period PKF trace (likelihood contribution, regime, `a0`, `a1`, `P1`, as `../occbin_nkm/make_pkf_trace.m`) at the four points of `fixtures_trap.csv`, with the stock files; the objective through the traced copy of `missing_observations_kalman_filter.m` equals `stock_fval` bit for bit (asserted). Seconds. |
| `diagnose_stock_points.jl` | Not a test: prints the per-period comparison of Dynare.jl with `stock_trace.csv`, cond(F_t) of MATLAB's trace, and Dynare.jl's own move under the perturbations of `trap_noise.csv` (the numbers of the account below). Run from `test/`: `julia --project=.. parity/local_fixes/diagnose_stock_points.jl` (about 2 minutes). |
| `make_trap_noise.m` | Writes `trap_noise.csv`: stock MATLAB's own move of the objective at the four points (the measured-noise protocol of `../measured_noise.jl` and `../occbin_nkm/make_pkf_noise.m`: 4 runs, every parameter times `1 + 1e-13 s`, the signs of that script's seed and construction; the base run equals `stock_fval` bit for bit, asserted), with the stock files. Seconds. |
| `run_matlab.sh` | Runs a script on copies in a temporary folder (NKM files from `../occbin_nkm`). |
| `test_local_fixes.jl` | The Julia test (fixes 1 and 2). |
| `.gitignore` | Keeps the hand-written `.m` scripts tracked (`test/.gitignore` ignores `*.m`). |

## Fixtures and tests

Machine: Apple M4 Mac mini, MATLAB R2026a (26.1.0.3276743, Update 3), Dynare 7.2 arm64 with the
local patches of 2026-12-22; 2026-12-22 (`stock_trace.csv`, stock files) and 2026-12-23 (`trap_noise.csv`, stock files). Model: `../occbin_nkm/nkm_pkf.mod` (Dynare 7.2's
`NKM.mod` with the PKF).

- `fixtures_trap.csv`: `dsge_likelihood` at the mode-file point of `../occbin_nkm` and at that
  point with `sigz`, `sigs` or `sigi` times 0.001 (inside the prior bounds), `stock_*` with the
  stock files, `patched_*` with the local patch of dsge_likelihood.m. These three points have
  genuinely tiny shock standard deviations (the linear filter is as large there): the patch, and
  Dynare.jl's fix, reject them too. No point where a failed regime search gives such a value was
  found (`scan_stock.m`). Julia: with the fix (default) `newrat_objective` gives
  `(Inf, 50, 0.1)` (so newrat, csminwel and `mode_check` see MATLAB's penalty and NaN), the log
  posterior of the MCMC and of the Hessian `-Inf`, and `initial_estimation_checks` MATLAB's error:
  all equal to MATLAB with the patch. With the switch off, code 0 and a finite value above 1e7, as
  stock MATLAB, but the value itself is not within `1e-9 max(1, |MATLAB|)` of stock MATLAB's at
  these three points: |Julia - MATLAB| = 4.9e5 (8e-3 relative) at `sigz_x0.001`, 0.63 (9.4e-9) at
  `sigs_x0.001`, 795 (7.0e-6) at `sigi_x0.001`. Settled (2026-12-23) as ill-conditioned points where
  stock MATLAB's own value moves: they are compared with the measured-noise criterion
  (`|Julia - MATLAB| <= 10 move + 1e-9 max(1, |MATLAB|)`, `../measured_noise.jl`), and pass it.
  At the mode-file point both sides give the same value, within the tolerance of MATLAB.

  Where the two computations part (`stock_trace.csv` against Dynare.jl's `trace = true`; the numbers
  below are printed by `diagnose_stock_points.jl`): the regimes are the same in all 120 periods at the
  three points. `P1` agrees within 2e-13 at `sigs_x0.001` and `sigi_x0.001` over the sample (6.9e-9
  at `sigz_x0.001`, under the binding regime, with `|P1|` up to 2.5e-2). The filtered state `a0`
  leaves rounding first (1e-11 to 1e-10 at period 2, then 1e-9 to 1e-7 at period 3) and the
  likelihood contributions follow it: the first period outside `1e-9 max(1, |MATLAB|)` is period 4
  at `sigz_x0.001` and `sigs_x0.001`, period 2 at `sigi_x0.001`; over the sample the `a0` gap reaches
  2.4e-2 (`sigz`), 2.7e-7 (`sigs`), 1.0e-5 (`sigi`). With one shock standard deviation 1000 times
  smaller, the forecast-error variance `F_t` (here `P1[1:3, 1:3, t]`, no measurement error) is ill
  conditioned: cond(F_t) of MATLAB's trace reaches 4.8e8 at `sigz_x0.001` (median 5.7e7), 3.8e5
  at `sigs_x0.001`, 2.3e7 at `sigi_x0.001` (median 5.2e6), against at most 290 at the mode-file
  point; the update `a + P Z' F^-1 v` amplifies the last-bit differences of each side's arithmetic
  (BLAS, LAPACK), and the contributions reach 4e6 to 9e6 a period, so the total moves by much more
  than 1e-9 relative. MATLAB's own move (`trap_noise.csv`, M4, MATLAB R2026a, stock files):
  1.08e6 at `sigz_x0.001` (bound 1.08e7, 0.17 relative: the check asserts little there), 0.90 at
  `sigs_x0.001` (bound 9.1), 737 at `sigi_x0.001` (bound 7.4e3); 7.6e-9 at the mode-file point
  (not listed). Dynare.jl's own objective under the same perturbations (`diagnose_stock_points.jl`)
  moves by 1.2e6, 0.59 and 825 at the three points, and by 7.6e-9 at the mode-file point with the
  same four changes as MATLAB's to three digits: both sides scatter by the same amount, and the
  gap (4.9e5, 0.63, 795) is within that scatter. At `sigz_x0.001` the regime history itself is not
  stable: in Dynare.jl's perturbed runs 12, 0, 3 and 3 of the 120 periods differ from MATLAB's
  regimes, so the test compares the regimes period by period with `stock_trace.csv` at the other
  three points only.

- `fixtures_solver_flag.csv`: `occbin.solver` with `gbar = NaN` (the steady state fails in
  resol: info 24, info(2) NaN), stock and patched. No NKM parameter point makes stock 7.2 raise
  the error inside the PKF: `dsge_likelihood` solves the model (`occbin.dynare_resolve`) with the
  same parameters and the same starting steady state as `occbin.solver`'s `resol` in the PKF
  update, and NKM's steady state (`steady_state_model`) never sets its error flag and is
  idempotent in the parameters it updates (`inombar`, `chi`), so a failure happens before the
  filter, not in it. The 200 prior draws of `../occbin_nkm/pkf_branch_scan.csv` and the 177 wide
  draws of `scan_stock.m` ran on stock 7.2 without it. Julia: the update engine
  (`occbin_kalman_update_engine_core`) with updates failing with that code returns the code and
  an infinite likelihood after its fallbacks, without an exception (Dynare.jl's PKF builds the
  regime solution once per parameter vector, so it can't fail in the middle of the filter).
- Tolerance: `|Julia - MATLAB| <= 1e-9 max(1, |MATLAB|)`; codes and penalties equal. The stock
  objective at `sigz_x0.001`, `sigs_x0.001` and `sigi_x0.001` (listed as ill conditioned, MATLAB's
  move measured by `make_trap_noise.m`): `|Julia - MATLAB| <= 10 move + 1e-9 max(1, |MATLAB|)`.
  Regimes of every period equal to `stock_trace.csv` at the mode-file point, `sigs_x0.001` and
  `sigi_x0.001`.

Fix 3 (`mh_recover`): MATLAB runs were never interrupted for the parity tests (see
`../mcmc_options/README.md`); a MATLAB-side check would need an instrumented copy of
`posterior_sampler_core.m` to simulate a crash, not done. The Julia-side property is the test:
the recovered run's draws equal the uninterrupted run's, for (i) a 300 + 1200 `load_mh_file`
continuation interrupted in chain 2 after its file was saved (and a 900 + 600 one before), and
(ii) 3 chains with chain 2 (or chain 1, before or after its first save) interrupted while the
later chains had completed (the crash state is built from a complete run: the history file of
the run's start and the chain file as saved before the crash).
