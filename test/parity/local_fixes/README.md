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
| `run_matlab.sh` | Runs a script on copies in a temporary folder (NKM files from `../occbin_nkm`). |
| `test_local_fixes.jl` | The Julia test (fixes 1 and 2). |
| `.gitignore` | Keeps the hand-written `.m` scripts tracked (`test/.gitignore` ignores `*.m`). |

## Fixtures and tests

Machine: Apple M4 Mac mini, MATLAB R2026a (26.1.0.3276743, Update 3), Dynare 7.2 arm64 with the
local patches of 2026-12-22; 2026-12-22. Model: `../occbin_nkm/nkm_pkf.mod` (Dynare 7.2's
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
  these three points (`@test_broken`, open): |Julia - MATLAB| = 4.9e5 (8e-3 relative) at
  `sigz_x0.001`, 0.63 (9.4e-9) at `sigs_x0.001`, 795 (7.0e-6) at `sigi_x0.001`; not investigated
  (regime history or conditioning at tiny shock variances; MATLAB's own movement there not
  measured). At the mode-file point both sides give the same value, within the tolerance of MATLAB.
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
- Tolerance: `|Julia - MATLAB| <= 1e-9 max(1, |MATLAB|)`; codes and penalties equal.

Fix 3 (`mh_recover`): MATLAB runs were never interrupted for the parity tests (see
`../mcmc_options/README.md`); a MATLAB-side check would need an instrumented copy of
`posterior_sampler_core.m` to simulate a crash, not done. The Julia-side property is the test:
the recovered run's draws equal the uninterrupted run's, for (i) a 300 + 1200 `load_mh_file`
continuation interrupted in chain 2 after its file was saved (and a 900 + 600 one before), and
(ii) 3 chains with chain 2 (or chain 1, before or after its first save) interrupted while the
later chains had completed (the crash state is built from a complete run: the history file of
the run's start and the chain file as saved before the crash).
