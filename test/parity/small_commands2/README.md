# Small commands, second set: `rplot`, `dynatype`, `dynasave`, `save_params_and_steady_state`, `load_params_and_steady_state`, the native MATLAB commands

MATLAB Dynare 7.2 reference fixtures (stock files; MATLAB R2026a, Dynare 7.2 arm64, Apple M4 Mac mini, 2026-12-28;
`./run_matlab.sh`; MATLAB may crash at exit with status 137 after the last line: judge by the output). Test:
`test_small_commands2.jl`. Tolerance 1e-9 relative; names and the text written by `dynatype` exact.

| Files | What |
|---|---|
| `make_fixtures.m`, `capture_dyn_saveas.m` | The MATLAB script. It runs every `.mod` and copies the files they write to `matlab_*`; `capture_dyn_saveas.m` is put in the run folder as `dyn_saveas.m` to record what `rplot`'s figures hold. |
| `matlab_*.txt`, `matlab_*.mat` | Files written by `dynatype`, `dynasave`, `save_params_and_steady_state`. |
| `fixtures_rplot.csv`, `fixtures_small2_info.csv` | Series, limits and colours of the figures of `rplot`; file names, titles, line styles; MATLAB's errors; `dynare_version`. Also the `Sigma_e` and `oo_.var` of `acc.mod`. |
| `fixtures_format.txt` | `%15.8g` and `%.16g` of special numbers. |
| `julia_sv_steady.txt`, `julia_sw_saved.txt` | Files written by Dynare.jl (`make_julia_files.jl`), which MATLAB reads with `load_params_and_steady_state`; the test checks that Dynare.jl still writes them. |

Models: a small RBC model (`rbc.inc`: perfect foresight, `stoch_simul` from `histval` with zero shock variances, and
`extended_path`, so that the paths are deterministic), a model with auxiliary variables and `varexo_det` (`sv.inc`), a
model with `endval` (`ev.inc`), Smets and Wouters (2007) (`../sw2007/sw2007_common.inc`).

MATLAB behaviour that the fixtures show:
- `rplot` writes its figure whatever `nograph`.
- `stoch_simul(periods = 30)` with the default `drop = 100` simulates nothing in MATLAB (`dynatype` then stops with an
  index error; pydynare's `DYNARE_BUGS.md` #762 reports this as a fault of `dynatype` after `stoch_simul`, but it needs
  `periods <= drop`). Dynare.jl keeps the simulation (`PORTING_STATUS.md`).
- `dsample` with `maximum_lag + last > periods` (e.g. `dsample 100 150` after `stoch_simul(periods = 150)` in a model
  with a lag) makes `rplot` stop.
- Loading a file: the preprocessor reads it and ignores the names it doesn't know, the auxiliary variables among them;
  the driver then completes the auxiliary variables.
