# MATLAB experiments behind the complex-arithmetic fallback (2026-12-22)

Diagnostics, not fixtures: they established what MATLAB Dynare 7.2 does with complex values
(PORTING_STATUS.md, "Complex arithmetic"). `results.txt` holds their output (MATLAB R2026a,
Dynare 7.2, Apple M4); `fs_points.csv` is written by `exp_fs.m`.

Run in a temporary folder with copies of: these files, `../../perfect_foresight/variants/x01_extended_path_order0.mod`
(pfx.mod is it without the `extended_path` line), `../../steady_check/variants/a06_solve_algo6.mod`
(e3pre.mod is it without `steady` and `check`), `../../estimation_options2/fs2000_common.inc`,
`../../estimation_options2/fixtures_values.csv`, `../../fs2000_likelihood/fs2000_data.csv`,
`../../mode_file/fs2000_rho005_mode.mat`; then
`matlab -batch "addpath('<Dynare 7.2>/matlab'); run_all"` (and `exp_check`, `exp_fs9` separately).

- `exp_semantics.m`, `exp_semantics_sparse.m`: MATLAB's narrowing of zero imaginary parts.
- `exp_mex.m`: the MEX file `perfect_foresight_problem` on pf_rbc with h < 0 (A = 0 and A = 1).
- `exp_newton.m` (+ `e3wrap.m`): newton_solve.m (solve_algo 6) on example3ss from its initval.
- `exp_check.m`: `steady(solve_algo=6); check;` (case a06).
- `exp_fs.m`, `exp_fs9.m`: dsge_likelihood on fs2000 at the mst < 0 points of the mode_check grids;
  complex steady state and Jacobian at mst = -1.19 and -1.92; MATLAB's complex powers of negative numbers.
