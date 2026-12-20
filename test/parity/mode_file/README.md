# Parity test: the `mode_file` option of `estimation`

`estimation(mode_file = FILENAME, ...)` reads a posterior mode saved earlier. With
`mode_compute = 0` the mode and the Hessian at the mode come from the file: the posterior
standard deviations, the Laplace approximation and the MCMC's proposal covariance are computed
from them. With a mode search, the values in the file are its starting point. Dynare.jl reads
both kinds of file:

- MATLAB Dynare's `<model>/Output/<model>_mode.mat` (`xparam1`, `hh`, `parameter_names`), through
  MAT.jl;
- a Dynare.jl saved context, `<model>/output/<model>.jls`, which `dynare` writes at the end of
  each run (its posterior mode and covariance).

Name resolution: a relative name is looked for in the `.mod` file's folder, then the current
folder. `.mat` and `.jls` select the format; without an extension, `<name>.mat`, then
`<name>.jls`, then `<name>/output/<name>.jls` (the folder of a model Dynare.jl has run).

## Task notes

MATLAB files ported (Dynare 7.2, `matlab/`): `utilities/estimation/check_mode_file.m` (matching
the file's parameters to the estimated ones by name, in any order, with the fallback for older
files whose standard deviations have no `stderr ` prefix; extra parameters in the file;
missing ones, allowed only with a mode search); the lines of `estimation/dynare_estimation_1.m`
that, with `mode_compute = 0`, invert `hh` and compute the Laplace approximation (already ported
for newrat, `../hessian`). Code: `src/estimation/mode_file.jl`, called by `estimation!`. A mode
file without `hh` with `mode_compute = 0` raises an error. Where `hh` has a nonpositive diagonal
entry, MATLAB's rescaled inverse takes square roots of negative numbers and goes on with complex
numbers; Dynare.jl inverts `hh` directly (as after newrat): the Laplace approximation is `NaN`
and the MCMC needs `mcmc_jumping_covariance = prior_variance` or `identity_matrix` (checked, not a
parity check).

## Fixtures

`make_fixtures.m` (through `run_matlab.sh`, about 1 minute) estimates fs2000_rho005
(`../fs2000_likelihood`) with newrat and copies its mode file here as `fs2000_rho005_mode.mat`.
From it, it writes variants: `fs2000_reversed_mode.mat` (reverse order),
`fs2000_old_names_mode.mat` (`e_a` instead of `stderr e_a`), `fs2000_extra_mode.mat` (an extra
parameter with nonzero Hessian terms linking it to the others, so restricting `hh` and restricting
its inverse differ) and `fs2000_partial_mode.mat` (four parameters and the extra one). It then runs
`estimation(mode_compute = 0, mode_file = ...)` on the first four and records the mode,
`oo_.posterior.optimization.Variance` and the Laplace approximation (`fixtures.csv`), and records
the starting point of a mode search from the partial file (`dynare_estimation_init.m`). All runs
use `riccati_tol = -1` (the full Kalman filter in every period, as Dynare.jl).

## Criteria and tolerances (set before the first comparison)

| Check | Tolerance | Why |
|---|---|---|
| Mode, from each of the four files | exact | Copied from the file. |
| Covariance (inverse of `hh`) | `abs(ΔV_ij) <= 1e-10 sqrt(V_ii V_jj)` | Same formula on the same matrix; rounding only. |
| Laplace approximation | abs 1e-6 | The log likelihood tolerance of `../fs2000_likelihood`. |
| Starting point of the mode search, partial file | exact for the values in the file; abs 1e-12 for the others (initial values or prior means) | The prior-mean tolerance of `../fs2000_likelihood`. |
| `mode_compute = 0` with the partial file | an error, as MATLAB | |
| Dynare.jl saved context as mode file | mode and covariance exactly those of the run that saved it; Laplace abs 1e-10 | The same numbers, in MATLAB's order and back. |
| MCMC from a MATLAB mode file (100 draws, 2 chains) | runs from the file's mode | Not a parity check. |

Also checked: MATLAB's default `mh_replic` (20000), `mh_nblck` (2) and `mh_jscale`
(`2.38/sqrt(npar)`).

## Results (2026-12-20, M4 Mac mini, Julia 1.12, `--check-bounds=yes`)

40 tests pass. For all four MATLAB files: covariance gap 1.9e-16, Laplace gap 1.4e-12.
