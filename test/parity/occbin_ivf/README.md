# Parity test: the OccBin inversion filter (IVF) likelihood

`occbin_setup(likelihood_inversion_filter)`: in each period, the shocks that make the OccBin
solution match the observed variables, and the likelihood from their density and the Jacobian of
the mapping (`src/occbin/ivf.jl`: `occbin_ivf_loglikelihood`). Used by `estimation`,
`mode_compute!`, `rwmh_compute!` and the MCMC when the model's last `occbin_setup` asks for it.

## Task notes

MATLAB files ported (Dynare 7.2): `matlab/+occbin/IVF_posterior.m` (the likelihood),
`IVF_core.m` (the period loop: initial state, shocks found from zero, error codes 303, 304, 306),
`match_function.m` (residuals of the observed variables and their Jacobian, the shock impact
matrix of the period's regime), `matlab/optimization/dynare_solve.m` with `solve_algo = 3`
(`options_.occbin.solver`: `maxit = 10`, `solve_tolf = 1e-5`; return at once if the residuals at
zero shocks are below `tolf`; random starting points if the residuals or the Jacobian aren't
finite, `solve_randomize_initial_guess`), `matlab/optimization/csolve.m` (Sims's solver, with
MATLAB's `rcond` from LAPACK's estimate). The OccBin solver is the one of `occbin_solver`
(`test/parity/occbin_solver`) with `options_.occbin.likelihood`'s settings (3 periods, 200 periods
checked ahead, 30 iterations), as for the PKF.

Not ported: two constraints, periods without any observation, measurement errors, a user
`IVF_shock_observable_mapping` (the default is the shocks with a nonzero variance, one per
observed variable), the IVF smoother (`presample`: since 2026-12-24, `../occbin_filter_options`). MATLAB's random starting points and csolve's
random search directions can't be reproduced (different random numbers). MATLAB stops with an
error if the OccBin solver fails at the shocks csolve returns (its `match_function` leaves an
output unset); Dynare.jl returns `-Inf` there.

## Fixtures

`make_fixtures.m` (through `run_matlab.sh`, about 1 minute) runs MATLAB's `occbin.IVF_posterior`
on the NKM model (`../occbin_nkm/nkm_ivf.mod`) at:

- four named points: the prior mean, the mode-file point, MATLAB's newrat end point with the PKF
  (`../occbin_nkm/fixtures_mode.csv`) and Dynare.jl's (`../occbin_nkm/points_to_evaluate.csv`);
- the 200 prior draws of `../occbin_nkm/pkf_branch_scan.csv`.

`fixtures.csv`: the parameters, the objective, the error code `info(1)`, and the log likelihood
(minus the objective minus the log prior). `trace.csv`: for the named points, per period, the
filtered shocks and the period's regime (binding now, number of regime segments, start of the
last one).

## Criteria and tolerances (set before comparing the traces and the draws)

The log likelihoods at the named points were compared first (they match within 5e-12); the
criteria below were then written before any other comparison.

| Check | Tolerance | Why |
|---|---|---|
| Log likelihood at the named points | abs 1e-6 | As the PKF (`../occbin_nkm`). |
| Filtered shocks, each period, named points | abs 1e-6 | Found by the same Newton steps from zero; the solver's tolerance on the residuals is 1e-5, but both sides take the same steps. |
| Regime in each period, named points | equal | |
| Prior draws: the error code | equal (0, or MATLAB's 303/304/306) | |
| Prior draws: the log likelihood where both succeed | abs 1e-6 | |

## Missing observations (added 2026-12-20)

`nkm_ivf_missing.mod` reads `nkm_data_missing_ivf.csv`: the NKM data with 7 entries blanked (`yg`
in periods 10–12, `inom` in 30, 31 and 45, `pi` in 50; as `../occbin_pkf_missing` without its
period 80, where all three are missing: MATLAB's IVF stops with an error on a period without
observations, as `dynare_solve` gets an empty vector, and Dynare.jl raises an error there too).
In each period, MATLAB solves only for the shocks mapped to the observed variables
(`IVF_core.m`: `exo_pos = err_index(inan)`) and `IVF_posterior.m` uses the per-period block of
the covariance and of the Jacobian. `IVF_MISSING=1 run_matlab.sh` writes `fixtures_missing.csv`
(prior mean, mode-file point, 200 prior draws). Criteria, set before the first comparison: log
likelihood abs 1e-6 at the named points and at the draws where both succeed; the same error
codes at the draws.

## Results

MATLAB Dynare 7.2 with MATLAB R2026a and Dynare.jl on Julia 1.12 (`--check-bounds=yes`, as
`Pkg.test()`), M4 Mac mini, 2026-12-20. 27 of 27 checks pass (about 25 seconds).

- Named points: log likelihoods within 5e-12 of MATLAB's; filtered shocks within 6e-13; the
  regime of every period equal (the ZLB binds in 28, 28, 27 and 27 periods).
- Prior draws: MATLAB fails at 9 of the 200 (all error 304: csolve doesn't find the shocks), and
  Dynare.jl fails at the same 9 with the same code; at the other 191, the log likelihoods are
  within 1.0e-8.
- `DSGELogPosteriorDensity` uses the IVF after `occbin_setup(likelihood_inversion_filter)`, and
  so does newrat's objective (MATLAB's objective value; no per-period contributions; error 304
  with penalty 1000 at a draw where the shocks aren't found).

- Missing observations (added 2026-12-20): at the named points and the draws, MATLAB and
  Dynare.jl fail at the same 9 draws (error 304) and the log likelihoods agree within 1.3e-8 at
  the other 191; a period without observations raises an error. With them, 33 of 33 checks pass.

Timing (one objective evaluation, `benchmark/RESULTS.md`): Julia 29–31 ms (after the solver
speed-ups), MATLAB 94 ms.
