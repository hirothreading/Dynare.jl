# Parity test: the `estimation` command from start to end with OccBin and the options of the filter

What `estimation` does with `presample`, `lik_init = 2` and `diffuse_filter` with an occasionally binding constraint: the mode
search (newrat), the Hessian and the Laplace approximation after it, the MCMC, and the smoother. The objective at fixed
points and the smoothers alone are in `../occbin_filter_options`. Reference: stock MATLAB Dynare 7.2
(`../_common/use_stock_dynare72.m`), MATLAB R2026a, M4 Mac mini.

MATLAB files read: `estimation/dynare_estimation_1.m`, `optimization/dynare_minimize_objective.m` (case 5), `newrat.m`,
`mr_hessian.m`, `penalty_objective_function.m`, `hessian.m`, `estimation/dsge_likelihood.m` (stock text),
`+occbin/IVF_posterior.m`, `estimation/posterior_sampler_iteration.m`, `utilities/estimation/set_mcmc_jumping_covariance.m`,
`save_display_classical_smoother_results.m`. No Dynare.jl source was changed for this test.

## Cases (120 observations)

| Case | Model | Filter | Option | Steps |
|---|---|---|---|---|
| `pkf_presample4` | NKM | piecewise Kalman filter (PKF) | `presample = 4` | search, Hessian, MCMC, smoother after both |
| `pkf_lik2` | NKM | PKF | `lik_init = 2` | the same |
| `ivf_presample4` | NKM | inversion filter (likelihood and smoother) | `presample = 4` | search, Hessian, smoother |
| `rw_diffuse` | NKM with a unit root (`../occbin_filter_options/nkm_rw.inc`, `occopt_rw_full.csv`) | PKF | `diffuse_filter` | search, Hessian, smoother |

The search is `mode_compute = 5, optim = ('MaxIter', 2)` from the prior mean. The MCMC starts from MATLAB's mode of
`../occbin_nkm` (`mode_file`), with `mcmc_jumping_covariance = prior_variance`, `mh_jscale = 0.05`, 2 chains of 300 draws; the
command then runs the smoother at the posterior mean.

## Fixtures

`run_matlab.sh` runs `make_fixtures.m` (`CASE=<name>` runs one case). Per case `<case>.csv` (options as the objective received
them, scalars, regimes, index of the arrays), `<case>.f64` (the arrays) and `<case>_mode.mat`, the mode file that MATLAB
wrote. Copies of `penalty_objective_function.m`, `rand_multivariate_normal.m` and `posterior_sampler_iteration.m` in the
temporary folder record every evaluation of newrat (with the vector `DLIK`), every random number and every proposal.
The script checks that MATLAB repeats its recorded values bit for bit where it evaluates them again.

The Hessian at the end of a search of two iterations is not positive definite, so MATLAB's Laplace approximation is `NaN`
there. The Hessian is therefore compared at other points too, among them prior draws 28 and 74 of
`../occbin_nkm/pkf_branch_scan.csv`, chosen by a scan of the first 100 draws with Dynare.jl because their Hessian is positive
definite with `presample = 4` (the scan chose the points; the numbers there are MATLAB's).

## Criteria (set before the first comparison)

| Check | Criterion |
|---|---|
| Objective, penalty and terms of the periods (`DLIK`) at every point that MATLAB's search visited; log posterior at every proposal; smoothed and updated variables, shocks | `abs(Julia - MATLAB) <= 1e-9 max(1, abs(MATLAB))` |
| Error codes, regimes, flags, number of evaluations, iterations, exit flag, number of uniforms, accepted proposals | equal |
| Replay of the search (Dynare.jl's newrat gets MATLAB's values and `DLIK`): the points it asks for, the end point; draws of the replayed chains | 1e-10 relative (`../newrat`, `../mcmc`) |
| Hessian and newrat's outer product of gradients | 1e-6 of `sqrt(abs(H_ii H_jj))` (`../hessian`) |
| Laplace approximation | 1e-4 (`../hessian`) |
| Dynare.jl's own search | reported, not tested: the paths part on this objective (`../newrat/README.md`) |

## Ill-conditioned points (`../measured_noise.jl`)

Listed by what makes them ill conditioned, whole families, with MATLAB's movement (4 runs with every parameter moved by 1e-13
relative) measured at every one of them; the criterion keeps the rule of the table wherever ten times the movement doesn't
exceed it.

- **Everything with `lik_init = 2`** (`../occbin_filter_options/README.md`): each evaluation of the search and its terms, each
  proposal of the MCMC, the Hessians, the Laplace approximation, the smoothers.
- **The points of the searches, in every case.** The objective of the piecewise filter jumps, and newrat's finite differences and line searches close in on a jump. In
  `pkf_presample4` evaluations 312 to 317 lie on one, up to the last digits: the term of period 45 changes by 0.63 when the
  parameters move by 1e-15. The cause (traced in Dynare.jl at evaluations 312 and 316; same code in
  `+occbin/kalman_update_engine.m`, line 495): the update of period 45 is made from the reference regime and from the regime
  found before. On one side of the jump both give the same regime; on the other the first gives a constraint that binds one
  period longer, and the two likelihoods are combined, `-2 log(sum(exp(-l/2)))`, which adds `log(1 + exp(-0.257/2)) = 0.63`. The
  regimes that the filter keeps are the same on both sides. Line searches
  also go far out (in `rw_diffuse` evaluations 154 and 155: standard deviations of the shocks up to 54 times those of the
  start), where the objective moves by 1e-3 to 1e-7. (First the plain rule was used for all of them; 5 evaluations of
  `pkf_presample4` and 2 of `rw_diffuse` missed it, and the movement was then measured at every evaluation of every case.)
- **newrat's outer product of gradients, at every point**: first differences of the terms with steps down to 1e-10, which
  divide the rounding of the terms by the step. (The same history: gaps of 3e-6 to 1e-4 at three points before the movement
  was measured.)
- **The Hessian and the Laplace approximation, at every point**: second differences, which divide the rounding of the
  objective by squared steps near 6e-8. Far from the data's mode that rounding is larger (Dynare.jl and MATLAB differ by
  7e-10 at prior draw 28, by 1e-12 to 2e-11 at the ends of the searches). (First the plain rule everywhere: gaps of 2.9e-5 of
  the Hessian and 5.4e-4 of the Laplace approximation at draw 28 of `pkf_presample4`; then only the two prior draws were
  listed. The cause holds at every point, so the lead listed them all and had the script measure MATLAB's movement at each;
  where ten times the movement doesn't exceed the plain rule, the plain rule stays.)

At a point on a jump, and for the outer product at the end of the search of `pkf_presample4`, whose steps straddle one, the
bound is ten times the jump or more: it asserts little there (nothing for that outer product: 3.4e3 times the entry; the
Laplace approximation of `pkf_lik2` at draw 28 is tested to 0.9 only). For the 123 evaluations of that search where MATLAB's value moves by more
than 0.01 (all on one jump, 0.63) the test therefore asks for more: Dynare.jl's value is, within the plain tolerance, MATLAB's
or that of the other side of the jump, which MATLAB takes in a perturbed run (5 evaluations on the M4). The other points of
the searches keep the plain rule but for 2 in `pkf_lik2` and 2 in `rw_diffuse`.

## Known difference (`@test_broken`)

`pkf_presample4`, replay: newrat asks for MATLAB's 554 points in order and ends where MATLAB ends, but 25 of them, from
evaluation 246 on (one line search), differ by up to 2e-3 relative. The outer product of gradients has condition number
1.4e13 there, as the finite differences straddle a jump, and roundoff in its inverse gives another direction (MATLAB's `\`
takes a Cholesky factorization for a symmetric matrix with a positive diagonal, by its documentation; `mr_hessian` in
`src/estimation/newrat.jl` LU; with Cholesky the gap is 8e-4, so the factorization is not the cause). The 245 evaluations before are
tested at 1e-10.

## Results (M4 Mac mini, 2026-12-24; Julia 1.12.5, `--check-bounds=yes`)

Codes, penalties, regimes, flags, iterations, exit flags and accepted proposals are all equal. Largest gaps (`plain`: relative,
the rule of the table; `noise`: the measured-noise criterion, gap over bound):

| Case | Search: objective, terms | Replay of the search | Hessian; Laplace at a positive definite point | Outer product | MCMC: log posterior, draws | Smoother after the search, after the MCMC |
|---|---|---|---|---|---|---|
| `pkf_presample4` | plain at 382 evaluations: 1.3e-13, 8.2e-12; 123 on the jump: 5 on the other side than MATLAB | 554 points, 2.0e-3 (`@test_broken`; the first 245 within 1e-10) | 4.9e-8 plain, draws 0.13 noise; 3.0e-7 at draw 74, 5.4e-4 at draw 28 (0.13 noise) | 0.17 noise | 600 proposals 2.8e-14; draws equal | 4.1e-13, 8.0e-13 |
| `pkf_lik2` | 6.3e-11 (0.06 noise), 1.6e-8 (0.35 noise) | 289 points, 3.0e-15 | 0.14 noise; 3.5e-2 at draw 28 (0.04 noise) | 0.32 noise | 600 proposals 5.1e-11 plain; draws equal | 4.7e-10, 9.0e-10 (both also within the plain rule) |
| `ivf_presample4` | 1.2e-13 plain; no terms, as in MATLAB | 211 points, 4.3e-16 | 1.2e-7 plain, draws 0.13 noise; 2.6e-7 at draw 74 | none, as in MATLAB | not run | 8.1e-13 |
| `rw_diffuse` | 2.3e-12, 1.5e-10 plain at 223 of 225; the other 2 0.14, 0.50 noise | 248 points, 6.8e-15 | 6.2e-8 plain, draws 0.09 noise; 5.7e-7 at draw 74 | 0.19 noise | not run | 4.1e-13 |

The Hessian column is from the first comparison, when only the prior draws had MATLAB's movement. Since the fixtures were
regenerated with the movement of every Hessian (the same values bit for bit otherwise), all are compared with the
measured-noise criterion: largest gap over bound 0.14. MATLAB's own Hessian moves by more than a tenth of the plain rule at
every prior draw, at the prior mean of `pkf_presample4`, `ivf_presample4` and `rw_diffuse`, and at the end point of
`pkf_presample4` (on the jump: by 2e3); the other points keep the plain rule.

MATLAB's run times: `pkf_presample4` 22 minutes, `pkf_lik2` 10, `ivf_presample4` 12, `rw_diffuse` 9.
The Julia test takes about 6 minutes.
