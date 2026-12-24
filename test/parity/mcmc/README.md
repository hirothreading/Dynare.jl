# Parity test: the MCMC of the `estimation` command

Dynare.jl's random-walk Metropolis-Hastings sampler (`src/estimation/mcmc.jl`) against MATLAB
Dynare 7.2's, and the posterior statistics computed from the draws.

## Task notes

MATLAB files ported (Dynare 7.2, `matlab/`):

- `estimation/posterior_sampler.m`, `posterior_sampler_core.m` (`computeMHBlock`),
  `posterior_sampler_initialization.m`, `posterior_sampler_iteration.m`
  (`random_walk_metropolis_hastings`), `distributions/rand_multivariate_normal.m`: the sampler.
  Proposal `last_draw + z * chol(invhess) * diag(jscale)`; proposals outside the prior bounds
  (strict) are rejected without evaluating the posterior or drawing the uniform. With several
  chains, each starts from a draw around the mode (Cholesky factor
  `chol(invhess) * mh_init_scale_factor * mh_jscale`), accepted within the bounds (inclusive) with
  a finite posterior; with one chain, from the mode.
- `estimation/dynare_estimation_init.m`: default `mh_jscale = 2.38/sqrt(npar)`;
  `utilities/estimation/set_mcmc_prior_bounds.m`: the prior bounds, without those given in
  `estimated_params`, for the initial points and `mh_tune_jscale`. Proposals are rejected outside the
  bounds of the mode search, which include those of `estimated_params` (`posterior_sampler_iteration.m`
  reads `sampler_options.bounds`; since 2026-12-24, `../prior_bounds/README_trunc.md`).
- `estimation/CutSample.m` (`mh_drop`), `posterior_moments.m` (mean, median, variance, HPD
  interval, deciles; MATLAB's `round` rounds halves away from zero),
  `compute_mh_covariance_matrix.m` and `recursive_moments.m` (posterior mean and covariance, and
  the largest posterior kernel, searched over whole draw files), `marginal_density.m` (modified
  harmonic mean), `GetPosteriorParametersStatistics.m`.

Also ported: `utilities/estimation/set_mcmc_jumping_covariance.m` (`mcmc_jumping_covariance`:
`hessian`, `prior_variance`, `identity_matrix`; a matrix from a file raises an error). Not ported:
other samplers (`tailored_random_block_metropolis_hastings`, slice, independent MH),
`mh_tune_jscale`, `load_mh_file`, `mh_recover`, convergence
diagnostics, kernel density estimates of the posterior, posterior IRFs and moments. The posterior
variance at the mode (the proposal covariance) comes from MATLAB's `hessian.m`, ported
(`../hessian`); in the replay cases both sides use MATLAB's.

## Fixtures

`make_fixtures.m` (through `run_matlab.sh`; about 3 minutes) runs MATLAB Dynare 7.2
on three cases. For the two replay cases, copies of `rand_multivariate_normal.m` and
`posterior_sampler_iteration.m` written into MATLAB's current folder record every random number
MATLAB draws (each standard normal vector, each uniform of an acceptance test) and the log
posterior kernel of each proposal. The copies draw the same numbers in the same order as the
originals. MATLAB's parallel sampler is switched off, so that the copies see every draw.

| Case | Model | Settings | Recorded |
|---|---|---|---|
| `fs2000_replay` | `../fs2000_likelihood/fs2000_rho005.mod` | newrat mode, `riccati_tol = -1` (MATLAB's full Kalman filter in every period; Dynare.jl's default is MATLAB's 1e-6 since 2026-12-22, and the test sets -1 explicitly for the replays), 2 chains of 2000 draws, other options MATLAB's defaults | everything |
| `fs2000_one_chain` | the same | as `fs2000_replay`, one chain (`mh_nblocks = 1`: it starts at the mode, with no initial draw) of 1000 draws; added 2026-12-20 | everything |
| `fs2000_default` | the same | MATLAB's defaults (`riccati_tol = 1e-6`), 2 chains of 20000 draws | results, and the batch-means standard error of each posterior mean (50 batches per chain) |
| `nkm_replay` | `nkm_pkf_mcmc.mod`: the NKM model with the OccBin piecewise Kalman filter | starts at MATLAB's newrat end point (a mode file written from `../occbin_nkm/fixtures_mode.csv`; the Hessian there is not positive definite, so `mcmc_jumping_covariance = prior_variance`), `mh_jscale = 0.05`, 2 chains of 500 draws | everything |

Files: `fixtures_<case>.csv` (options, start, bounds, proposal covariance, MATLAB's Cholesky
factors, posterior statistics, log marginal density, acceptance ratios),
`normals_<case>.csv`, `iterations_<case>.csv` (each proposal's log posterior kernel and uniform),
`chains_<case>.csv` (the draws as MATLAB stored them).

## Criteria and tolerances (set before the first comparison)

Replay (`fs2000_replay`, `fs2000_one_chain`, `nkm_replay`): Julia's sampler gets MATLAB's random numbers in MATLAB's
order, MATLAB's start and proposal covariance, and Julia's own posterior.

| Check | Tolerance | Why |
|---|---|---|
| Cholesky factors of the initial-point and proposal distributions | 1e-12 relative to the largest entry | Same factorization of the same matrix; rounding only. |
| Number of normal vectors and uniforms used | equal | Any difference in the bounds checks or the acceptance tests shows here. |
| Log posterior kernel of each proposal | -Inf at the same proposals; abs 1e-6 where finite | The log likelihood tolerance of `../fs2000_likelihood` and `../occbin_nkm`. |
| Every draw of each chain | 1e-10 relative | The same proposals and decisions; only rounding in `last_draw + z * chol`. |
| Acceptance ratio of each chain | equal | Same decisions. |
| Posterior mean, median, variance, HPD bounds, deciles, from MATLAB's draws | 1e-10 relative | Same formulas on the same numbers. |
| Log marginal density (modified harmonic mean), from MATLAB's draws | abs 1e-8 | Same; sums of exponentials. |

Proposal covariance of `nkm_replay` (`mcmc_jumping_covariance = prior_variance`): Dynare.jl's
`mcmc_jumping_covariance` against MATLAB's matrix, 1e-10 relative (Dynare.jl takes the prior
standard deviations from its distributions, whose parameters are computed from the prior mean
and standard deviation; added 2026-12-20 with the option, before its first comparison).

An acceptance decision can only flip if the log posterior difference is within the gap between
the two sides' objectives (about 1e-11 for fs2000); the chance over 4000 draws is negligible.

Statistical (`fs2000_default`): Julia's sampler with its own random numbers (seeded), from
Dynare.jl's own posterior mode and Hessian, 2 chains of 20000 draws, MATLAB's defaults otherwise.

| Check | Tolerance |
|---|---|
| Posterior mean of each parameter | within 4 combined standard errors: `4 sqrt(se_matlab² + se_julia²)`, both batch means with 50 batches per chain |

## What changed after the first comparisons

- `nkm_replay` first ran with `mh_jscale = 0.2` and 2 chains of 300 draws. The acceptance ratio
  was 4%, so the 150 kept draws of each chain held only a handful of distinct points and their
  covariance was close to singular (MATLAB warned "Matrix is close to singular" in
  `marginal_density.m`). The chains matched draw for draw, but the modified harmonic mean, which
  inverts that covariance, differed by 3.9e-5 (tolerance 1e-8). The case was changed to
  `mh_jscale = 0.05` and 500 draws (acceptance 38%, no warning); the tolerances are unchanged.
- MATLAB's `estimation` with `mode_compute = 0` and no `mode_file` only evaluates the posterior
  and returns (`dynare_estimation_1.m`), so the NKM case gives a mode file instead of
  `estimated_params_init`.

## Results

MATLAB Dynare 7.2 with MATLAB R2026a and Dynare.jl on Julia 1.12 (`--check-bounds=yes`, as
`Pkg.test()`), M4 Mac mini, 2026-12-20. 56 of 56 checks pass (about 75 seconds).

- `fs2000_replay`: 4000 proposals, 155 rejected outside the bounds without evaluation, as in
  MATLAB. Julia uses exactly MATLAB's 4002 normal vectors and 3845 uniforms. Largest log
  posterior difference 2.2e-9; draws equal to 9e-16 relative; acceptance ratios equal
  (0.254, 0.2725). Posterior statistics and the marginal density from MATLAB's draws within
  tolerance.
- `fs2000_one_chain` (added 2026-12-20): 1000 proposals from the mode, 53 rejected outside the
  bounds; largest log posterior difference 1.0e-9; draws equal to 3e-16 relative; acceptance
  ratio equal (0.235); posterior statistics within tolerance. With it, 80 of 80 checks pass.
- `nkm_replay`: 1000 proposals; largest log posterior difference 3.6e-11; draws identical;
  acceptance ratios equal (0.378, 0.388).
- `fs2000_default`: posterior means within 1.6 combined standard errors of MATLAB's (all nine
  parameters); acceptance 0.257, 0.256 (MATLAB 0.260, 0.257); log marginal density 1174.295
  (MATLAB 1174.343). The proposal covariance is Dynare.jl's inverse Hessian at its own mode
  (`../hessian`).
- Not parity checks, in the same file: the `estimation` command with `mh_replic`, `mh_drop`,
  `mh_conf_sig` and `mh_jscale` stores chains and statistics consistent with its options;
  `rwmh_compute!` runs (it failed on TransformVariables 0.8); the chains on parallel tasks, each on
  its own copy of the context, give the same draws as one after the other (each chain has its own
  random stream, seeded after the initial points).
