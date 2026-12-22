# Parity test: csminwel (`mode_compute=4`) and the `optim` option

## Task notes

MATLAB Dynare 7.2 routines ported (`<DYNARE_REF>/matlab/optimization/`): `csminwel1.m`,
`numgrad2.m`, the csminwel and newrat branches of `dynare_minimize_objective.m` (their `optim`
keys) and `utilities/general/read_key_value_string.m`; `csminit1.m`, `bfgsi1.m` and
`penalty_objective_function.m` were ported with newrat (`../newrat`). After csminwel,
`estimation/dynare_estimation_1.m` computes the posterior covariance with `hessian.m`, as after
newrat with its default `newrat.hess = 1` (Dynare.jl: `posterior_mode_after_search!`).
csminwel1's "cliff" branch perturbs the search direction with `rand`: Dynare.jl draws MATLAB's
numbers (Mersenne Twister MT19937 with seed 0, `rng(0, 'twister')`, `MatlabTwister`).

## Fixtures (`make_fixtures.m`, run with `run_matlab.sh`, a minute)

- `rand,twister_seed0`: the first 400 numbers of MATLAB's `rand` after `rng(0, 'twister')`.
- `toy`, `toy_maxiter2`, `toy_tolfun`: csminwel1 on the closed-form objective of
  `../newrat/toy_objective.m` from (1, 0.5, 1), `H0 = 1e-4 I`, with MATLAB's defaults
  (`crit = 1e-7`, `nit = 1000`) and with `nit = 2` and `crit = 1e-2` (the values `optim`'s `MaxIter`
  and `TolFun` set); `numgrad2` at the start point.
- `newrat_toy_maxiter2`, `newrat_toy_tolfun`: newrat on the same objective with `maxiter = 2` and
  `tolerance.f = 1e-1`, with the per-period vectors (`trace_*_dlik.csv`) for the replay.
- `fs2000`: csminwel1 on `fs2000_rho005` (`dsge_likelihood`, `riccati_tol = -1`, the full Kalman
  filter in every period; Dynare.jl's default is MATLAB's 1e-6 since 2026-12-22, and the test sets -1
  explicitly) from the prior mean.
- `sw2007`: csminwel1 on Smets and Wouters (2007), default set-up (`riccati_tol = -1`, set by the test
  too), from the
  initial values of `estimated_params`. It ends where MATLAB's estimation command does
  (`../sw2007/fixtures_mode.csv`, mode_compute 4): 19 iterations, 841 evaluations, "normal step",
  minus log posterior 1547.4922221654149.

`rng(0, 'twister')` is set before each csminwel1 run. Every objective evaluation is recorded
(`trace_*.csv`: point, value, `info(1)`, `info(4)`) through a copy of
`penalty_objective_function.m` with one added line, as in `../newrat`.

## Tolerances and results (`test_csminwel.jl`)

- MATLAB's random numbers: equal (`==`).
- Replays (every run): Julia's csminwel1 (or newrat) gets MATLAB's recorded value for each point
  it asks for; it must ask for MATLAB's points in order (1e-10) and end with MATLAB's point,
  value, inverse Hessian (closed form), iteration and evaluation counts and return code. All pass,
  including the Smets and Wouters run, which goes through two "cliff" perturbations.
- Free runs (Julia's own objective), measured on the Apple M4 (2026-12-20):
  - closed form: `toy_maxiter2` and `toy_tolfun` agree with MATLAB evaluation by evaluation;
    `toy` parts at evaluation 35 (the last-bit difference of the formula, see `../newrat/README.md`)
    and ends 7.1e-9 away: `@test_broken`.
  - `fs2000`: first difference above 1e-8 at evaluation 155; 23 iterations, 299 evaluations
    (MATLAB 302); minus log posterior -1216.0147971502 (MATLAB -1216.0147971485); end point
    within 2.0e-7 relative. Reported, not tested.
  - `sw2007`: first difference at evaluation 38; 19 iterations, 841 evaluations, "normal step" as
    MATLAB; minus log posterior 1547.4922186307 (MATLAB 1547.4922221654); end point within 1.2e-7
    relative. Reported, not tested.
