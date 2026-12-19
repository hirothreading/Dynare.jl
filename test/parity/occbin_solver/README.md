# Parity test: `occbin_constraints`, `occbin_setup`, `occbin_solver` (Track B, step c)

## Task notes

MATLAB Dynare 7.2 routines being ported (`<DYNARE_REF>/matlab/+occbin/`): `setup.m`,
`set_default_options.m` (the `simul` options), `solver.m`, `solve_one_constraint.m`,
`solve_two_constraints.m`, `mkdatap_anticipated_dyn.m`, `mkdatap_anticipated_2constraints_dyn.m`,
`get_deriv.m`, `get_pq.m`, `map_regime.m`, `mkdata.m`; and the `occbin_difference` function the
7.2 preprocessor generates for MATLAB from the `occbin_constraints` block (the jll emits no Julia
equivalent, so Dynare.jl builds it from the constraint strings in the JSON).

How the pieces fit: the preprocessor merges each `bind`/`relax` equation pair into one equation
switched by an auxiliary parameter `occbin_<name>_bind` (0 in the reference regime). The solver
takes the dynamic Jacobian at the reference steady state with each switch parameter set to 0
or 1 (plus the residual there as a constant), the first-order decision rule of the reference
regime, and iterates on guessed regime sequences (guess and verify), re-solving whenever a new
surprise shock arrives.

## Models

| File | What it is |
|---|---|
| `rbc_occbin.mod` | Dynare 7.2's `examples/occbin/rbc_occbin.mod` without its `occbin_graph` line (Dynare Team, GPL-3+). Two constraints (IRR, INEG); 169 periods of surprise shocks, 200 simulation periods. IRR binds after the shock at period 50, INEG in most periods up to 89. |
| `rbc_occbin_swapped.mod` | `rbc_occbin.mod` with the two `occbin_constraints` entries swapped, so that INEG is constraint 1 and binds alone (regime pattern (1,0)), which `rbc_occbin.mod` never produces. MATLAB gives bit-identical paths for both orderings. |
| `nkm_solver.mod` | `NKM_common.inc` (Dynare 7.2's `tests/occbin/filter/NKM_common.inc`, unchanged; see `../occbin_nkm/README.md` for its source and sha256) with a `shocks(surprise)` block and `occbin_solver(simul_periods=100)`. One constraint (ZLB). The shock values were chosen (by trying sizes in MATLAB) so that the ZLB binds: at period 1 the solver expects it to bind from period 2 to 7; new shocks arrive at periods 3 and 8; the zero shock at period 12 only extends the shock sequence, and `epsi` drops out of it (`exo_pos` = `epsg`, `epss`). |

## Fixtures (`fixtures_<model>.csv`, written by `make_fixtures.m`)

`fixtures_nkm_solver_guess.csv`: `nkm_solver` solved again with an initial regime guess (regime
`[0 1 0]`, starts `[1 2 5]` in the first period, against the converged `[1 2 8]`) and
`maxit = 1`, as `check_regimes.m` and the OccBin filters call the solver: the guess, not the
iteration, decides the first period's regime. Same tolerances as below.

Listed in the order in which a mismatch localises itself: steady state; first-order decision
rule (full transition and shock matrices, declaration order, auxiliary variables included);
linear simulation; per shock period, the transition matrix, shock impact and constant of the
piecewise solution; the OccBin simulation; the regime history; `exo_pos`; the error flag. Paths
are in levels, as MATLAB stores them in `oo_.occbin.simul`.

## Tolerances (set before the first comparison)

| Quantity | Tolerance | Why |
|---|---|---|
| Regime histories, `exo_pos`, error flag | exact | Integers; a flipped regime is a finding, not a tolerance question. |
| Steady state | rel 1e-10 | As for fs2000. |
| Decision rule, `T`/`R`/`C`, linear and OccBin paths | abs 1e-8 | Levels of order 0.1 to 10. The two sides compute the reference decision rule with different algorithms (MATLAB's QZ, LinearRationalExpectations.jl) and run the backward recursion with different LAPACK builds: differences of order 1e-12 are expected, amplified by the recursion and by up to 200 periods of simulation. |

## Results (2026-12-19, Apple M4, Julia 1.12.5)

1526 of 1526 checks pass, running `test_occbin_solver.jl` directly (1498 before the initial-guess case was added). The file is also included in
`test/runtests.jl`, but on this branch `Pkg.test()` still stops at the Pardiso extension before
reaching it (that fix is on branch `fix/pardiso-no-mkl`). Largest differences: decision rule
6.3e-14, per-period `T` 1.1e-13, linear path 1.6e-14, OccBin path 2.1e-14 (NKM); 7.3e-15 or less
for both `rbc_occbin` models. Every regime history matches exactly. The test also checks that
unported options (`occbin_setup(likelihood_inversion_filter)`, `occbin_solver(simul_curb_retrench)`)
and estimation (`estimation`, `mode_compute!`, `rwmh_compute!`) and `calib_smoother` on a model
with OccBin constraints stop with an error.

Mutation checks: dropping the constant of binding regimes makes 77 checks fail. Using the (0,1)
regime matrices where the first constraint binds alone, at the last binding period or earlier
in the backward recursion, makes the solver fail to converge on `rbc_occbin_swapped` (that case
never occurs in `rbc_occbin`, where IRR binding implies INEG binding).

Ported but not reachable from a `.mod` file until tested (their options raise an error): the
`curb_retrench` and periodic-solution branches, and the `maxit`/`debug` options. The `init_regime`
guess is ported for one constraint (used by the PKF; tested by `fixtures_nkm_solver_guess.csv`,
and dropping it makes 10 checks fail); with two constraints it raises an error. Not ported: the
`reset_regime_in_new_period` branches.

Two MATLAB quirks reproduced: `mkdatap_anticipated_dyn.m` writes one column past the matrix it
allocates (MATLAB grows it), so the anticipated path has `n_periods + 1` periods; and in
`solve_two_constraints.m` the violation count `sum(bi - (bi | b) & ~(bi & r))` parses as
`(bi - (bi | b)) & ~(bi & r)`.

## Regenerating

```
test/parity/occbin_solver/run_matlab.sh rbc_occbin
test/parity/occbin_solver/run_matlab.sh rbc_occbin_swapped
test/parity/occbin_solver/run_matlab.sh nkm_solver
```

Needs MATLAB R2026a and Dynare 7.2 (CLAUDE.md §6). Recorded on 2026-12-19 with MATLAB Dynare 7.2
(`/Applications/Dynare/7.2-arm64`), MATLAB R2026a Update 3, Apple M4.
