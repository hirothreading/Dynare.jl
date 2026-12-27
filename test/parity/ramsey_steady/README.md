# Steady state of models with `ramsey_model`: parity with MATLAB Dynare 7.2

`test_ramsey_steady.jl` runs the cases of `cases.csv` (a `.mod` file and macro definitions) with `dynare()` and compares
with `fixtures.csv` and `info.csv`, written by `make_fixtures.m` (run with `run_matlab.sh`) on the stock Dynare 7.2 files.
Machine, versions and date: headers of the two files. Sources of the models: `SOURCE.md`.

Compared, by name, with `|Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)`: the steady state of every variable (declared,
auxiliary, multipliers), the parameters, and `ghx`, `ghu` at order 1. After `stoch_simul` the reference is `oo_.dr.ys`,
because `resol.m` computes the steady state again, from `oo_.steady_state`: with one instrument `csolve` moves by at
least one more step (`ex_block`: `r` changes by 4e-10). The `_steady_only` cases compare `oo_.steady_state` after
`steady`. For failures: the info code and the beginning of the message.

MATLAB's solvers stop at residuals of `solve_tolf` (6e-6) with numerical Jacobians, so its steady state is up to about 5e-6
away from the exact one and depends on the start values (`ex_initval`: `c = 0.96716818`, from `ex_initval_far`:
`0.96716850`). The tolerance is met only because the iterations are the same.

## Cases

| Cases | What they cover |
| --- | --- |
| `ex_initval*`, `growth2_initval`, `nk_initval_c11` | no block: numerical solution for the declared variables, near and far starts, `steady` or `stoch_simul` alone |
| `ex_*_ar2` | a multiplier with a lead of two periods: its auxiliary variable enters the first-order conditions, and so the matrix of the multipliers |
| `ex_*_aux` | 11 first-order conditions for 10 declared variables: `EXPECTATION(-1)` makes an auxiliary variable before the multipliers |
| `ex_*_simul_twice` | a second `stoch_simul` starts from `oo_.steady_state` again, not from the last `oo_.dr.ys` (one step of `csolve` moves `r` by 5e-9) |
| `ex_*_exolag` | auxiliary variable of an exogenous variable |
| `ex_block*`, `osr_block*` | `steady_state_model` conditional on one instrument (`csolve`); `osr_block_param`: the block sets a parameter |
| `growth2_*`, `neo_growth_start` | two instruments (`dynare_solve`); two declared where one variable is free, at the solution |
| `nk_complete_block` | a complete block, no instruments |
| `cgg`, `constraints_model` | linear-quadratic; `planner_discount` as a number, `ramsey_constraints` present |
| `opt_*` | options of `steady`. `opt_algo0` is `@test_broken`: `fsolve` (Optimization Toolbox) stops at another iterate than `trust_region.m`, gap 5.4e-9 |
| `fail_*` | MATLAB stops: info 81, 84, 85, 87, or an error of a routine |

`planner_discount` is a number in `ramsey_ex.mod` and a parameter in `nk_osr.mod`, `growth2.mod` and `neo_growth.mod`.

## Options of `steady` with `ramsey_model`

| Option | MATLAB 7.2 | Dynare.jl |
| --- | --- | --- |
| `tolf` | start values kept, `csolve`, `dynare_solve`, final check | the same |
| `tolx` | `dynare_solve` only | the same; a warning with a block and one instrument |
| `solve_algo` | `dynare_solve` only (not with a block and one instrument); 7, 8, 13, 14 are errors with the numerical Jacobian | the same; a warning with a block and one instrument. 0 is `trust_region.m`, not `fsolve`; 3, 5, 10, 11 are errors, as for other models |
| `maxit` | no effect: the limit is `options_.ramsey.maxit` = 500 | the same, with a warning |
| `nocheck` | no effect: the check of the block that it skips is overwritten by `dyn_ramsey_static.m` | the same; with a partial block it turns off the numerical solution below |

## Differences from MATLAB, where MATLAB stops

- `fail_growth2_order*`: with several free variables MATLAB's residual is the last row of an R factor without pivoting. If
  the first conditions, in the order of declaration, don't determine the multipliers, this row is a constant and no solution
  is found (info 81). `growth2.mod` works in MATLAB with `var z c k n y`, not with `var c k n y z`. Dynare.jl tries MATLAB's
  residual, then the same one with the conditions reordered. Compared with MATLAB's solution of the other order.
- `fail_partial_block_1`, `_3`: a block without `instruments` that leaves declared variables unassigned (info 85 in MATLAB).
  Dynare.jl solves for them, as for models without `ramsey_model`. Compared with `nk_complete_block`; the `_nocheck` cases
  fail as in MATLAB.
