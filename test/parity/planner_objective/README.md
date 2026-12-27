# `evaluate_planner_objective` and `ramsey_policy`: parity with MATLAB Dynare 7.2

`test_planner_objective.jl` runs the cases of `cases.csv` (a `.mod` file and macro definitions) with `dynare()` and compares
with `fixtures.csv`, `info.csv` and `printed.txt`, written by `make_fixtures.m` (run with `run_matlab.sh`, about a minute)
on the stock Dynare 7.2 files. Machine, versions and date: headers of the files. Sources of the models: `SOURCE.md`.

Compared, by name, with `|Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)` (equal infinities and NaN on both sides match): every
welfare value (`oo_.planner_objective_value`: `unconditional`; `conditional.steady_initial_multiplier` and
`conditional.zero_initial_multiplier`, or the scalar `conditional` under perfect foresight), `oo_.dr.ys`, the parameters, and
the planner's objective with its first and second derivatives at MATLAB's steady state. Under perfect foresight the
recursion is also run on MATLAB's own path. What the command prints is compared line by line (numbers to the 8 printed
decimals). With `periods > 0` MATLAB's conditional welfare takes the first random draw as the shocks of period 1: MATLAB's
draw (`exo_first`) is given to Dynare.jl (`ex_periods_*`, `osr_o1`).

## Cases

| Cases | What they cover |
| --- | --- |
| `ex_o*`, `ex_block_o*` | orders 1 and 2, without and with a `steady_state_model` block and `instruments` |
| `ex_*hist*` | `histval` (a variable that the block doesn't give is 0), lagged shock, auxiliary variables |
| `ex_block_ar2_o2`, `ex_block_aux_*` | auxiliary variables of a multiplier (not counted as a multiplier) and of `EXPECTATION` |
| `ex_periods_*`, `ex_pruning_o2`, `ex_options_*` | the shocks of a simulation; `pruning` ignored with a message; `periods`, `drop` read and without effect |
| `ex_qz_o2`, `ex_rw_*`, `lq_rw_*` | a root counted as a unit root, a random walk: NaN moments replaced by 1e7 |
| `policy_*` | `ramsey_policy`; `policy_steady_*`: a `steady` before it fails in both programs (the preprocessor assigns the planner's discount factor at the command, so it is still NaN) |
| `histval_seq1`, `2`, `3` | the three evaluations of Dynare's `ramsey_histval.mod` |
| `after_*` | what changes between `stoch_simul` and the command: shocks, `histval`, a parameter, `initval` of the shock with `steady` (no effect), a deterministic shock; `after_twice_*`: a second evaluation, which starts the Lyapunov iterations from the first solution |
| `osr_*` | the installed example `nk_ramsey_osr.mod`, Ramsey case |
| `two_*` | two shocks, three states, cross derivatives in the objective, `normcdf`; correlated shocks; the deterministic shocks of `get_initial_state`; `mshocks`; a nonzero steady state of a shock; a discount factor above 1 |
| `lq_*` | zero Hessian of the model: linear-quadratic formulas at order 2 (`lq_bare`: a bare `stoch_simul`); `hp_filter` (the welfare then uses filtered moments); discount factor 1 (Inf, NaN); `lq_lyapunov_fallback`: 2000 iterations are not enough, exact method |
| `det_*` | perfect foresight, with `histval`, several shocks, `endval` |
| `gali64_*`, `gali5` | published models (Gali 2015, ch. 6.4; Gali 2008, ch. 5) |
| `no_state_*` | models without lead or lag: `@test_broken`, Dynare.jl can't build such a model (any command) |

pydynare's #810 and #872 concern `k_order_welfare`, which MATLAB calls at order 3 and above only.

## Differences from MATLAB

- `two_det_range_wrong`, `two_det_range_stop`: `get_initial_state` uses the position of a period 1 in the list of all the
  periods of all the deterministic shocks as the number of a shock. After a shock over several periods (`periods 2:3`)
  MATLAB takes another shock without a word, or stops ("Index exceeds the number of array elements"). Dynare.jl uses the
  shocks of period 1 and warns. Compared with MATLAB's values for the same shocks written period by period.
- `lq_quartic_o2`: `model(linear)` with an objective that isn't quadratic. MATLAB's `stoch_simul` solves at order 1 and the
  command stops (no field `ghxx`); Dynare.jl solves at order 2. Compared with the model without the option `linear`.
- `gali64_lq_1`, `gali64_lq_3`, unconditional welfare: `@test_broken` on the M4. The price level has a unit root, and which
  variables count as nonstationary (NaN moments, replaced by 1e7) depends on `abs(ghx*u) < 1e-11` for numbers that are 0 up
  to rounding. `gali64_lq_1`: the largest is 5.3e-12 in MATLAB (330.38) and 1.02e-11 in Dynare.jl (6e5). `gali64_lq_3` (Calvo
  parameter 1e-9): about 1e-6 in MATLAB, whose 1.04e8 means nothing. The conditional values pass.
- `ex_qz_edge_o2`, unconditional welfare: `@test_broken` on the M4. With `qz_criterium = 1.05` the root 0.95 of the technology
  is the limit `2 - qz_criterium` itself: rounding of the computed eigenvalue makes it stationary in MATLAB (-25.21) and a
  unit root in Dynare.jl (1e9). `stoch_simul`'s own moments have the same limit. `ex_qz_o2` (1.055) is clear of it.
