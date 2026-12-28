# `model_info` and `model_diagnostics`: parity with MATLAB Dynare 7.2

`test_model_info.jl` runs the cases of `cases.txt` (a `.mod` file, statements added to it, and the commands) with `dynare()` and compares
with `printed.txt` (what each command prints) and `fixtures.csv` (block structure, states, steady state, rank and singular values of
the Jacobians), written by `make_fixtures.m` (run with `run_matlab.sh`, under a minute) on the stock Dynare 7.2 files. Machine, versions and
date: headers of the files. Sources of the models: `SOURCE.md`.

Neither command stores anything in MATLAB. Compared:

- the printed text, line by line and character by character. `make_fixtures.m` changes two things in MATLAB's text: a warning is put on
  one line (MATLAB wraps it to the width of the window) and the list of calling functions after it is dropped. An error of a
  command is the line `@@error`: the lines before it are compared;
- the blocks (`M_.block_structure_stat`, `M_.block_structure`: type, equations and variables in their order; next section);
- the steady state and the singular values of the static, dynamic and contemporaneous Jacobians, `|Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)`,
  and their ranks.

## Blocks and preprocessor binaries

The block decomposition depends on the build of the preprocessor (a heuristic whose result depends on the compiler's standard library): on
the test suite (802 files preprocessed) the build of `preprocessor/` gives other blocks than the stock 7.2 binary for 332, and for 9 of
the models of this folder (`MI_BUILD_DEPENDENT` in the test: `basic`, `bkk`, `sw2007`, `nkm`, `trends`, ...). The pinned build gives the
stock binary's blocks for all of them. The test therefore checks

- with every binary: that the blocks read from the bytecode are those that the same binary writes in MATLAB mode (`driver.m`), and that the
  tables made from MATLAB's blocks are MATLAB's text;
- the blocks and the command's own text against MATLAB's for every model with the pinned build, and for the models that don't depend on the
  build with the others.

## Cases

| Cases | What they cover |
| --- | --- |
| `basic*`, `sw2007`, `nkm`, `trends`, `ss_model`, `loglinear`, `block_recursive` | no problem found, after `stoch_simul` too; every table of `model_info` |
| `bkk`, `nkm3_*`, `example2_*` | Dynare's own tests |
| `absent`, `redundant`, `collinear_names`, `unit_root`, `zero_coefficient` | variables never in the current period; singular static, dynamic and contemporaneous Jacobians |
| `wrong_ss*`, `no_steady_state`, `inf_ss`, `ss_inf`, `ss_nan`, `undefined_parameter`, `static_dynamic` | the steady state can't be computed |
| `inf_*`, `nan_jacobian`, `complex_jacobian`, `hessian_inf` | Inf, NaN and imaginary parts in the derivatives |
| `ramsey*`, `occbin_exo` | the checks for `ramsey_model` and OccBin |
| `aux`, `static_aux`, `diff_*`, `exo_lag`, `log_variable`, `ramsey_multipliers` | names of the auxiliary variables |
| `no_static*`, `lead_no_derivative`, `singular_dynamic`, `state_order`, `static_only*`, `both`, `incidence_only` | tables without blocks, order of the states, option errors |

## Differences from MATLAB

Listed in the test (`MI_FAULTS`), each a fault of Dynare's code; everything else is compared as it is.

- `subst_auxvar.m`: the auxiliary variable of `e(-1)` is shown as `e(-2)`; the `diff` of an expression as `diff(`; the lag of a `diff` as
  characters that are no name, or an error. `model_info.m` stops when no auxiliary variable has an original expression (a Ramsey model
  without lead or lag of two periods: `ramsey`, `ramsey_inf`, `ramsey_no_orig_expr`). Dynare.jl prints the variable.
- `model_info.m` stops when the only lead is inside `steady_state()` (`lead_no_derivative`). Dynare.jl prints an empty list.
- `display_problematic_vars_Jacobian.m`: the `lag of` or `lead of` before a shock is left from the line before, and an error if there is none
  (`inf_exo`); the auxiliary variable of a lagged shock gets the name of another variable, that of a lead an incomplete line.
- `bkk`: MATLAB solves a `model(block)` block by block and prints the number of blocks of each. The preprocessor's Julia output doesn't
  say whether the model block has the option, so `model_diagnostics` checks the whole static Jacobian (`example2_noblock`);
  `model_diagnostics!(context; block = true)` checks it by blocks, as MATLAB does then (`example2_block`).
- `ramsey_inst_fewer`: MATLAB finds no steady state, Dynare.jl does (known discrepancy of `ramsey_model`).
- `@test_broken`: `example2_suite` (its `steady` fails in Dynare.jl, on a static Jacobian with two zero rows);
  the steady state of `ramsey_inst_equal` (the start values are a solution, and rounding decides whether `csolve` leaves them: Dynare.jl moves
  one variable by 3e-6, within `solve_tolf`).
