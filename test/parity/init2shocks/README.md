# Parity test: `init2shocks`

Dynare.jl against MATLAB Dynare 7.2 (stock files) for the block `init2shocks` and the option `init2shocks` of
`plot_shock_decomposition` (`matlab/shock_decomposition/plot_shock_decomposition.m`; `src/shock_decomposition.jl`): the
contribution of the initial value of each endogenous variable of the block (its column of `oo_.initval_decomposition`) goes
from the initial values to its shock. The preprocessor takes the option in `plot_shock_decomposition` only;
`oo_.shock_decomposition` doesn't change.

## What MATLAB does (established by these runs)

- The decomposition of the initial conditions is computed if it isn't stored, with the parameters of
  `shock_decomposition` and the sample of the last decomposition command (`i2s_sw_sample`: `first_obs` holds for the next commands). The command
  `initial_condition_decomposition`, which has no such options, also takes them from the commands before (`i2s_sw_icd`).
- With `realtime` other than 0 the option is ignored.
- `init2shocks` comes before the groups, `diff`, `type` and `flip`. A label is `<shock> + <variable>`; the name of the figure ends in
  `init2shocks`.
- Errors: no such block; a stored decomposition of the initial conditions with fewer periods than the shock
  decomposition (`i2s_sw_short`); squeezed decompositions without one (`i2s_sw_squeezed_first`).
- A fault: the variables of a figure whose command computes the decomposition of the initial conditions are not
  recorded for `squeeze_shock_decomposition` (`out = oo_` replaces the record; `i2s_sw_first_plot`). Dynare.jl records them.

## Runs

| Run | What |
|---|---|
| `i2s_ls2003` | the test suite's `ls2003_plot.mod`, cut (`SOURCE.md`), at the prior mean: plain, groups, `init2shocks`, with groups, `diff`, `yoy` and `flip` |
| `i2s_sw` | Smets and Wouters (2007), mode file: the seven shock processes, a second named block with two variables for one shock, groups and `diff`, after a squeeze |
| `i2s_sw_sample`, `i2s_sw_icd` | after `shock_decomposition(parameter_set=prior_mean, first_obs=5, nobs=60)` |
| `i2s_sw_short`, `i2s_sw_unknown`, `i2s_sw_squeezed_first`, `i2s_sw_first_plot` | see above |

`make_fixtures.m` (through `run_matlab.sh`) runs the `.mod` files; `graph_decomp.m` of this folder takes the place of Dynare's
and writes the values that `plot_shock_decomposition.m` passes to it. The test runs each figure's options again on the final
context of the run (`Dynare.plot_shock_decomposition!` returns the values and labels plotted).

Tolerance: `|Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)`, that of `../shock_decomposition`.
