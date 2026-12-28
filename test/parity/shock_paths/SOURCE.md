# Source of the models

| File here | Source | Change |
|---|---|---|
| `ramst.mod` | Dynare 7.2's test suite, `tests/deterministic_simulations/ramst_shock_paths.mod`, as copied in pydynare (`https://github.com/harry-jackson/pydynare`, commit `98b1b3b`, `tests/dynare_tests/7.2/deterministic_simulations/`); Dynare Team, GPL-3 | the model, `initval` and `steady` only: no databases, `check` or commands; a `steady_state_model` block added, left out with `-DNUMERICAL_STEADY_STATE` (the cases `suite_*` and `manual_*`) |
| `rbc.mod` | pydynare, same commit, `tests/models/shock_paths_setup/sp_endval/sp_endval.mod`; GPL-3 or later | the model and `initval`; `steady` with `-DSTEADY` |
| `sw2007.mod` | `../sw2007/sw2007_common.inc` (Smets and Wouters 2007, Johannes Pfeifer's file) | up to the end of `steady_state_model`, then `steady`: the preprocessor refuses a `shocks` block with `shock_paths` |
| `nkm.mod` | `../occbin_nkm/NKM_common.inc` (Dynare 7.2, `tests/occbin/filter/NKM_common.inc`; Atkinson, Richter and Throckmorton 2019) | up to the end of `steady_state_model`, then `steady`; without `occbin_constraints`; the lower bound is a `max` (`-DZLB_MAX`), a complementarity condition (`-DZLB_MCP`) or absent |
| `backward.mod` | written for this folder | |

Cases of `cases.txt` taken from elsewhere: `suite_ramst`, `suite_ramst_controlled` and `suite_ramst_pfwee` are the commands of the suite's
`ramst_shock_paths.mod`, `ramst_shock_paths_controlled.mod` and `ramst_shock_paths_pfwee.mod` (the first without the three values
that come from a database; `log1p(0.01)`, an external function, is `log(1.01)`; `ramst.mod` has the variable `g`, which the last two files lack); `pf_not_steady_setup` and `pf_dates_error` are pydynare's
`sp_endval.mod` and `sp_dates_error.mod`; `manual_*` are the examples of the reference manual on this model, without the database.
