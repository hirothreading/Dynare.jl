# Source of the models

From Dynare 7.2's own test suite (`tests/deterministic_simulations/`), as copied in pydynare
(`https://github.com/harry-jackson/pydynare`, commit `98b1b3b`, `tests/dynare_tests/7.2/deterministic_simulations/`); Dynare Team, GPL-3:

| File here | File of the suite | Change |
|---|---|---|
| `ramst.mod` | `ramst_pf_controlled_paths_common.inc` | without the blocks in `@#if shocks` (they are in `cases.txt`, `suite_ramst*`) |
| `homotopy.mod` | `homotopy_linearization.inc` | none |
| `pfwee_homotopy.mod` | `pfwee_homotopy.inc` | none |
| `arma.mod` | `linear_state_space_arma_condpaths.mod` | the part before `perfect_foresight_controlled_paths` |

The commands of the suite's files `ramst_pf_controlled_paths.mod`, `..._lbj.mod`, `..._ssa7.mod`,
`ramst_pfwee_controlled_paths.mod`, `homotopy_linearization_condpaths.mod`, `homotopy_marglinearization_condpaths.mod`,
`pfwee_homotopy_linearization_condpaths.mod`, `pfwee_homotopy_marglin_condpaths.mod` and
`linear_state_space_arma_condpaths.mod` are the cases `suite_*` of `cases.txt`, without the MATLAB lines that follow them (checks of
the result against the imposed values).

`growth.mod` and `growth_ee.mod` are `homotopy.mod` and `pfwee_homotopy.mod` with a `steady_state_model` block. `nk.mod`,
`backward.mod` and `forward.mod` were written for this folder.
