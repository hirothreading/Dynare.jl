# Where the files of this folder come from

The models of Dynare 7.2's test suite (`tests/identification/`), copied from pydynare's macro-expanded copy of that suite
(`https://github.com/harry-jackson/pydynare`, commit `98b1b3b`, folder `tests/dynare_runs/7.2/identification/`; Dynare Team, GPL-3 or later). Each is the
original up to its first `identification` command.

| File | Original |
|---|---|
| `as2007.mod`, `as2007_QT.mod`, `as2007_kronflags.mod` | `as2007/` (An and Schorfheide, 2007; the variant of Qu and Tkachenko, 2012; one with artificial identification failures) |
| `kim2.mod` | `kim/kim2.mod` (Kim, 2003) |
| `cgg.mod` | `cgg/cgg_criteria_differ.mod` |
| `fs2000_corr.mod` | `correlated_errors/fs2000_corr.mod` |
| `fwd_empty_ghx.mod`, `fwd_varobs_x.mod` | `forward_looking/forward_looking_empty_ghx.mod`, `forward_looking_varobs_x.mod` |
| `rbc_std_as_parameter.mod`, `rbc_varexo_only.mod` | `rbc_ident/rbc_ident_std_as_structural_par.mod`, `rbc_ident_varexo_only.mod` |
| `ident_unit_root.mod`, `ident_unit_root_levels.mod` | `ident_unit_root/ident_unit_root.mod`, `ident_unit_root_xfail.mod` |
| `BrockMirman.mod` | `BrockMirman/BrockMirman.mod` |

What was changed: the e-mail addresses and the text of the licence in the headers; the commands `check`, `resid`, `model_diagnostics` and `stoch_simul` are left out; pydynare's
`@#ifdef PYDYNARE` branches are replaced by the original MATLAB lines; `as2007_kronflags.mod` has the number 0.33 in place of the MATLAB variable `kap`;
`rbc_std_as_parameter.mod` is without two unused MATLAB variables; in `as2007.mod`, `kim2.mod` and `cgg.mod` the `estimated_params` block is inside
`@#ifndef NO_ESTIMATED_PARAMS` (`kim2.mod` gives the parameter `dumpy` the value 0 without it, as the original does before its second command).

`sw2007.mod` includes `../sw2007/sw2007_common.inc`, `nkm.mod` includes `../params_derivs/nkm.mod`: see these folders. The other files were written for this test;
the `.csv` files, `reports.txt` and `matlab_behaviour.txt` are written by the MATLAB scripts.
