# Where the files of this folder come from

`as2007_nonlinear.mod` is the model of Dynare 7.2's test suite `tests/identification/as2007/as2007_order_1_2_3.mod` (An and Schorfheide, 2007, not linearized, with parameters that are not identified by construction),
copied from pydynare's macro-expanded copy of that suite (`https://github.com/harry-jackson/pydynare`, commit `98b1b3b`, folder `tests/dynare_runs/7.2/identification/`; Dynare Team, GPL-3 or later). What
was changed: the e-mail address and the text of the licence in the header; the commands after the model are left out (`steady` stays); the number 0.33 stands in place of the MATLAB variable `kap`;
the `estimated_params` block is inside `@#ifndef NO_ESTIMATED_PARAMS`.

The other models are those of `../params_derivs` (`nkm.mod`) and `../identification` (`kim2.mod`, `BrockMirman.mod`, `fs2000_corr.mod`). The `.mat` and `.csv` files are written by `make_fixtures.m`.
