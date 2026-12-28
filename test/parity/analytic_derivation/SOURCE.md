# Sources

- `fs2000_common.inc`, `fs2000.mod`: from the test suite of Dynare 7.2, `tests/analytic_derivatives/fs2000_analytic_derivation.mod`,
  `fs2000_analytic_derivation_diag_H.mod` and `fs2000_analytic_derivation_newrat.mod` (Copyright Dynare Team, GPL-3 or later), as copied, macro-expanded, in
  `tests/dynare_runs/7.2/analytic_derivatives/` of pydynare (https://github.com/harry-jackson/pydynare, GPL-3 or later), commit `98b1b3b`. The model,
  the steady state, the shocks and the priors of `alp` and of the inverse gamma ones are unchanged; the three files are one here, with macro variables, and
  their maximum likelihood estimations (no priors, which Dynare.jl doesn't have) are left out. Changed: the prior of `stderr e_m` is an inverse gamma of type 2, the
  initial value of `corr e_a, e_m` is 0.1; added: the priors of the other parameters (`DEEP`), of every shape.
- `fs2000_data.csv`, `fs2000_newrat_data.csv`: the data these files simulate, made again by `make_data.m` in MATLAB Dynare 7.2.
- `sw2007.mod`, `nkm.mod`: the reference models of `../sw2007` and `../occbin_nkm` (through `../params_derivs/nkm.mod`), see their README.
- `osr_level.mod`: the model of `../osr/osr_example.mod` (`../osr/SOURCE.md`) with constants.
