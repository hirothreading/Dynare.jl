# Sources

- `solvopt.m`, `analytic_gradient_wrapper.m`, `dynare_minimize_objective.m`, `+osr/objective.m`, `+mom/objective_function.m`, `estimation/dsge_likelihood.m`: Dynare 7.2, run as
  installed (stock files), but for the changed lines around the call of `solvopt` that `make_fixtures.m` writes into a copy. No copy of them is here.
- The analytic objectives are those of `../solvopt/solvopt_objective.m`; `objective_gradient.m` and `gradient_recorder.m` were written for this folder.
- `small.mod`, `small_one.mod`: the small linear model of `../mom_analytic/make_behaviour.m`, written for that folder, with its data
  (`../mom_analytic/behaviour_data.csv`).
- The other models and data are read from their folders: `../osr` (`osr_example.mod`, `taylor_rule.mod`), `../analytic_derivation` (`osr_level.mod`, `sw2007.mod`, `nkm.mod`),
  `../simplex` (`sw_four.mod`), `../solvopt` (`sw_one.mod`), `../sw2007`, `../occbin_nkm`, `../params_derivs`, `../mom_analytic` (`ansch_prior.mod`, `ansch_stages.mod`, `sw_gmm.mod`,
  `nkm_gmm.mod`) and `../gmm_smm` (data and common parts). Origins and licences: the `SOURCE.md` or `README.md` there.
