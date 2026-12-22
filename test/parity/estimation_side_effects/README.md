# What the estimation command and the `parameter_set` commands leave behind: MATLAB Dynare 7.2 fixtures

Two questions from `PYDYNARE_TRIAGE.md`, settled on Smets and Wouters (2007) (`../sw2007/sw2007_common.inc`,
data `usmodel_data.csv` and mode file `usmodel_mode.mat` of `../sw2007`, copied at run time; one case on NKM with
OccBin, `../occbin_nkm`):

1. **#977, an infeasible starting point.** Does the estimation command stop when the starting point of the
   mode search cannot be evaluated, or does it report that point as the posterior mode?
2. **#82, `parameter_set`.** After a command run at other parameters (`parameter_set=prior_mean`), do the
   commands that follow run at the estimation's parameters, as before the command?

MATLAB R2026a (26.1.0.3276743, Update 3), Dynare 7.2 (arm64), Apple M4 Mac mini, 2026-12-21:
`./run_matlab.sh` (about 4 minutes; set `TMPDIR` to choose where the temporary folder goes). The test is
`test_estimation_side_effects.jl`. Tolerance `|Δ| <= 1e-9 * max(1, |MATLAB|)` for every value; error
messages must contain MATLAB's message.

## Files

| File | What it is |
|---|---|
| `start_bk_mc4.mod`, `start_bk_mc5.mod` | `estimated_params_init; calfa, 1.0; end;` (in the bounds, prior density finite), `estimation(mode_compute=4 / 5, mh_replic=0)`: the model has no stable solution there (info 3). |
| `start_priorinf_mc4.mod`, `start_priorinf_mc5.mod` | `czcap, 1.0`: on the upper bound of the beta prior's support, where MATLAB's log density is -Inf (`lpdfgbeta.m`: strictly inside the support only; `dsge_likelihood` info 40, "Prior density is Inf"). |
| `start_bounds_mc4.mod`, `start_bounds_mc5.mod` | `crpi, 0.9`: below the lower bound 1.0 of `estimated_params`. |
| `start_indet_mc4.mod`, `start_indet_mc5.mod` | `estimated_params_bounds; crpi, 0.5, 3; end;` and `crpi, 0.9`: inside the bounds, indeterminate (info 4). |
| `start_nkm_indet_mc5.mod` | NKM (`../occbin_nkm/NKM_common.inc`, `nkm_data.csv`) with `occbin_setup(likelihood_piecewise_kalman_filter)`, `phipi, 0.5` (no bounds in its `estimated_params`), `mode_compute=5`: indeterminate (info 4), through the OccBin objective. |
| `se_ref.mod` | `estimation(mode_file=usmodel_mode, mode_compute=0, smoother, consider_all_endogenous)`, then `stoch_simul(order=1, irf=10, periods=0, ...)`: the reference. |
| `se_cf.mod`, `se_sd.mod`, `se_rsd.mod`, `se_cs.mod`, `se_icd.mod` | the same with, between the two, `conditional_forecast(parameter_set=prior_mean, controlled_varexo=(em), periods=12, replic=50)` (paths: `robs` = 1.5 in periods 1:4), `shock_decomposition(parameter_set=prior_mean) y`, `realtime_shock_decomposition(parameter_set=prior_mean) y`, `calib_smoother(parameter_set=prior_mean, datafile=..., first_obs=1)`, `initial_condition_decomposition(parameter_set=prior_mean) y`. |
| `se_fc.mod` | `forecast(periods=8)` between the two (no `parameter_set`). |
| `se_fc_only.mod`, `se_cf_fc.mod`, `se_sd_fc.mod`, `se_cs_fc.mod` | the estimation, then (`se_fc_only`) `forecast(periods=8)` alone, or the command of `se_cf`, `se_sd`, `se_cs` followed by `forecast(periods=8)`. `forecast` reads the existing decision rule (it doesn't solve the model): these runs show whether the command left the decision rule as it found it, which a final `stoch_simul` (it solves again) cannot show. |
| `make_fixtures.m`, `run_matlab.sh` | the script and its runner. |
| `fixtures_start.csv` | per `start_*` run: status, whether MATLAB printed "Error in computing likelihood for initial parameter values" (`initial_check_message`), the objective and `info(1)` at the starting point (`dsge_likelihood`), the error identifier and message (line breaks written as spaces). |
| `fixtures_side_effects_status.csv` | per `se_*` run: whether it worked. |
| `fixtures_side_effects.csv` | per `se_*` run that worked: `M_.params`, `diag(M_.Sigma_e)`, `oo_.irfs` (all fields) and `oo_.forecast.Mean/HPDinf/HPDsup` (runs ending with `forecast`) at the end of the run. |

## Results (MATLAB)

**1. Infeasible start.** MATLAB stops before any mode search, with the same error for `mode_compute=4` and
`5`:

- outside the bounds: `check_prior_bounds.m`, called by `dynare_estimation_init.m:287-297`: "Initial value(s)
  of crpi are outside parameter bounds. Potentially, you should set prior_trunc = 0. ...";
- an infinite log prior density (here -Inf: the density is zero on the bound): `initial_estimation_checks.m:196-200`
  (before the likelihood), "The prior density evaluated at the initial values is Inf for the following
  parameters: czcap", then "The initial value of the prior is -Inf";
- a failed likelihood: `initial_estimation_checks.m:228-270` evaluates the objective at the start and, for
  any `info(1) > 0` at order 1, prints "Error in computing likelihood for initial parameter values" and stops
  with `print_info` (which errors unless `noprint`): "Blanchard & Kahn conditions are not satisfied: no stable
  equilibrium." (info 50, 201, 202 have their own messages).

These checks run for every `mode_compute` (also 0, at the mode file's point), at `dynare_estimation_1.m:164`,
before the mode search. So csminwel's and newrat's "Bad initial parameter." returns
(`csminwel1.m:100-107`, `newrat.m:92-99`) are not reached from the estimation command in this set-up (the
triage expected MATLAB to fail later with an unrelated error: it does not get that far). No point inside the
bounds of the file's own `estimated_params` was found indeterminate (`crpi = 1` with `cry`, `crdy` at their
lower bounds is determinate), so `start_indet_*` lowers the bound of `crpi` with `estimated_params_bounds`
(info 4: "Blanchard & Kahn conditions are not satisfied: indeterminacy."); `start_nkm_indet_mc5` gives the same
through the OccBin piecewise Kalman filter's objective.

**2. parameter_set.** In every run the final `M_.params`, `M_.Sigma_e` and `oo_.irfs` are those of `se_ref`
exactly (difference 0): `conditional_forecast` (`set_parameters_locally` in a local `M_`), `shock_decomposition`,
`realtime_shock_decomposition` and `calib_smoother` (`DsgeSmoother` sets the parameters in its local `M_`) leave
the parameters unchanged, and so does `forecast`. The forecasts of `se_cf_fc` and `se_sd_fc` equal
`se_fc_only`'s exactly. **`se_cs_fc` differs** (Mean by up to 0.19, the bands by up to 0.97, relative):
`evaluate_smoother.m` stores the smoother's decision rule (at the prior mean) in `oo_.dr`, `M_.params` stay
the estimation's, and `forecast` then uses that decision rule with the estimation's `M_.Sigma_e`.
`initial_condition_decomposition` does not accept `parameter_set` in 7.2 (preprocessor: "syntax error,
unexpected PARAMETER_SET"); its MATLAB code reads `options_.parameter_set`, which only another command sets.

## Dynare.jl (2026-12-21)

Before: from the three starting points the mode search ran (csminwel and newrat return the starting point
with "Bad initial parameter."), the Hessian, the results table and the Laplace approximation were computed
there, and the command then stopped in the classical smoother at the end of the estimation with an unrelated
message ("estimation: the model can't be solved at the parameters of the smoother"). `conditional_forecast`
left the prior mean in the context (`se_cf`: `crpi` 1.5 instead of 2.03, `Sigma_e`, and the final IRFs at the
prior mean). Now `estimation!` checks the starting point as MATLAB does (`initial_estimation_checks` in
`src/estimation/estimation.jl`: bounds, prior density, likelihood, with MATLAB's messages), and
`conditional_forecast!` restores the parameters, the covariances and the first-order solution after the
command (`src/conditional_forecast.jl`).

`start_bk_*`: `calfa = 1` gives an eigenvalue of modulus exactly 1. MATLAB's estimation counts it as unstable
(`qz_criterium = 1 - 1e-6` with `lik_init = 1`, `select_qz_criterium_value.m`) and stops with the Blanchard-Kahn
message. Dynare.jl's likelihood solves the model with the criterion `1 + 1e-6`, accepts the unit root and gets a
NaN likelihood; the initial check then applies MATLAB's criterion to the eigenvalues and gives MATLAB's message.
The mode-search objective (`newrat_objective`) still returns code 45 with penalty 0.1 at such points, where
MATLAB returns 3 with `info(2)` (not changed here).

Not equal to MATLAB, `@test_broken` in the test:

- `se_cs_fc`: MATLAB's `forecast` after `calib_smoother(parameter_set=prior_mean)` uses the smoother's decision
  rule (see above); Dynare.jl's `calib_smoother` re-solves the model at the context's parameters, so its
  forecast is `se_fc_only`'s.
