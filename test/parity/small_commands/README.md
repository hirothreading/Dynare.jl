# Small commands: `resid`, `dsample`, `set_dynare_seed`, `histval`, `histval_file`, `estimated_params_bounds`, `estimated_params_remove`

MATLAB Dynare 7.2 reference fixtures (MATLAB R2026a 26.1.0.3276743 Update 3, Dynare 7.2 arm64, Apple M4 Mac mini, 2026-12-20; `./run_matlab.sh`, about 35 s of MATLAB;
MATLAB then crashes at exit with status 137: known, outputs complete). **No Julia test yet; these are its targets.** Every `.mod` ran unchanged in MATLAB Dynare (no inline MATLAB).
Models: `small2_common.inc` (`x = rho1 x(-1) + rho2 x(-2) + e`, `c = 0.5 x + 0.5 c(+1)`; steady state 0; `orig_maximum_lag = 2`, `maximum_lag = 1` because the second lag becomes an auxiliary variable),
fs2000 (`fs2000_common.inc`), SW2007 (`../sw2007/`), NKM (`../occbin_nkm/`). `run_matlab.sh` copies the other folders' inputs.

Files: `*.mod` (52), `make_fixtures.m`, `run_matlab.sh`, `../_common/fx.m`; inputs of `histval_file` written by the script from simple input numbers and kept: `hv_nodates.csv`, `hv_dates.csv`, `hv_two.csv`, `hv_missing.csv`, `hv.m`, `hv.mat`, `hv.xlsx` (x = 0.1 -0.2 0.3 -0.4 0.5; c = 0.01..0.05; e = 0 0.1 .. 0.4),
`nkm_histval_42.mat` (written by `smoother2histval(period=42, outfile=nkm_histval_42)` from `../occbin_nkm/nkm_pkf_smoother_histval_outfile.mod`);
outputs `fixtures_small.csv` (ragged rows, no header: `run,object,name,v1,...`, `%.17g`; 47 KB), `fixtures_small_info.csv` (`run,kind,name,value`: options, sizes, errors, warnings; 11 KB), `resid_output.txt` (text printed by `resid`, captured with `evalc`), `small_checks.txt`.

## 1. `resid` (manual: `resid; resid(non_zero);`; source `matlab/display_static_residuals.m`)

Algorithm: evaluates the static model at `oo_.steady_state` (the last `initval`/`endval` or the steady state already computed; if a steady-state file/`steady_state_model` exists it is evaluated first, `options_.steadystate_flag`) with `oo_.exo_steady_state`, `M_.params`; **only prints, stores nothing**
(with a return value `z = display_static_residuals(M_,options_,oo_)` gives the vector; fixture rows `resid_z`). Residuals with `|z| < options_.solve_tolf/100` print as 0.
Format (`resid_output.txt`): `Residuals of the static equations:` then one line `Equation number %u: %g` per equation (with equation names: `Equation number %u: %-<w>s: %14.6f`, name = `[name='..']` tag or the equation number),
`resid(non_zero)` prints only non-zero ones, or `All residuals are zero` when none. `resid` also ignores the equations' complementarity conditions (the text adds " (ignoring complementarity conditions)" when bounds exist). Fixtures: `resid_wrong` (initval x=1, c=0.3: residuals 0.3, -0.35), `resid_wrong_nz` (same with `non_zero`: same lines, both non-zero), `resid_ok` (steady state; `resid` prints zeros, `non_zero` prints "All residuals are zero"), `resid_wrong_partial` (tags: `ar2` residual 0, `forward` 0.15; `non_zero` prints only the second), `fs_resid` (fs2000 after `steady_state_model`: all printed as 0).
| Option | Default | Fixture |
|---|---|---|
| `non_zero` | off | `resid_wrong_nz`, `resid_ok`, `resid_wrong_partial`, `fs_resid` |
Surprise: the printed text is fixture-checked only as text (the test should compare `resid_z`, the numbers, not the formatting). The option `non_zero` sets `options_.steady.non_zero` **permanently** for the rest of the run (`resid_ok`, `resid_wrong_partial`, `fs_resid` call `resid` then `resid(non_zero)`; the info file records `steady_non_zero = 1` after them).

## 2. `dsample` (manual: `dsample INTEGER [INTEGER];`; `matlab/dsample.m`)

Only sets `options_.smpl = [first; last]` (`dsample n` → `[1; n]`, `dsample a b` → `[a; b]`; error "DSAMPLE: argument greater than number of periods" if above `options_.periods`; **`dsample;` without arguments is a syntax error in the preprocessor**
although `dsample.m` handles it). **`options_.smpl` is read only by `dyn2vec` and `rplot`** (`k = maximum_lag+smpl(1) : maximum_lag+smpl(2)`; nothing else in `matlab/`, in particular not `stoch_simul`'s output or `dynatype`/`dynasave`; only `dyn2vec` is fixture-tested, `rplot` only plots): after `dsample 10 20`, `dyn2vec(M_,oo_,options_,'x')` has 11 values, after `dsample 10`, 10 values.
Fixtures (`set_dynare_seed(3); stoch_simul(order=1, periods=50, drop=0, ...)` then dsample): `dsample_b` (`dsample 10`: smpl [1 10], dyn2vec 10 values), `dsample_c` (`10 20`: 11 values), `dsample_err` (`dsample 60`: error), `dsample_err2` (`10 60`: error); rows `options_.smpl`, `dyn2vec` and `endo_simul` (the full simulated x, 50 values; its shape is `3x50`: x, c, auxiliary lag).
Remark: `stoch_simul(periods=50)` without `drop=0` simulates nothing here (`drop` default 100 > 50: "STOCH_SIMUL error: The horizon of simulation is shorter than the number of observations to be dropped").

## 3. `set_dynare_seed` (manual lines `set_dynare_seed(INTEGER) | 'default' | 'clock' | 'reset' | ('ALGORITHM', INTEGER)`; `matlab/set_dynare_seed.m`, `set_dynare_seed_local_options.m`)

MATLAB (new stream interface): sets `options_.DynareRandomStreams = {algo, seed, global_stream}` and makes `RandStream(algo,'Seed',seed)` the global stream. `INTEGER`: algorithm `mt19937ar`, that seed. `'default'`: `mt19937ar`, seed 0 (also the state at the start of every Dynare run). `'clock'`: `mt19937ar`, seed `rem(floor(now*24*60*60), 2^32)` (not reproducible). `'reset'`: re-creates the stream with the last algorithm and seed (rewinds). `('ALGORITHM', INTEGER)`: any of `mcg16807, mlfg6331_64, mrg32k3a, mt19937ar, shr3cong, swb2712` (else the code prints the algorithm list and errors with a blank message, `seed_err_algo`).
Octave/old-interface branches differ (`twister`/`state`, only one argument); not covered.
Fixtures: after each `.mod` the script draws `randn(1,5)` then `rand(1,5)` from the global stream (rows `randn5`/`rand5`; **informational**: a Julia port will not reproduce MATLAB's `randn` stream; what a test can check is the recorded state `options_.DynareRandomStreams.algo/seed` in the info file, and the logic reset/default):
`seed_5`, `seed_12345`, `seed_default` (identical to `seed_none`, no call: difference 0), `seed_clock` (seed recorded, not reproducible), `seed_<algorithm>` with seed 7 for each of the six algorithms (every first value differs; `seed_mt19937ar` differs from `seed_default`: max difference 1.87),
`seed_after_reset` (`set_dynare_seed(5)`, `stoch_simul(periods=20)`, `set_dynare_seed('reset')`: the draws afterwards **equal** those of `seed_5`, difference 0), `seed_5_sim` and `seed_mrg32k3a_sim` (simulation after the call: the simulated shock is `stderr * randn` taken in period order from the global stream, e.g. `exo_simul(1) = 0.01 * (-0.343003...)` = the first `randn` of seed 5; `endo_simul`, `exo_simul` recorded).
| Form | Default | Fixture |
|---|---|---|
| `set_dynare_seed(n)` | none (stream seed 0 at start) | `seed_5`, `seed_12345` |
| `'default'`, `'clock'`, `'reset'` | | `seed_default`, `seed_clock` (info only), `seed_after_reset` |
| `('ALGORITHM', n)` | | six algorithms; bad name: error |

## 4. `histval` (manual; the preprocessor 7.2 builds `M_.histval_dseries` then `M_.endo_histval`, `M_.exo_histval`)

Stored: `M_.histval_dseries` (a dseries of all original endogenous, auxiliary-lag and exogenous variables from period `-orig_maximum_lag_with_diffs_expanded+1` to 0, zeros then the specified values), then
`M_.endo_histval = histval_dseries{M_.endo_names}(1-M_.maximum_lag:0)'` (**`endo_nbr x maximum_lag`, where `maximum_lag` counts auxiliary variables: `x(-2)` becomes `AUX_ENDO_LAG_0_1` with `maximum_lag = 1`**, so a model with two lags has a one-column histval whose auxiliary row holds `x(-1)`), NaN → 0, and `M_.exo_histval` likewise.
Values for variables **not** specified are 0 in levels (not the steady state); values for controls are **stored** (`hv_c` has `c = 5` in `M_.endo_histval`) but have no effect on the forecast (equal to `hv_a`). Fixtures: `hv_a` (`x(0)=-1, x(-1)=0.2`: endo_histval x=-1, aux=0.2; `forecast` Mean x = -0.46, -0.43, ...),
`hv_b` (only `x(0)`: aux = 0), `hv_c` (adds `c(0)=5`), `hv_expr` (`x(-1)=2*rho1; x(0)=-rho2`: expressions with parameters), `hv_none` (no histval: forecast at the steady state 0), `hv_sim` (`set_dynare_seed(3)`, `stoch_simul(periods=6, drop=0)`: simulation starts from the histval point; `endo_simul`, `exo_simul` recorded), `hv_pf` (perfect foresight: `histval` for the lags, `initval` terminal, shocks `periods 1:2; values 0.1`: `oo_.endo_simul(:,1)` holds the histval value -1; terminal 0; `exo_simul` recorded).
`loglinear` (values unlogged, logged inside) and `ramsey_model` are only documented.

## 5. `histval_file` (manual; `matlab/histvalf.m`, `matlab/histvalf_initvalf.m`)

Reads a dseries file (`datafile=` or deprecated `filename=` with a warning; `.m`, `.mat`, `.xls/.xlsx`, `.csv`; `series=` an existing dseries; extension omitted: `.m`, `.mat`, `.xls`, `.xlsx` are tried in this order), requires **every endogenous (original) and exogenous variable** (error "some variables are missing"; auxiliary-lag series are rebuilt by `dynamic_set_auxiliary_series`),
selects `orig_maximum_lag` consecutive observations (default the first ones; `first_obs`, `last_obs`, `first_simulation_period` as observation numbers or dates; `first_simulation_period = first_obs + orig_maximum_lag`; `last_obs - first_obs + 1` must equal `orig_maximum_lag`), then `M_.endo_histval = series{M_.endo_names}.data(k:end,:)'` (the last `maximum_lag` of those rows), same for `exo_histval`/`exo_det_histval`.
Fixtures (data `x = 0.1 -0.2 0.3 -0.4 0.5`, two lags; the selected observations 3 and 4 give `endo_histval x = -0.4`, aux `= 0.3`, `exo_histval e = 0.3` (the last observation)): `hvf_csv_nodates`, `hvf_csv_dates` (first column dates), `hvf_m`, `hvf_mat`, `hvf_xlsx` (all equal to `hvf_csv_nodates`: max difference 0), `hvf_first_sim` (`first_simulation_period=5` = `first_obs=3`; equal), `hvf_last_obs` (`first_obs=2, last_obs=3`: x = 0.3, aux = -0.2), `hvf_two_rows` (2-row file, no options), `hvf_no_first_obs` (5-row file, no `first_obs`: **no error**: the first two observations are used, same as `hvf_two_rows`),
`hvf_filename` (deprecated `filename=`: works, warning "option FILENAME is deprecated"), `hvf_pf` (perfect foresight afterwards), `hvf_nkm` (NKM, one lag: the dseries `.mat` from `smoother2histval`, `endo_histval` 24x1, `exo_histval` 3x1), errors `hvf_err_missing` ("some variables are missing"), `hvf_err_first_obs` ("first_obs = 9 is larger than the number of observations in the data file (5)").
| Option | Default | Fixture |
|---|---|---|
| `datafile` / `filename` | | all (`filename` deprecated: `hvf_filename`) |
| `first_obs` | first observation | 3, 2, omitted |
| `first_simulation_period` | | `hvf_first_sim` |
| `last_obs` | | `hvf_last_obs` (the manual says it is an observation number or a date; only numbers tested) |
| `series=` (dseries in the workspace), dates as `first_obs`, `nobs` (not valid for histval_file) | | not covered (needs MATLAB workspace objects) |
Note: `.xlsx` works with MATLAB `writetable`/`dseries`; with the first column holding dates `2000Q1...` (`hvf_csv_dates`) the dates are read, not data.

## 6. `estimated_params_bounds`, `estimated_params_remove` (manual; preprocessor output `estim_params_` edits)

The preprocessor emits, per line, `tmp1 = find(estim_params_.param_vals(:,1)==<param index>); estim_params_.param_vals(tmp1,3) = LB; ...(:,4) = UB` (for `stderr`: `var_exo`, for `corr`: `corrx`/`corrn`; `skew` likewise); an unknown parameter errors. For `_remove` the row is deleted (error `estimated_params_remove: parameter <p> is not estimated.` when absent, e.g. removing twice: `ep_fs_err_remove`).
`estim_params_.param_vals` rows are `[index, initial value, LB, UB, shape code, p1, p2, p3, p4, jscale]` (NaN where unset; `LB/UB = -Inf/Inf` if no bounds given), `var_exo` the same for `stderr`. Estimation then intersects them with the prior support (`prior_bounds` ∩ these bounds, as in `eval_point.m` of `../sw2007`).
Fixtures: fs2000 (nine estimated parameters, start values = prior means since the block gives none): `ep_fs_base` (nothing; **`point` log prior 32.2149803, minus log posterior kernel -1019.352** at the start values), `ep_fs_bounds` (`alp 0.2..0.5`, `bet 0.98..0.999`, `stderr e_a 0.01..0.1`), `ep_fs_remove` (removes `del` and `stderr e_m`: 7 estimated), `ep_fs_both` (bounds on `alp`, `del`, then removes `del` and `rho`: `bayestopt_.name` = e_a e_m alp bet gam mst psi; the row for `alp` keeps 0.2/0.5; log prior 25.807, minus log posterior kernel -1101.513), `ep_fs_err_remove` (error);
SW2007 (36 estimated: 7 shocks + 29 parameters; the block has start values and bounds): `ep_sw_base` (minus log posterior kernel 2166.753, log prior -30.355 at the start values), `ep_sw_bounds_remove` (bounds `crhoa 0.5..0.99`, `stderr ea 0.05..1`, `czcap 0.01..0.5`, removes `crhob`, `stderr eg`: 6 + 28 estimated, log prior -26.948, minus log posterior kernel 1806.263).
Recorded per run: all rows of `estim_params_.{var_exo, param_vals}` (empty fields listed in the info file), the counts `[nvx nvn np ncx ncn]`, `bayestopt_.{lb, ub, p1..p7, pshape, jscale}` (all in the estimation's parameter order: shocks first, then parameters), the names, the starting point (`set_prior`'s xparam1), `log_prior` (`priordens`), minus log posterior kernel (`dsge_likelihood`, bounds as in `eval_point.m`), prior bounds used. `estimation(mode_compute=0, mh_replic=0, nograph, consider_all_endogenous)` without a mode file: no `oo_.posterior.optimization` in 7.2 (the fixture evaluates the point itself).
Surprises: (a) `estimated_params_bounds` changes bounds of rows already declared with bounds in the SW block (SW's own bounds are overwritten); (b) removing a parameter changes the parameter order in `bayestopt_` (rows are deleted, indices of the others are unchanged: see `param_vals(:,1)`); (c) removed parameters keep their calibrated value from the `.mod`; for SW three parameters have no value before the steady state (`ccs, cinvs, crdpi`: warning `Dynare:ParameterCalibration:NaNValues`, harmless as they are set in the steady-state file).

## 7. `smoother2histval` after an MCMC on a model with an auxiliary variable (added 2026-12-21)

`PYDYNARE_TRIAGE.md` #266. `s2h_common.inc` (written for this folder): `w` with a lag of 2 (one auxiliary
variable, `AUX_ENDO_LAG_0_1` = `w(-1)`), `z`, both observed, two shocks, no measurement error; the steady state
(`w = m = 2`, `z = c = 1`) does not depend on the estimated parameters (`rho1`, `rho2`, two standard
deviations). `make_s2h_fixtures.m` (`./run_matlab.sh make_s2h_fixtures`, about 1 minute; MATLAB R2026a,
Dynare 7.2 arm64, Apple M4, 2026-12-21) simulates 120 periods (`s2h_simulate.mod`, `set_dynare_seed(7)`) into
`s2h_data.csv`, then runs `s2h_mcmc.mod` (`mode_compute=4`, `mh_replic=300`, `smoother`,
`consider_all_endogenous`, then `smoother2histval;`) and `s2h_mode.mod` (the same without MCMC: the classical
smoother at the mode). `fixtures_s2h.csv`: `M_.endo_histval`, `oo_.steady_state`, the last value of each
smoothed variable, whether smoother2histval warned.

MATLAB: after the MCMC, `oo_.SmoothedVariables.Mean` has `w` and `z` only (`prior_posterior_statistics.m:118-120`:
`options_.varlist`, set to the original endogenous variables by `consider_all_endogenous`; without that option
and without a variable list MATLAB asks interactively), so `smoother2histval` warns and leaves the auxiliary
variable at its steady state (2); after the classical smoother it copies the auxiliary variable's smoothed
value (1.857). Dynare.jl copied the posterior smoother's value of the auxiliary variable; it now keeps the
variables of MATLAB's posterior smoother (the estimation's variable list, else the original endogenous
variables) and warns as MATLAB. The comparison does not depend on the draws nor on the mode: `w` and `z` are
observed without error, so their smoothed values and the auxiliary variable's (`w` in the period before) are
the data in every draw and at every parameter point, and the steady state is fixed; every entry of
`M_.endo_histval` is compared at 1e-9 (Dynare.jl before the change: the auxiliary variable at 1.857 after the
MCMC, MATLAB 2).

## Not covered / unverified

`resid` with complementarity conditions, `loglinear` histval, Ramsey histval, `series=` for `histval_file`, `estimated_params_bounds` for `corr`/`skew`, Octave/old-interface branches of `set_dynare_seed`, the `shocks`-style `stderr` bounds when the parameter has a prior bound narrower than the given one (intersection is the code's rule: see `prior_bounds_lb_ub_used`).
No Julia comparison made.
