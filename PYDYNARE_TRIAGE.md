# pydynare's DYNARE_BUGS.md against Dynare.jl: triage (2026-12-21)

Read-only triage of the entries of `DYNARE_BUGS.md` (pydynare clone, about 490 entries) in the areas Dynare.jl
has ported. For each entry: does it affect MATLAB Dynare 7.2 (read in `/Applications/Dynare/7.2-arm64/matlab/`,
and in the string table of the 7.2 preprocessor binary for generated driver code); can the trigger be reached in
Dynare.jl (branch `occbin-smoother`, commit `5b79c1f`); what Dynare.jl does there (file:line); and is it covered
by a parity test. **Nothing was run** (no MATLAB, no Julia, no pydynare code, no preprocessor). Every class comes
from reading code. "Inferred" marks a conclusion that needs a run to confirm.

How the work was split: I read the OccBin section line by line on both sides (MATLAB and Julia). Three
subagents did the other areas: A (estimation, MCMC, csminwel/newrat, Kalman), B (shock decompositions,
smoother2histval, histval/initval_file, perfect-foresight preprocessor, controlled paths, ParU/PARDISO, extended
path, lmmcp, dynare_solve) and C (forecasts, k-order, order >= 2, cycle reduction, preprocessor coverage and
lexer tokens, Dynare's failing tests, and other stoch_simul/steady/check/resid entries). Their tables are below,
merged and deduplicated: 46 and 870 are kept from B, 983 from A. I re-read the code behind the subagent findings
that rank highest:
- #34: `src/distributions/distribution_parameters.jl:75`, called live from `src/estimation/priors.jl:559`.
  Dynare.jl solves `σ² + μ²(1 + Γ(1+2/x)/Γ(1+1/x)²) = 0`, which is positive everywhere. MATLAB's
  `distributions/weibull_specification.m:53-59` solves `log Γ(1+2/k) - 2 log Γ(1+1/k) - log(1+σ²/μ²) = 0`.
- #985: `src/estimation/likelihood.jl:215-223` sets only the diagonal of `Sigma_e`, and
  `src/initialization.jl:902-920` turns a `corr` into a covariance once, when the `shocks` block is read.
- #960: `src/stoch_simul.jl:160` (`all(iszero, F[2]) && return G`).
- #230: `src/perfectforesight/deterministic_simulation.jl:742-744`.
- #21b: both sides (OccBin section).
- #863: the jll's template writes `"lower_bound": ` without a quote for `estimated_params_bounds`, and with one
  for `estimated_params`.

Everything else in A's, B's and C's tables is their reading, not re-checked by me.

Classes: **same as MATLAB** (the port reproduces MATLAB's buggy result), **intended** (the port does what was
meant, so it differs from MATLAB), **error** (the port raises an error there), **not reachable** (the trigger
can't be reached in Dynare.jl; options that raise "not supported yet" count here), **unknown**, **other**.

## Totals (180 rows)

| Dynare.jl class | OccBin (mine) | OccBin-related, filed elsewhere (mine) | A | B | C | total |
|---|---|---|---|---|---|---|
| same as MATLAB | 0 | 0 | 6 | 7 | 1 | **14** |
| intended | 2 | 0 | 8 | 7 | 13 | **30** |
| error | 1 | 1 | 4 | 3 | 11 | **20** |
| not reachable | 10 | 2 | 34 | 42 | 20 | **108** |
| unknown | 0 | 1 | 1 | 2 | 2 | **6** |
| other | 0 | 0 | 0 | 1 (230) | 0 | **1** |
| n/a (retracted entry) | 1 (73) | 0 | 0 | 0 | 0 | **1** |

Affects MATLAB 7.2 (counted from the rows as written): **yes 105**, **no 45** (6.4-only, 6.5-only,
Octave-specific, retracted), **unconfirmed 30** (mostly C++ in the MEX files or in the preprocessor, and Dynare
test files that were not run).

Order of the file: the tables (OccBin first, then A, B, C), then "Worth acting on", then the uncovered case
families. In A's, B's and C's tables, "see Worth acting on" replaces the subagents' own candidate numbers.


## OccBin (`+occbin`), read on both sides by me

MATLAB paths are under `/Applications/Dynare/7.2-arm64/matlab/`. Julia paths are under `src/occbin/` unless
another path is given. One fact frames these rows. Dynare.jl's OccBin likelihood options are fixed at MATLAB's
defaults (`OccbinLikelihoodOptions`, `pkf.jl:28-33`, and the `simul` settings at `pkf.jl:494-503`). Any
`occbin_setup` option outside the ported list raises "not supported yet" (`occbin.jl:64-81`). A native line such
as `options_.occbin.likelihood.IF_likelihood = true;` is rejected as "Unrecognized statement native"
(`src/DynareParser.jl:314-326`).

| # | title (one line) | affects MATLAB 7.2 | reachable in Dynare.jl | Dynare.jl behaviour (class + file:line) | parity test | note |
|---|---|---|---|---|---|---|
| 67 | `check_ahead_periods > max_check_ahead_periods`: undefined `simul` | yes: `+occbin/solver.m:77-81` (`disp(['occbin::options::' simul ...])`; there is no `simul.m` in 7.2) | no: `simul_max_check_ahead_periods` raises "not supported yet" (`occbin.jl:78-79`, only `simul_periods`/`simul_check_ahead_periods` are ported, `:64-66`). The field exists (`types.jl:35`, Inf) | **not reachable** | none | When ported, reset the option and print the message as intended. |
| 68 | `unpack_simulations` names the shocks by order | yes in the code (`+occbin/unpack_simulations.m:36-37`: `M_.exo_names{i}` where `exo_names{exo_pos(i)}` is meant; `exo_pos = find(shock_index)` from `+occbin/setup.m:53-61`). **But it is dead code in 7.2:** the preprocessor writes `[oo_.dr, oo_.occbin.simul]= occbin.solver(...)` for `occbin_solver` and never calls `unpack_simulations` (no string in the 7.2 binary; no caller in `matlab/`). So it can't be reached from a `.mod` command in 7.2 | no: Dynare.jl has no `oo_.occbin.exo`/`endo_piecewise` name maps | **not reachable**. Dynare.jl stores the positional data, correctly: `exo_pos` and the shock matrix (`occbin.jl:144-151`, as `setup.m:53-61`; `OccbinSimulResults`, `occbin.jl:202`, `types.jl:124-131`) | `test/parity/occbin_solver` (`nkm_solver`: `exo_pos` = `epsg`, `epss`, which are not the first two shocks, exact) | If an accessor by name is ever added, use `exo_pos`. |
| 69 | `occbin_graph`'s error names a variable instead of the shock | yes: `+occbin/graph.m:72` (`var_list{i_var_exo(ii)}`) | no: `occbin_graph` is `missing` (`PORTING_STATUS.md`, command table) | **not reachable** | none | |
| 70 | `max_check_ahead_periods` with two constraints: nonconformant | no (6.5 only; 7.2 fixed it) | no (option not ported) | **not reachable** | none | |
| 71 | OccBin figures ignore `nograph` | yes in the code (`+occbin/DSGE_smoother.m:608`: `if options_.occbin.smoother.plot`, default true, never tests `nograph`). The failure is Octave's headless graphics; MATLAB just draws | no: Dynare.jl draws no OccBin figures, and `smoother_plot` raises (`occbin.jl:98-99`) | **not reachable** | none | |
| 73 | (retracted) `ndim` undefined in 6.5's `check_regimes` | no (retracted by pydynare) | - | n/a | - | |
| 74 | `kalman_update_algo_1` returns before setting `etahat`, `alphahat`, `V` | yes: `+occbin/kalman_update_algo_1.m:105-117` (errors 325/326 on the **first** period of the window return before `etahat`, `alphahat` and `V` are assigned). The 15-output calls in `kalman_update_engine.m:82,97,112,211,...` then stop MATLAB with "Output argument ... not assigned". The same checks in the local `occbin_kalman_update0` (`:390-401`) return with every output set. **Reachability in MATLAB (inferred):** in the likelihood loop the first-period F is the previous period's F, built from `P1x(:,:,2)` of the accepted update, which already passed the same NaN and rank tests (`missing_observations_kalman_filter.m:369-378`). At t = 1 the first period is empty (`data_index0{1}=[]`). So the path looks hard to reach from `estimation` | the same code path exists (`pkf.jl:210-218`) | **intended**: `occbin_pkf_failed(m, 325/326, ...)` returns a failed update (`pkf.jl:217-218`), and the engine goes on to the next guess, then the brute-force guesses (`pkf.jl:370-428`), as MATLAB's engine would if algo_1 returned its outputs | `test/parity/occbin_nkm`, `occbin_pkf_me`, `occbin_pkf_missing` (none reaches 325/326 in the first period, as far as their READMEs say) | No action. |
| 75 | IF_likelihood drops the wrong shocks | yes: `+occbin/kalman_update_algo_1.m:457-458`. `ishocks(find(etahat(ishocks,t)==0))=false` takes positions within the selected subset as positions among all shocks, so `Gmat1`, `log det Q(ishocks,ishocks)` and the quadratic form (`:459-464`) use the wrong shocks when a zero smoothed shock follows an unselected one. **Only reachable natively** in 7.2: `options_.occbin.likelihood.IF_likelihood` (default false, `set_default_options.m:100`) is not copied by `occbin.setup` (`setup.m:44-51`), so there is no `occbin_setup` option for it. The IVF likelihood (`likelihood_inversion_filter`, `IVF_posterior.m`) is a different code path without this selection | no: Dynare.jl's `occbin_kalman_update0!` has no IF_likelihood branch; it always uses the Gaussian term `log det F + v'F⁻¹v` (`pkf.jl:81-86`), MATLAB's default branch (`kalman_update_algo_1.m:403-416`, `rescale_prediction_error_covariance` false) | **not reachable** | none | If ever ported, write `sel = findall(ishocks); ishocks[sel[etahat[sel, 2] .== 0]] .= false` and record the difference from MATLAB. |
| 76 | k-step OccBin smoother with `smoother_redux`: undefined `steady_state` | yes: `kalman/DsgeSmoother.m:653` (`occbin.solver(M_,options_,dr,steady_state,...)`; the argument is `endo_steady_state`, and there is no `steady_state.m` in 7.2, so MATLAB stops with an undefined-variable error). Reached when the k-step simulation of period k fails (`:625-631`), `k > tstart` (`tstart = 1` with the OccBin smoother, `:584-590`), and the regime is known (always, since `regimes_` covers the sample). No try/catch around the smoother in `dynare_estimation_1.m` (its only `try` is at `:163`, the initial checks) | yes: OccBin PKF smoother with `smoother_redux` (any `nk`; `filter_step_ahead` defaults to 1) | **error**, with one difference. `occbin_redux_reconstruct` throws `OccbinUnsupportedError("... the k-step ahead simulation failed in period k (MATLAB's error 327)")` (`smoother.jl:1041-1043`). In `calib_smoother` (try/finally, no catch, `src/calib_smoother.jl:511-558`) and in `estimation(smoother, ...)` it propagates, so Dynare.jl stops as MATLAB does, with a clearer message. **In `estimation` without the `smoother` option, Dynare.jl catches it, logs "no OccBin smoother results" and goes on (`src/estimation/estimation.jl:660-665`), while MATLAB stops.** MATLAB's intended retry repeats the first attempt (same regime, same `endo_init`), so the outcome is the same | `test/parity/occbin_nkm` (`nkm_pkf_smoother_redux.mod`, `filter_step_ahead=[1:8]`: success path only) | The comment at `smoother.jl:1041` ("MATLAB retries ... then stops with error 327") describes MATLAB's intent, not 7.2's behaviour. Low priority: a failure path. |
| 77 | k-step OccBin smoother's error 327 is lost | yes: `kalman/DsgeSmoother.m:671` sets a local `oo_` and returns, so the caller gets the outputs computed so far | no: in Dynare.jl the regime of every period is always known (`aK_regimes`), so the "regime unknown" path doesn't exist. Any failure throws (row 76) | **not reachable** | none | |
| 78 | `IVF_posterior` sizes its initial shocks by `sum(err_index)` | yes: `+occbin/IVF_posterior.m:112`. No effect on results: `IVF_core.m:49-50` reads only `filtered_errs_init(this_period, inan)` with `inan` of length n_obs, and `sum(err_index) >= numel(err_index)` | yes (`likelihood_inversion_filter`) | **intended** (no visible difference): each period's solve starts from `zeros(length(inan))` (`ivf.jl:235`) | `test/parity/occbin_ivf` | Related, unlisted: `IVF_posterior.m:124` stores the shocks in the rows `diag(M_.Sigma_e)~=0`, not `err_index`. That matters only with a user `IVF_shock_observable_mapping` (native only). Dynare.jl supports only the default mapping (`ivf.jl:180-185`). |
| 79 | `occbin.irf` stores only IRFs with a positive sign; calls an undefined `skip` | yes in the code (`+occbin/irf.m:97-118`: `skip` at `:111`, `if ismember('pos',shocksigns)` at `:118`). No caller in `matlab/`, no string in the 7.2 preprocessor: native code only | no (no OccBin IRFs in Dynare.jl) | **not reachable** | none | |
| 865 | `findmin`'s nested cost function calls itself under Octave | no (Octave-specific, inferred): `+occbin/findmin.m:52-59`. A package-qualified call `occbin.cost_function(...)` resolves to the package function in MATLAB; Octave resolves it to the nested function of the same name. Also unreachable with default options: the loss-function guess runs only with `loss_function_regime_guess` (default false) or in the first `number_of_initial_periods_with_extra_regime_guess` periods (default 0, `kalman_update_engine.m:146-153`) | no: neither option is ported. Dynare.jl's engine matches MATLAB's defaults (`pkf.jl:379-389`, no extra guess) | **not reachable** | none | |
| 991 | PKF likelihood without `restrict_state_space`: one output too many | no (6.5 only): 7.2's `estimation/dsge_likelihood.m:118-129` asks for 11 outputs, as `+occbin/dynare_resolve.m:1` returns | no: `restrict_state_space` is not an option in Dynare.jl (the restricted state vector is always used, `pkf.jl:482-483`) | **not reachable** | none | |


### OccBin-related entries filed in other sections

The full list was grepped for `occbin|IVF|inversion|piecewise`, plus the newrat fallback that the IVF objective
reaches. These already have rows elsewhere:
- **21b** (A's optimizer table: newrat's diagonal-Hessian fallback). It is reached by the IVF objective, which
  has no per-period contributions, so `hhg` is empty or `nothing`. Re-checked on both sides:
  - MATLAB `optimization/newrat.m:219-223` calls `csminit1` with `ihh = diag(1./diag([]))`, an empty `H0`, which
    fails at `csminit1.m:80` (`dx = -H0*g`).
  - Dynare.jl `src/estimation/newrat.jl:653-655` calls `diag(nothing)`, which is a `MethodError`.
  - Both stop whenever an iteration improves by less than `ftol` with `flagit = 0`. So an IVF estimation with
    newrat (the default `mode_compute`) can crash near convergence on both sides.
  - Not settled by reading: whether MATLAB's full IVF `estimation(mode_compute=5)` on NKM reaches this branch.
    `test/parity/newrat` replays only the first two iterations.
- **970** (A's MCMC table): TaRB with the IVF. Not reachable.
- **267-270** (C's lexer-token table): OccBin likelihood options that the 7.2 grammar can't read. Not reachable.
- **1018** (C's other entries): persistent state of `occbin.solver` and the solve functions across runs. Dynare.jl
  keeps no such state: `occbin_solve` recomputes the solution on every call (`src/occbin/occbin.jl:171-183`).
- **308, 309, 314** (B's shock-decomposition table): OccBin shock decompositions. Not reachable.

These entries had no row; they are added here:

| # | title (one line) | affects MATLAB 7.2 | reachable in Dynare.jl | Dynare.jl behaviour (class + file:line) | parity test | note |
|---|---|---|---|---|---|---|
| 418 | `corr` of measurement errors with an unobserved variable is taken as a variance (silently wrong numbers) | yes: `estimation/set_prior.m:156-159` stores `[obsi1, obsi2]` with `obsi2` empty. The downstream `H(k,k)` scaling is pydynare's reading, not re-checked | yes (`corr y_obs, y, ...;` in `estimated_params` with `y` not in `varobs`) | **error** (inferred, not run): `findfirst` gives `nothing` for the unobserved variable, and `push!(parameters.index, Pair(k1, nothing))` (`src/estimation/priors.jl:392-396`) can't convert to `Vector{Union{Int,Pair{Int,Int}}}` (`src/dynare_containers.jl:927`). That is a bare `MethodError` when `estimated_params` is read | none | Better than MATLAB's silent result. Turn it into a clear error naming the variable. |
| 608 | A second `occbin_constraints` block writes freed memory to the JSON | unconfirmed (preprocessor C++; undefined behaviour) | yes, if the jll has the same code (unknown) | **unknown**: `occbin_constraints!` replaces the constraints with each block (`src/occbin/occbin.jl:12-36`), so the last block wins, as in MATLAB. But the first block's JSON may be garbage or invalid before then | none | *Experiment:* run the jll on a model with two blocks and parse the JSON. |
| 1015 | OccBin smoother's TeX loader lacks its closing line | yes: `+occbin/DSGE_smoother.m:613-656` (no `End Of TeX file`) | no (no TeX output, no OccBin plots) | **not reachable** | none | |
| 1016 | OccBin particle filter's QQ loader never finished under Octave | no (Octave-specific: `+occbin/+ppf/graphs.m:293` `if isoctave`) | no (no particle filter) | **not reachable** | none | |


## Subagent A: DSGE estimation, MCMC, csminwel/newrat, Kalman filter options


Read-only triage of pydynare's DYNARE_BUGS.md entries (sections 05, 06, 07 and 35) against
MATLAB Dynare 7.2 (`/Applications/Dynare/7.2-arm64/matlab/`, written `M:` below) and Dynare.jl
(`/Users/hiro/GitHub/Dynare.jl/src/`, written `J:`; checkout at `5b79c1f`). KalmanFilterTools is
read at the pinned `da29db9` (`KFT:`). Nothing was run: every Dynare.jl class comes from reading
the code. "Inferred" marks a conclusion that would need a run to confirm.

Estimation options that Dynare.jl does not know raise "estimation: option X is not supported yet"
(`J:estimation/estimation.jl:215-222`, the table `ESTIMATION_OPTIONS` at `:118-182`). Options in
that group used below: `prior_trunc`, `posterior_sampling_method`, `posterior_sampler_options`,
`mh_initialize_from_previous_mcmc`, `raftery_lewis_diagnostics`, `analytic_derivation`,
`cova_compute`, `lyapunov`, `heteroskedastic_filter`, `conditional_likelihood`, and the
skewed-filter options. Dynare.jl has no `parallel` option: its chains run on Julia threads.
`J:estimation/estimated_parameters.jl` is not included by the package (dead file). The live
parser is `J:estimation/priors.jl:370-433`.

Class rule used here (from the brief): a trigger that Dynare.jl refuses with "... is not
supported yet" is **not reachable**, even where MATLAB runs it. **error** is kept for a trigger
that Dynare.jl accepts and that then fails, or that it refuses on purpose with a message
describing the problem.

### A: DSGE estimation

| # | title (one line) | affects MATLAB 7.2 | reachable in Dynare.jl | Dynare.jl behaviour (class + file:line) | parity test | note |
|---|---|---|---|---|---|---|
| 15 | Calibrated ME covariances compared with wrong indices | no (6.5 only): 7.2 maps `corrn` through `varobs_id` (`M:estimation/check_for_calibrated_covariances.m:71-72`) | yes (`corr` of two observables in `estimated_params`) | **same as MATLAB** (7.2): `EstCorrMeasurement` is indexed by position in `varobs` (`J:estimation/priors.jl:392-396`); `set_covariance!` rebuilds that one entry from the current variances (`J:estimation/likelihood.jl:245-262`), and other calibrated ME covariances stay | none | 7.2 also keeps every calibrated ME covariance fixed (`M:...check_for_calibrated_covariances.m:85-88`, outside any `if`), as Dynare.jl does. |
| 16 | Truncated Weibull prior bounds swap shape and scale | no (6.5 only): 7.2 calls `wblinv(p, p7, p6)` = (scale, shape) (`M:estimation/prior_bounds.m:97-98`; `M:missing/stats/wblinv.m:1`; p6 = shape, p7 = scale, `M:estimation/set_prior.m:327`) | no: `prior_trunc` raises "not supported yet"; bounds are the prior's support (`J:estimation/priors.jl:436-466`) | **not reachable** | none | Also see #34: Weibull priors probably do not work in Dynare.jl at all (inferred, not run). |
| 34 | Weibull prior with small CV: negative shape | **unconfirmed**: the code is as described (`M:distributions/weibull_specification.m:58-59`, `fminbnd` on [1e-9,100], then `fzero` from kstar), but the negative root was seen with Octave's `fzero`; MATLAB's `fzero` bracket search was not checked | yes (any `weibull_pdf` prior) | **error** (inferred, not run), and for **every** Weibull prior, not only small CV. `J:distributions/distribution_parameters.jl:74-78` solves `σ2 + μ²(1 + Γ(1+2/x)/Γ(1+1/x)²) = 0`, which has a sign error: the right equation is `σ2 + μ² − μ²Γ(1+2/x)/Γ(1+1/x)²`. As written f is > 0 on (0,100] (NaN at 0), so `find_zero(f, (0,100))` has no bracket. Roots 3.0.16 then throws `ArgumentError` (`isbracket` is false with NaN: `~/.julia/packages/Roots/3PJBw/src/Bracketing/bracketing.jl:70-71`, called from `bisection.jl:50`). Called from `J:estimation/priors.jl:556-561` when the `estimated_params` block is parsed. | none | Two more defects: `J:estimation/priors.jl:173` (the `prior!` Julia API) passes `stdev` where the function expects a variance; the lower bound `p3` is not subtracted (non-NaN `p3`/`p4` raise an error anyway, `priors.jl:454-457`). See Worth acting on. |
| 17 | Univariate filter / missing-obs filter: P not symmetrised | no (6.5 only): 7.2 symmetrises (`M:kalman/likelihood/univariate_kalman_filter.m:175,208`; `M:kalman/likelihood/missing_observations_kalman_filter.m:76`) | yes (`kalman_algo` 2/4; missing observations) | **same as MATLAB** for the univariate filter: `KFT:src/dynare_likelihood.jl:167,179` (`P = (P + P')/2`). The multivariate filter with missing observations (`J:estimation/likelihood.jl:519-522`, then `KFT:src/kalman_likelihood.jl:141ff`) does not symmetrise the initial P (no such line found): differences at most in the last digits | `test/parity/likelihood_filters` (`fs_lf_missing*`, `tr_lf_missing`, kalman_algo 0-4) | Within the tests' tolerances. No action. |
| 59 | Recursive estimation plots forecasts under `nograph` | yes, the code (`M:estimation/dynare_estimation.m:112` does not test `nograph`). The failure itself is Octave without a display; MATLAB just draws the figures. | no: `nobs`/`first_obs` ranges raise "(recursive estimation) is not supported yet" (`J:estimation/estimation.jl:224-227`) | **not reachable** (MATLAB runs it) | none | |
| 842 | `dynare_estimation_init` debug report prints undefined `message` | yes, the code (`M:estimation/dynare_estimation_init.m:516-529`: `message` is set only inside `if ~isempty(plist)`). Symptom under MATLAB unconfirmed: there `message` resolves to MATLAB's built-in function `message`, so the error differs from Octave's | no (Dynare.jl has no `debug` report) | **not reachable** | none | |
| 985 | Calibrated shock covariance dropped when no `corr` is estimated | yes: `M:estimation/check_for_calibrated_covariances.m:44-63` records calibrated covariances only inside `if estim_params_.ncx`; `M:set_all_parameters.m:122-124` rebuilds `Sigma_e` from `Correlation_matrix`. That the preprocessor sets `Correlation_matrix` only for `corr` statements (not covariance ones) is **inferred** from the binary's string table (`writeCovarOrCorrShock`, `M_.Sigma_e(`, `*sqrt(`, `M_.Correlation_matrix = eye(`); no generated driver was read | yes | **intended**: Dynare.jl has no `Correlation_matrix`. The `shocks` block writes covariances into `Sigma_e` (`J:initialization.jl:874-920`), and `EstSDShock` sets only the diagonal (`J:estimation/likelihood.jl:215-223`), so the calibrated covariance is kept: MATLAB's intent when `ncx > 0` | none | See Worth acting on, with its mirror image: a calibrated `corr e,u = r` (MATLAB keeps the correlation and rescales the covariance, `set_all_parameters.m:122-123`) is frozen as a covariance by Dynare.jl (`J:initialization.jl:902-920`), so the two differ whenever that shock's stderr is estimated. |

### A: MCMC (`posterior_sampler`, posterior statistics)

| # | title (one line) | affects MATLAB 7.2 | reachable in Dynare.jl | Dynare.jl behaviour (class + file:line) | parity test | note |
|---|---|---|---|---|---|---|
| 61 | Mode outside prior bounds: undefined `M_` in the message | yes (`M:utilities/estimation/set_mcmc_prior_bounds.m:40`: `M_`, `estim_params_` are not arguments; it also passes `ii`, not `outside_bound_pars(ii)`) | partly: `prior_trunc` is not supported and the MCMC bounds are the support, so only a `mode_file` point outside the support triggers it | **intended**: error that names the parameters (`J:estimation/mcmc.jl:702-703`; one chain: `:107`) | none | |
| 62 | Posterior point forecasts without shocks | no (6.4 only): `M:estimation/prior_posterior_statistics_core.m:449` passes `true` | yes | **same as MATLAB**: `point_forecast` draws shocks for each draw (`J:estimation/posterior_smoother.jl:58-62` docstring, `PosteriorSmootherResults`) | `test/parity/mcmc_options` (`PointForecast` within 1.1e-13) | |
| 63 | Several chains: posterior objects from a random subsample | yes (`M:estimation/prior_posterior_statistics.m:205-207` compares with the 3rd output of `M:estimation/set_number_of_subdraws.m`, per chain, `:38`; the check at `:42` multiplies by `Nblck` twice) | yes | **same as MATLAB** (on purpose): `J:estimation/posterior_analysis.jl:13-30,73-75`, `J:estimation/posterior_smoother.jl:369-377`; recorded in PORTING_STATUS "MCMC options, MATLAB's code against its manual" | `test/parity/mcmc_options` | The draws with replacement use Julia's global RNG, so they are not MATLAB's draws. |
| 64 | `FilteredVariablesKStepAheadVariances` holds the means | yes (`M:estimation/pm3.m:324`) | no: `PosteriorSmootherResults` has no k-step-ahead variance field (`J:estimation/posterior_smoother.jl:66-86`); `filter_covariance` after an MCMC raises an error | **not reachable** | none | |
| 65 | Raftery-Lewis on the last mh file only | yes (`M:convergence_diagnostics/mcmc_diagnostics.m:155` loop leaves `x2`; used at `:197`) | no: no convergence diagnostics; `raftery_lewis_diagnostics` raises "not supported yet" | **not reachable** | none | MATLAB runs diagnostics by default; Dynare.jl runs none (`nodiagnostic` is a no-op). |
| 66 | Inefficiency factors: Parzen weights shifted one lag | yes (`M:convergence_diagnostics/mcmc_ifac.m:63-70`: weight at `i/Nc` for lag `i-1`) | no | **not reachable** | none | |
| 72 | Inefficiency factors with < 4 kept draws: -Inf | yes (`M:convergence_diagnostics/mcmc_ifac.m:56-58,64-68`) | no | **not reachable** | none | |
| 95 | Last posterior-autocorrelation file overwrites the one before | yes (`M:estimation/dsge_simulated_theoretical_covariance.m:169-173`, `CorrFileNumber - 1`) | yes (`moments_varendo`) | **intended**: draws kept in memory, no moment files (`J:estimation/posterior_analysis.jl`) | `test/parity/mcmc_options` (fs2000: one file, no trigger) | Trigger size: lines per file = `ceil(1e8/(nvar²·nar)/8)` (`:77`; `MaxNumberOfBytes = 1e8`, `M:default_option_values.m:430`). With the default 1200 sub_draws and `ar = 5` it fires from about 46 requested variables. Watch this when building a moments_varendo fixture on a large model. |
| 96 | Last full file lost when the sample is a multiple of the file size | yes (`M:estimation/dsge_simulated_theoretical_covariance.m:92`: `mod(...) = 0`) | yes | **intended** (as #95) | as #95 | |
| 97 | `nodecomposition` with measurement errors stops | yes (`M:moments/compute_moments_varendo.m:168` sets `observable_name_requested_vars` inside `~NoDecomposition`; used at `:260` in the conditional decomposition) | no: any `moments_varendo` with measurement errors raises "not supported yet" (`J:estimation/posterior_analysis.jl:230-231`) | **not reachable** (MATLAB errors in this trigger too) | none | Dynare.jl also refuses the cases MATLAB runs (ME without `nodecomposition`). |
| 98 | Posterior mean wrong when an mh file keeps one draw | yes (`M:estimation/GetPosteriorMeanVariance.m:89`, `sum(x2)'`) | yes | **intended**: posterior statistics come from all kept draws in memory (`J:estimation/mcmc.jl:561-570`); the recursive mean and covariance go row by row (`:426-475`); there is no counterpart of `oo_.posterior.metropolis.mean` built from files | `test/parity/mcmc` | |
| 360 | `mh_tune_jscale` with Student proposal stops | yes (`M:estimation/calibrate_mh_scale_parameter.m:75`, `==` on strings; MATLAB's `==` errors too, with a different message) | no: `posterior_sampler_options` (`proposal_distribution`) raises "not supported yet" | **not reachable** | none | `mh_tune_jscale` itself is ported (normal proposal). |
| 361 | dsmh with posterior objects: `pdraws` undefined | yes (`M:estimation/get_posterior_subsample.m:32-100`: no dsmh branch) | no (`posterior_sampling_method`) | **not reachable** | none | |
| 362 | hssmc: number of draws from default particles | no (6.5 only) | no | **not reachable** | none | |
| 363 | `mh_initialize_from_previous_mcmc` with several chains stops | yes (`M:estimation/posterior_sampler_initialization.m:316`) | no (option not supported) | **not reachable** | none | |
| 364 | dsmh never ends with a large tempering step | unconfirmed (the `c = c/5` loop is at `M:estimation/smc/dsmh.m:154`; the NaN chain was not traced) | no | **not reachable** | none | |
| 369 | `MCMC_jumping_covariance=<file>` errors are "'options_' undefined" | yes (`M:utilities/estimation/set_mcmc_jumping_covariance.m:54,58`; `:57` tests `~isequal && ~isequal`, so a square matrix of the wrong size passes) | no: a file name raises "not supported yet" (`J:estimation/mcmc.jl:594`) | **not reachable** (MATLAB runs a valid file) | none | |
| 370 | DIME starts the ensemble with log likelihoods | yes (`M:estimation/smc/dime.m:86-87` takes the 3rd output, `loglikelihood`, of `smc_samplers_initialization.m:1`) | no | **not reachable** | none | |
| 371 | DIME's posterior summaries | yes, the mean part (`M:estimation/GetPosteriorMeanVariance.m:55-58`, `size(chains,1)` of the transposed draws) | no | **not reachable** | none | |
| 372 | SMC samplers report a previous estimation's statistics | yes (`M:estimation/GetPosteriorParametersStatistics.m:89,132,173,212`: else branch `Extractoo`) | no: from a `.mod` file Dynare.jl has no SMC (`smc_compute!`, Julia API only, `J:estimation/estimation.jl:862-891`) | **not reachable** | none | |
| 840 | raftery_lewis thins a 1-draw chain forever | unconfirmed: the path exists (`mcmc_diagnostics.m:197`), but the endless loop needs Octave's ordering of complex numbers (by modulus); MATLAB's `>` compares real parts | no | **not reachable** | none | |
| 970 | TaRB with OccBin IVF stops | yes (`M:+occbin/IVF_posterior.m:59-76` returns before `SteadyState`; `M:estimation/TaRB_optimizer_wrapper.m:1` asks for 7 outputs) | no (TaRB not supported) | **not reachable** | none | |
| 971 | Posterior moments stop when selected draws span files | yes (`M:estimation/posterior_analysis.m:192`, `pdraws(i,1)` where `linee` is meant) | yes (`moments_varendo`, `bayesian_irf`) | **intended**: draws in memory, no files (`J:estimation/posterior_analysis.jl`) | `test/parity/mcmc_options` (small: no trigger) | Needs more than 100 MB of draws in MATLAB. |
| 972 | mh_recover writes into the first file | yes (`M:estimation/posterior_sampler_initialization.m:538-555`: `NewFile` is advanced only when the saved count equals `NewFile`) | partly: Dynare.jl's own files only | **intended**: one file per chain with its RNG state; a recovered run equals the uninterrupted one (`J:estimation/mh_files.jl:229-272`). Recovering MATLAB's files raises an error (`:196`) | `test/parity/mcmc_options` (`mh_recover`) | |
| 974 | No starting value ends in an unrelated error | yes (`M:estimation/posterior_sampler_initialization.m:253-256` returns; `M:estimation/posterior_sampler.m:64` `fline+nruns-1`) | yes | **intended**: the same search as MATLAB's `nointeractive` path (per chain, `init_iter` not reset, 10 reductions by 10%, the factor carried over between chains: `M:...posterior_sampler_initialization.m:189-238` against `J:estimation/mcmc.jl:101-136`), then "MCMC: unable to find a starting value for chain j" (`:134`) | none | |
| 984 | Posterior moment files judged up to date by whole-second dates | unconfirmed: `M:estimation/check_posterior_analysis_data.m:96,139` compares `dir` datenums; whether MATLAB's datenum has whole-second resolution was not checked | no (no posterior moment files) | **not reachable** | none | |
| 986 | Parallel jobs lose their blocks when `fBlock > 1` | yes (`M:parallel/masterParallel.m:198,276,352`) | no (threads, no `parallel`) | **not reachable** | none | |
| 987 | Octave slaves call `default_save_options` | no (Octave-specific; `masterParallel.m:352`) | no | **not reachable** | none | |
| 988 | Octave slaves get the dataset without methods | no (Octave-specific) | no | **not reachable** | none | |
| 989 | Slice sampler shortcut calls a name in Octave slaves | no (Octave-specific) | no | **not reachable** | none | |
| 992 | Prior/GSA statistics in slaves lose the prior density | no (6.5 only) | no | **not reachable** | none | |
| 993 | distributeJobs gives an idle node block −1 | yes (`M:parallel/distributeJobs.m:95,155`) | no | **not reachable** | none | |
| 994 | distributeJobs gives the remainder to the last CPU | yes (`M:parallel/distributeJobs.m:155`) | no | **not reachable** | none | Speed only. Dynare.jl runs one task per chain. |

### A: Optimizers (csminwel, newrat, Hessian)

Rows only for csminwel (mode 4), newrat (mode 5) and their gradients and Hessians. Entries 22-26 and
975 (other optimizers) have no row: those `mode_compute` values raise an error
(`J:estimation/estimation.jl:350-351`).

| # | title (one line) | affects MATLAB 7.2 | reachable in Dynare.jl | Dynare.jl behaviour (class + file:line) | parity test | note |
|---|---|---|---|---|---|---|
| 18 | csminwel with analytic gradient: gradients at `x1` | yes (`M:optimization/csminwel1.m:167,200,254`: `penalty_objective_function(x1,...)` for `g2`, `g3`, `gh`) | no: `analytic_derivation` not supported; csminwel is numerical only (`J:estimation/csminwel.jl:290,297`) | **not reachable** | `test/parity/csminwel` (numerical path) | |
| 19 | `numgrad3_`: wrong cost flag, `f2` printed before it is set | yes (`M:optimization/numgrad3_.m:49-56`: the 3rd output of `penalty_objective_function` is `arg1`, not the flag, cf. `csminwel1.m:100`; `f2` printed at `:51`, set at `:54`) | no: `NumgradAlgorithm` other than 2 raises an error (`J:estimation/csminwel.jl:137-139`) | **not reachable** | none | In 7.2 `numgrad3_` is csminwel's method 13 (`csminwel1.m:321-322`), not `gradient_method = 3`. |
| 20 | `mr_hessian` (newrat): wrong step kept | yes (`M:optimization/mr_hessian.m:184-186`, `h0(ij)` with `ij` indexing the subset) | yes | **same as MATLAB**: `J:estimation/newrat.jl:363-367` (`findmin(dx[istoobig])`, then `h0[ij]`) | `test/parity/newrat`, `newrat_sw2007` (replays; not checked whether this branch is exercised) | |
| 21a | newrat: stale `fval` after the line search on the parameters outside the univariate steps | yes (`M:optimization/newrat.m:191`) | yes | **same as MATLAB**: `J:estimation/newrat.jl:634` | `test/parity/newrat` | |
| 21b | newrat: diagonal-Hessian fallback fails when the objective has no contributions | yes (`M:optimization/newrat.m:223` with `hhg = []` from `M:optimization/mr_hessian.m:312-316`; `csminit1` then fails on the empty matrix) | yes: the OccBin IVF objective has no contributions, when the first iteration improves by less than `ftol` | **error** (MATLAB errors too, per the entry: `csminit1.m` with an empty `H0` was not read): `hhg === nothing` (`J:estimation/newrat.jl:590-596`, `mr_hessian` returns `nothing` at `:466-471`), so `Diagonal(1 ./ diag(hhg))` (`:655`) throws a `MethodError` | none | Dynare.jl's message is a bare `MethodError`. |
| 977 | csminwel "Bad initial parameter." ends in an unrelated error | yes (`M:optimization/csminwel1.m:100-107` returns before its outputs are set) | yes (`mode_compute = 4` from a point where the penalized objective fails) | **unknown** (MATLAB stops; Dynare.jl does not): `csminwel1` returns `x0` with retcode −1 (`J:estimation/csminwel.jl:306-311`). `posterior_mode_csminwel!` goes on to the Hessian at `x0` and the results table as if `x0` were the mode (`J:estimation/newrat.jl:966-969`, `J:estimation/estimation.jl:397-410`). newrat's bad start does the same (`J:estimation/newrat.jl:584-587`). What the Hessian, the table and the Laplace approximation show there was not settled by reading. | none | See Worth acting on. MATLAB's `initial_estimation_checks.m:228-239` evaluates the objective at the start but stops only for info 50, 201 and 202, so other failures do reach csminwel; Dynare.jl has no such check. |

### A: Kalman filter options (standard, univariate, diffuse filters and smoothers)

| # | title (one line) | affects MATLAB 7.2 | reachable in Dynare.jl | Dynare.jl behaviour (class + file:line) | parity test | note |
|---|---|---|---|---|---|---|
| 472 | Mode file without a Hessian stops the results table | yes (`M:estimation/dynare_estimation_1.m:358-361` with `hh = []` from `M:estimation/dynare_estimation_init.m:50,243`; division at `M:estimation/display_estimation_results_table.m:43`) | yes (`mode_compute = 0` and a `mode_file` without `hh`); `cova_compute` itself raises "not supported yet" | **error** with a clear message (MATLAB errors too): "the mode_file ... contains no Hessian (hh): it can't be used with mode_compute = 0" (`J:estimation/mode_file.jl:167-179`) | `test/parity/mode_file` (files with `hh`) | |
| 473 | Posterior statistics stop at a draw without a solution (no-smoother branch) | yes, the code (`M:estimation/prior_posterior_statistics_core.m:490-496`), but **not reachable from `estimation` in 7.2**: `run_smoother = 1` on every call from `dynare_estimation_1.m:570-575` (`M:estimation/prior_posterior_statistics.m:128-130`); only from `M:+gsa/run.m:406` | no (no `dynare_sensitivity`) | **not reachable** | none | Dynare.jl's posterior smoother drops failed draws (`successful`, `J:estimation/posterior_smoother.jl:69-70`), as MATLAB's smoother branch. |
| 474 | `lyapunov=square_root_solver` needs Octave's control package | no (Octave-specific: `M:.../lyapunov_solver.m:54`; under MATLAB it needs the Control System Toolbox, `:58`) | no: `lyapunov` raises "not supported yet" | **not reachable** | none | |
| 475 | `kalman_filter_mex` ignores a single observable's ME | unconfirmed (MEX source not read; reached only by setting `options_.kalman_filter_mex = 1` in the `.mod`, default false, `M:default_option_values.m:444`, used at `M:estimation/dsge_likelihood.m:526-527`; the preprocessor has no such option) | no: no MEX filter in Dynare.jl | **not reachable** | none | |
| 476 | `kalman_filter_mex` stops where `kalman_filter.m` switches to the univariate filter | unconfirmed (MEX source not read) | no | **not reachable** | none | Dynare.jl does what `kalman_filter.m` and `dsge_likelihood.m` do (switch to the univariate filter), `J:estimation/likelihood.jl:527-529`. |
| 980 | `filter_decomposition` with `smoother_redux` | yes (`M:kalman/DsgeSmoother.m:419` keeps only the restricted states' decomposition; `M:kalman/store_smoother_results.m:180-182` indexes all variables) | no: "filter_covariance and filter_decomposition are not supported yet with smoother_redux" (`J:estimation/estimation.jl:512-513`, `J:calib_smoother.jl:492-493`) | **not reachable** (MATLAB errors too) | none | Dynare.jl also refuses `filter_covariance` with `smoother_redux`, which MATLAB runs. |
| 983 | Smoother at unsolvable parameters: undefined `trend_addition` | yes (`M:kalman/DsgeSmoother.m:89-106` initialises every output except `trend_addition`; `:150-152` returns early) | yes | **error** (inferred, not traced): Dynare.jl's smoother solves the model itself (`J:calib_smoother.jl:284-294`); a Blanchard-Kahn failure there is an exception of LinearRationalExpectations/PolynomialMatrixEquations (`UndeterminateSystemException`, `UnstableSystemException`, imported at `J:estimation/estimation.jl:16`), which nothing in that path catches, as far as read. pydynare's trigger is **not** reproduced: `parameter_set = prior_mode` with a uniform prior uses the prior **mean** in Dynare.jl (`J:calib_smoother.jl:224-225`, `Distributions.mode(::Uniform) = mean(d)` in `~/.julia/packages/Distributions/Oj6YW/src/univariate/continuous/uniform.jl:61`), where MATLAB's `p5` is NaN (`M:estimation/set_prior.m:299`) | `test/parity/calib_smoother` (`fs_cs_prior_mode`: fs2000, no uniform prior) | See Worth acting on. |

Not given rows (the port has none of these features; their options raise "not supported yet",
absent from `ESTIMATION_OPTIONS`, `J:estimation/estimation.jl:118-182`): 470 (heteroskedastic
filter), 471 (`conditional_likelihood`), 481 and 482 (skewed Kalman filter).


## Subagent B: shock decompositions, smoother2histval, histval/initval_file, perfect foresight, extended path, solvers


Read-only triage of pydynare's DYNARE_BUGS.md entries in sections 29, 27, 31, 32, 25, 49, 41, 23 and 02.
Nothing was run (no MATLAB, no Julia, no preprocessor). Abbreviations: `M/` = `/Applications/Dynare/7.2-arm64/matlab/`,
`DJ` = Dynare.jl (`/Users/hiro/GitHub/Dynare.jl/`), `jll` = the pinned `DynarePreprocessor_jll` 7.0.0 binary
(`~/.julia/artifacts/25f3b9956c8438bab3bfc262f9d450e0e545c2aa/bin/dynare-preprocessor`; I matched its hash against
`Artifacts.toml` of the jll package). "Verified" means I read the code. "Inferred" means I reasoned from the code without running it.

**Note for the lead:** `sec/32.md` also holds entries 365-389 (slice sampler, online and particle filters). They are not
perfect-foresight entries; maybe the section split went wrong. They get short rows in their own table at the end of
section 32 below, so check for duplicates if another agent was given them too.

### B: Shock decompositions and the epilogue block (29.md)

| # | title (one line) | affects MATLAB 7.2 | reachable in Dynare.jl | Dynare.jl behaviour (class + file:line) | parity test | note |
|---|---|---|---|---|---|---|
| 300 | Epilogue::detrend detrends by the wrong variable | unconfirmed: preprocessor C++. No source is installed, and the binary's strings can't show the loop shadowing | no. The jll's JSON has no epilogue block, and `with_epilogue` raises an error | not reachable (`src/shock_decomposition.jl:158-161`) | `fs_sd_epilogue` (`@test_broken`, checks the error; `test/parity/shock_decomposition/test_shock_decomposition.jl:101-108`) | In 7.2 the epilogue is used only by `with_epilogue` (M/shock_decomposition/epilogue_shock_decomposition.m:32-33; nothing else calls epilogue_dynamic). |
| 301 | `from…to…do` rounds dseries fields to 6 decimals | yes: M/dseries/src/utilities/from/from.m:386-387 (`sprintf('%f ', …)` for `ds.x`). The generated epilogue_dynamic uses `from … do ds.X(t) = …` (binary string) | no (as 300) | not reachable (shock_decomposition.jl:158-161) | none | Affects only MATLAB's `with_epilogue` results. |
| 302 | `from` fails on any lead (`t+` regex), and on lags of two digits | yes: from.m:326 and :356 (`'%s\\(t+%s\\)'`: `t+` means one or more `t`); single-digit lag regex at :274 and :285 | no | not reachable | none | MATLAB's runtime message is inferred (the unreplaced `y(t+1)` is evaluated). |
| 303 | JSON invalid with backslashes in tags or TeX names | unconfirmed (preprocessor). MATLAB itself doesn't read the JSON | yes: DJ parses `modfile.json` with `JSON.parse` (`src/DynareParser.jl:13`) | unknown. Verified: the jll escapes the `texName` of symbols (`test/parity/occbin_solver/rbc_occbin/model/json/modfile.json` has `"texName":"\\lambda"` for `$\lambda$` and parses as valid JSON). Equation tags holding a backslash are not checked: no test model has one | none | If the jll leaves tags unescaped, `JSON.parse` fails before any command runs, where MATLAB runs fine. |
| 304 | JSON invalid with `colormap=` (unquoted) | unconfirmed for the 7.2 binary (preprocessor). MATLAB's own run is unaffected | yes: the JSON is parsed whole (DynareParser.jl:13) | error: PORTING_STATUS.md (Known discrepancies, "Pinned preprocessor and the smoother and decomposition commands") records that `colormap=jet` gives invalid JSON with the jll, so the whole `.mod` fails at parse time. MATLAB runs | none | Already documented. `colormap` would otherwise raise "not supported" (shock_decomposition.jl:639). |
| 305 | (Retracted) "Others + Initial Values" label | no (retracted). The code labels it when any value of `zothers` is non-zero (M/shock_decomposition/plot_shock_decomposition.m:667-674) | yes (`use_shock_groups`) | same as MATLAB for the numbers: column `Others + Initial Values` is always computed (shock_decomposition.jl:212-214). DJ always adds the label; MATLAB leaves it out when `zothers` is all zero, a legend-only difference | `test_shock_decomposition.jl` (3 runs with groups; the labels are not compared) | |
| 306 | `write_xls` fails under Octave on macOS | no (Octave-specific: Octave's writetable rejects `.xls`) | no | not reachable: `write_xls` raises "not supported yet" (plot_shock_decomposition: shock_decomposition.jl:639; initial_condition_decomposition: :165) | none | MATLAB writes the file. |
| 307 | 6.5 `with_epilogue` fails with two or more epilogue variables | no (6.5-only: 7.2 builds a row, epilogue_shock_decomposition.m:30) | no | not reachable | none | |
| 308 | OccBin shock decomposition: `use_shock_groups` undefined | no (6.5-only: 7.2 defines it, M/+occbin/set_default_options.m:209) | no | not reachable (OccBin shock decomposition not ported) | none | `occbin.shock_decomposition` has no caller in M/ and no string in the 7.2 preprocessor: native code only. |
| 309 | OccBin squeeze: `q2a` undefined | yes: M/+occbin/squeeze_shock_decomposition.m:3. No default sets `plot_shock_decomp.q2a`. Not reachable from a .mod command in 7.2 (no caller in M/ or in the preprocessor) | no | not reachable | none | |
| 310 | `plot_init_date`/`plot_end_date` warnings format dates with `%s` | unconfirmed. The code is as described (plot_shock_decomposition.m:600-601, 609-610). The failure is Octave's `sprintf` on an object; MATLAB's `warning` with a dates argument was not checked | no: both options raise "not supported yet" (shock_decomposition.jl:639) | not reachable | none | |
| 311 | `forecast_params` takes `dynare_resolve`'s 6th output (params) as `dr` | yes: realtime_shock_decomposition.m:117, :175. `dynare_resolve`'s 6th output is `params` (M/stochastic_solver/dynare_resolve.m:1). Not reachable from a .mod command (native option) | no (option absent in DJ) | not reachable | none | |
| 312 | `init2shocks` in the initial-condition decomposition fails | yes (code as described, plot_shock_decomposition.m:287-294; set only by native code or the figure menus). MATLAB's runtime message is inferred | no: `init2shocks` block missing; plot option raises an error (shock_decomposition.jl:639) | not reachable | none | |
| 313 | aoa with `q2a.aux.y`: recursive call without `get_decomp_only` | yes: plot_shock_decomposition.m:518 (annualized_shock_decomposition.m:142 passes `true`). `q2a` is native only | no: `type=aoa` raises an error (shock_decomposition.jl:598-599) | not reachable | none | |
| 314 | OccBin squeeze of an annualized decomposition: `ismember(..., 'rows')` on cells | yes (code: +occbin/squeeze_shock_decomposition.m:6, `sd_vlist` is a cell array). Not reachable from a .mod command. That MATLAB's ismember also rejects cells with 'rows' is inferred | no | not reachable | none | |
| 315 | aoa decomposition of one year: `squeeze` gives a row | yes: annualized_shock_decomposition.m:307 (1×n×1 is 2-D, so squeeze leaves the row in MATLAB too) | no (aoa raises an error) | not reachable | none | |
| 316 | aoa without `q2a.name`: `gtxt`/`mytxt` undefined | yes: annualized_shock_decomposition.m:71-108 (`gtxt` and `mytxt` are set only inside `if isfield(q2a,'name')`) | no | not reachable | none | |

### B: smoother2histval (27.md)

| # | title (one line) | affects MATLAB 7.2 | reachable in Dynare.jl | Dynare.jl behaviour (class + file:line) | parity test | note |
|---|---|---|---|---|---|---|
| 260 | outfile saved as `[dir fname]` (no separator) | yes: M/smoother2histval.m:162-167 | yes | same as MATLAB: `write_dseries_mat(dir * base * ".mat", …)` (src/estimation/smoother.jl:722, 733; documented in its docstring, :675-676) | none for a path with a directory (`test/parity/estimation_options3` covers plain names) | `histval_file(datafile=sub/h.mat)` then fails in both. |
| 261 | outfile columns named by `invars`, not `outvars` | yes: smoother2histval.m:114-120, 157 | yes | same as MATLAB (smoother.jl:727-733) | `test/parity/estimation_options3/test_estimation_options3.jl` (`fs_hv_swap`, names checked at about line 248) | |
| 262 | `period` checked against `maximum_endo_lag` but read with `maximum_lag`/`orig_maximum_lag` | yes: smoother2histval.m:88 (check) vs :139 and :152 (reads) | yes | error, in two sub-cases. With `outfile`, DJ gives the intended message (smoother.jl:726: "The period that you indicated is too small…"), so it is intended there. Without `outfile`, a Julia `BoundsError` from `rows = (period-lags+1):period` (smoother.jl:710, 715/719), where MATLAB stops with an index error | none | |
| 263 | 6.4: outfile with `maximum_endo_lag` rows | no (6.4-only; 7.2 uses `orig_maximum_lag`, smoother2histval.m:114, 152) | yes | same as MATLAB 7.2, which has no bug here (smoother.jl:725) | `estimation_options3` (outfile) | |
| 264 | 6.5 keeps the previous `M_.exo_histval` | no (6.5-only; 7.2 resets it, smoother2histval.m:111) | yes | same as MATLAB 7.2: exogenous columns reset to the steady state, or zero (smoother.jl:739-743) | `test/parity/occbin_nkm/test_occbin_tools.jl` (histval) | |
| 265 | message says "smoother2hisvtval" | yes: smoother2histval.m:164 | yes | same as MATLAB (smoother.jl:724, the same text) | none | |
| 266 | post-MCMC warning without a space between sentences | yes: smoother2histval.m:61-64 | yes | intended for the text: DJ prints no such warning (smoother.jl:678-755). **But the values differ (inferred):** after an MCMC, MATLAB's `oo_.SmoothedVariables` holds only `options_.varlist` or the original endogenous variables (M/estimation/prior_posterior_statistics.m:118-120). So the warning fires whenever the model has auxiliary variables, and they stay at the steady state in `M_.endo_histval`. DJ's posterior smoother stores every endogenous variable, auxiliaries included (src/estimation/posterior_smoother.jl:179), and `smoother2histval` copies them (smoother.jl:686-688, 699) | none (the MCMC case of smoother2histval is not compared with MATLAB) | See Worth acting on. |

### B: histval_file and initval_file (31.md)

| # | title (one line) | affects MATLAB 7.2 | reachable in Dynare.jl | Dynare.jl behaviour (class + file:line) | parity test | note |
|---|---|---|---|---|---|---|
| 340 | `histval_file` fills `exo_det_histval` with the stochastic exogenous columns | yes: M/histvalf.m:49 (`series{M_.exo_names{:}}`). Used by make_ex_.m:78-89 (perfect foresight) | yes (any model with `varexo_det`) | intended, in a third way: DJ requires the exo_det columns in the file, as MATLAB does (src/initialization.jl:238; histvalf_initvalf.m:98-104), but stores no exo_det initial values at all. The histval table has endogenous and exogenous columns only (initialization.jl:248-257, 306) | none (no `hvf_*` case has `varexo_det`) | DJ's `stoch_simul`, `forecast` and `extended_path` don't support `varexo_det` (extended_path.jl:756; PORTING_STATUS `varexo_det` row). Perfect foresight with lagged `varexo_det` is not checked. |
| 341 | `initval_file(nobs=…)` fails on `assert(strcmp(caller,'INITVAL'))` | yes: the preprocessor calls `histvalf_initvalf('INITVALF', …)` (binary string), and the asserts are at histvalf_initvalf.m:196, :205, :214 | yes (`initval_file` is `partial`). `perfect_foresight_setup(nobs=…)` raises "not supported" (src/perfectforesight/deterministic_simulation.jl:63-65, 79) | error, inferred: `check_periods_options` reads `nobs` with `parse(Int64, nobs_str)` (initialization.jl:131-132), which fails if the JSON gives a number. With `first_obs`, `last_obs` and `nobs` inconsistent: `@assert` (:154-155). MATLAB errors too, with a different message | none (only `test/test_initialization.jl:259`, datafile only) | `initval_file!` (initialization.jl:464-562) is not a port of histvalf_initvalf.m. Defects seen by reading: (a) with `first_obs` or `last_obs`, `start`/`stop` stay `nothing`, and `ExtendedDates.value(nothing)` follows at :505-522; (b) `required_leads` is undefined at :517 (any `last_simulation_period`); (c) `add_auxiliary_variables` takes an `AxisArrayTable`, is called with a TimeDataFrame (:484), and its body uses an undefined `df` (:180, :185). See Worth acting on (port it). |

### B: Preprocessor: shocks blocks of perfect foresight (32.md, entries 408-409)

| # | title (one line) | affects MATLAB 7.2 | reachable in Dynare.jl | Dynare.jl behaviour (class + file:line) | parity test | note |
|---|---|---|---|---|---|---|
| 408 | `mshocks(...)` / `shock_paths(...)` options can't be separated by commas | unconfirmed (bison grammar in C++, no source). The 7.2 binary has the nonterminals `mshocks_options_list` and `mshocks_option`, which is consistent | `mshocks`: yes, the jll has the same `mshocks_options_list` nonterminals. `shock_paths`: no (see 409) | unknown, probably same as MATLAB (a jll syntax error before DJ sees anything). `mshocks!` reads `overwrite` and `relative_to_initval` (src/initialization.jl:788-795) | `perfect_foresight` s03 (`mshocks`, one option) | `test/parity/perfect_foresight/README.md:334-335` already records that `mshocks(learnt_in=..., relative_to_initval)` is a syntax error **in 7.2 itself**. The missing comma may be the cause there too. Experiment: jll and 7.2 preprocessor on `mshocks(learnt_in=2 overwrite)` and on `mshocks(learnt_in=2, overwrite)`. |
| 409 | `shock_paths` JSON: stray quote after `period2` | unconfirmed, consistent with the binary: the 7.2 binary has the fragment `, "period2" :` and, elsewhere, the shared literal `", "value": "` (leading quote) | no: the jll binary contains **no** `shock_paths` string (`grep -a -c` = 0; the 7.2 binary has 4), so the 7.0 jll doesn't know the block, and DJ has no handler (DynareParser.jl:401 "Unrecognized statement") | not reachable | none | |

#### Entries 365-389 found in 32.md (estimation: slice sampler, online and particle filters)

All are unreachable in DJ: `order` > 1 raises an error (src/estimation/estimation.jl:229-230). `posterior_sampling_method`,
`filter_algorithm`, `resampling*`, `proposal_approximation` and the estimated-initial-state options are not in
`ESTIMATION_OPTIONS` (estimation.jl:117; the error is at :221-222). `mode_compute` other than 0, 4, 5 raises an error (:350-351).

| # | title | affects MATLAB 7.2 | reachable in DJ | DJ class | parity | note |
|---|---|---|---|---|---|---|
| 365 | slice sampler's `set_init_state` without `ys0` | yes: M/estimation/slice_sampler.m:100, 245, 256 (the entry's 185/196 are other line numbers for the same calls); signature at set_init_state.m:1 | no | not reachable | none | |
| 366 | Hessian `nx` ignores `nendoinit` | yes: M/estimation/dynare_estimation_1.m:153, 288 | no | not reachable | none | |
| 367 | online (Liu-West) filter problems | yes, partly. 7.2 `mode_compute=11` fails, but the call is **commented out**: dynare_minimize_objective.m:587-592 only warns and leaves the outputs unassigned. `threshold*sample_size`: online_auxiliary_filter.m:261. The MEX bullet is unconfirmed (no MEX source) | no | not reachable | none | |
| 377 | stratified resampling uses `cumprod(noise.^(1./(N:-1:1)))` | yes: traditional_resampling.m:60 | no | not reachable | none | |
| 378 | online filter with pruning discards `tmp_` | yes: online_auxiliary_filter.m:226-245 (`tmp_` is never stored back into `StateVectors_`) | no | not reachable | none | |
| 379 | 6.4 CPF Monte Carlo weights 1/N | no (6.4-only) | no | not reachable | none | |
| 380 | CPF predicted state variance nodes×nodes | yes: M/nonlinear-filters/conditional_particle_filter.m:166-168 (`dState` is nodes×states; the entry names conditional_filter_proposal.m) | no | not reachable | none | |
| 381 | 6.5 nonlinear likelihood skips the prior check | no (6.5-only) | no | not reachable | none | |
| 382 | SIS generic resampling doesn't propagate the particles | yes: sequential_importance_particle_filter.m:113-124 | no | not reachable | none | |
| 383 | (not a bug) 6.5 m-files with 7.2 MEX | no | no | not reachable | none | |
| 384 | 6.4 APF smooth resampling | no (6.4-only) | no | not reachable | none | |
| 385 | probability2 with one observable sums over particles | yes: probability2.m:33 | no | not reachable | none | |
| 386 | resampling threshold × number of observations | yes: sequential_importance_particle_filter.m:113; gaussian_filter.m:123 | no | not reachable | none | |
| 387 | Gaussian filter keeps the first rank | yes: gaussian_filter.m:94 (computed once), :112 | no | not reachable | none | |
| 388 | 6.5 nlkf nodes drawn before seeding | no (6.5-only) | no | not reachable | none | |
| 389 | 6.5 particle filters fail at order 1 | no (6.5-only) | no | not reachable | none | |

### B: Perfect foresight with controlled paths (25.md)

DJ has no `perfect_foresight_controlled_paths` handler: the block stops with "Unrecognized statement" (DynareParser.jl:401;
PORTING_STATUS row `missing`; `perfect_foresight_with_expectation_errors_setup` doesn't support it either, deterministic_simulation.jl:1161).

| # | title (one line) | affects MATLAB 7.2 | reachable in Dynare.jl | Dynare.jl behaviour | parity test | note |
|---|---|---|---|---|---|---|
| 160 | `homotopy_exclude_varexo` and controlled paths: wrong name or index 0 | yes: M/perfect-foresight-models/perfect_foresight_solver.m:109-111 | no (`homotopy_exclude_varexo` itself is supported, deterministic_simulation.jl:303-304) | not reachable | none | |
| 161 | `sim1_linear` passes `periods` rows of exogenous variables | yes: sim1_linear.m:145 vs controlled_paths_substitute_stacked_jacobian.m:36 (`p+M_.maximum_lag`) | no | not reachable | none | |
| 162 | `controlled_paths_by_period`: `M_.learnt_shocks.learnt_in` (all blocks) and swapped sprintf arguments | yes: controlled_paths_by_period.m:98, :113 | no | not reachable | none | |

### B: Perfect foresight: ParU and PARDISO, allow_nonfinite_values, lmmcp, controlled paths (49.md)

| # | title (one line) | affects MATLAB 7.2 | reachable in Dynare.jl | Dynare.jl behaviour (class + file:line) | parity test | note |
|---|---|---|---|---|---|---|
| 871 | bytecode + stack_solve_algo 8-10: the number is concatenated as a character | yes: M/perfect-foresight-models/perfect_foresight_solver_core.m:130-131 | no: DJ has no notion of `bytecode`. `src/` mentions it only in a docstring (deterministic_simulation.jl:264), and the jll's `modfile.json` of a model without options has no model-options key | not reachable. Inferred: `model(bytecode)` is ignored and stack_solve_algo 8-10 runs with the direct sparse solve (:258-259), where MATLAB stops | none | Minor. Section 8 of CLAUDE.md wants unsupported options to raise an error, but DJ can't see this one. |
| 965 | sim1 prints names by period index with `allow_nonfinite_values` | yes: sim1.m:169, :208 (transposed matrix) vs display_critical_variables.m:46-53 | through the Julia API only: the jll rejects `allow_nonfinite_values` (case o31 `@test_broken`) | intended: DJ's `sim1!` prints no critical-variable list (deterministic_simulation.jl:491-541) | o31 (`@test_broken`) | **Related default-path difference (candidate):** MATLAB's `lin_solve.m:105-107` sets non-finite step entries to 0 **by default**. DJ's `linear_step` zeroes them only in the `robust_lin_solve` branch (deterministic_simulation.jl:473-481); the plain `F \ res`, or NaN when the LU fails, propagates them. So DJ behaves as MATLAB with `allow_nonfinite_values` always on. |
| 966 | `lmmcp` on a one-variable model without a bound: bsxfun 0×T vs 0×0 | yes, code: M/perfect-foresight-models/solve_stacked_problem.m:76 and :115. The failure is described from Octave; that MATLAB's `bsxfun` also rejects these shapes is inferred | yes (`lmmcp` with PATHSolver loaded) | intended (inferred): `pf_lmmcp!` has no `eq_to_ignore` step (deterministic_simulation.jl:709-745). Whether PATH solves an unbounded one-variable problem was not run | none (l01 `pf_lmmcp.mod` has one variable **with** a bound) | |
| 967 | sim1 indexes lin_solve's scalar 0 with controlled paths | yes: lin_solve.m:40-42 (`x = 0`) and sim1.m:181-182 | no (no controlled paths) | not reachable | none | **The `x = 0` shortcut matters without controlled paths too (candidate):** DJ has no `norm(b) < sqrt(eps)` shortcut (no `sqrt(eps` anywhere in `src/perfectforesight/`). With `tolf` below about 1.5e-8, MATLAB's Newton takes a zero step once the residual norm drops under `sqrt(eps)` but stays above `tolf`. It then repeats that step until `maxit` and fails, while DJ keeps converging. **Hypothesis:** this explains the documented `tolf = 1e-10` cases t_s04 and t_g01 (PORTING_STATUS: "MATLAB's direct solve fails and it takes 20 and 3 homotopy iterations; Dynare.jl's direct solve succeeds"). |

### B: Extended path (ep/) (41.md)

| # | title (one line) | affects MATLAB 7.2 | reachable in Dynare.jl | Dynare.jl behaviour (class + file:line) | parity test | note |
|---|---|---|---|---|---|---|
| 800 | homotopy keeps the paths of the last weight before 1 | yes: M/ep/extended_path_homotopy.m:85 (`break` at weight 1 before the store at :94) and :148/:151 | yes (order 0, a failing period) | same as MATLAB, deliberately (src/extended_path.jl:604-616, 638-650, 670-676; a warning at :846) | x29 (`test/parity/perfect_foresight`, matches within 1.1e-14). x01-x03 are `@test_broken` because of it | PORTING_STATUS records this as a decision to confirm with the user. |
| 801 | `[pfm.dr, M_.params] = resol(…)`: `info` stored into `M_.params` | yes: ep/extended_path_initialization.m:112 (resol's outputs `[dr, info, params]`, M/stochastic_solver/resol.m:1) | `hybrid` yes. The jll rejects `hybrid = N`, so only the bare `hybrid` or the API | intended: hybrid 2 takes `ghs2` from DJ's own order-2 solve with the real parameters (extended_path.jl:780-784, 692-708) | x12, x20 (hybrid at orders 1 and 2) | The corruption has almost no effect in MATLAB: `pfm.params` was set before (`:54`, setup_stochastic_perfect_foresight_model_solver.m:106) and `M_` is local. The corrupt params are read only by the order-0 complementarity bounds (`:134`), so hybrid=2 at order 0 with parameter-dependent bounds is the only case where MATLAB's result changes. |
| 802 | euler_equation_error reads an undefined `innovations` | yes: ep/euler_equation_error.m:42, :46. Not reachable from a .mod command in 7.2 (no preprocessor string for `ep_accuracy_check` or `euler_equation_error`) | no (not ported) | not reachable | none | |
| 803 | extended_path_mc doesn't keep the updated `pfm` | yes: ep/extended_path_mc.m:90-97 (3 outputs of `extended_path_core`; `pfm` is the 5th). Not reachable from a .mod command (no caller, no preprocessor string) | no | not reachable | none | |
| 804 | homotopy calls the stochastic solvers with 6.5's arguments | yes, dead code: extended_path_homotopy.m:64/67/129/132 vs the signatures of solve_stochastic_perfect_foresight_model_0/_1.m:1. `no_homotopy` is forced at order > 0 (extended_path_initialization.m:118-120) | no | not reachable: the DJ homotopy runs at order 0 only (extended_path.jl:842-847) | none | |
| 805 | 6.5: `h_correction` undefined unless hybrid = 2 | no (6.5-only) | no: hybrid > 2 raises an error (extended_path.jl:778-779) | not reachable | none | |
| 806 | 6.5: `lead_lag_incidence(3,:)` without leads | no (6.5-only) | no: DJ requires one lag and one lead (extended_path.jl:757-763) | not reachable | none | |
| 869 | extended_path_shocks reads an undefined `ep` | yes: ep/extended_path_shocks.m:47 (no `ep` in that function; signature :1). `innovation_distribution` is native only (no preprocessor string) | no: DJ always draws Gaussian shocks (extended_path.jl:793-798), and any other JSON key raises an error (:87) | not reachable | none | |

### B: Mixed complementarity problems: lmmcp (23.md)

| # | title (one line) | affects MATLAB 7.2 | reachable in Dynare.jl | Dynare.jl behaviour (class + file:line) | parity test | note |
|---|---|---|---|---|---|---|
| 230 | residuals at the bounds zeroed in the wrong columns (logical matrix as a linear index) | yes: M/perfect-foresight-models/solve_stacked_problem.m:115. It affects `maxerror` (:117), not `success` (:118, `~check`) | yes (`perfect_foresight_solver(lmmcp)` with PATHSolver) | **other** (neither MATLAB's value nor the intended one): `pf_lmmcp!` masks **no** residual. `err = compute_maxerror(...)` counts the residuals of every equation, including those of variables at their bound (deterministic_simulation.jl:742-744; the comment at :743 acknowledges this). So DJ's `error` differs from MATLAB **even with one constraint** (where MATLAB's indexing is correct). DJ's `success` is `all(isfinite, endo)`, not PATH's status (:744) | none for the error. l01/o52/g04 run, but the test compares `error` only when `iterations` is not missing (test_perfect_foresight.jl:221-228), and `pf_lmmcp!` returns `missing` | See Worth acting on. MATLAB reports l01's error as 6.55e-9 (cases.csv). DJ's value is not compared and is expected to be the residual of the binding equation (inferred). The success criterion should be checked too: a PATH failure with finite values would count as success. |

### B: Nonlinear solver: dynare_solve (02.md)

| # | title (one line) | affects MATLAB 7.2 | reachable in Dynare.jl | Dynare.jl behaviour (class + file:line) | parity test | note |
|---|---|---|---|---|---|---|
| 46 | after a non-square DM block, blocks are solved for the wrong variables (`j2(j)` with the row range) | yes: M/optimization/dynare_solve.m:244-263 (`j = r(i):r(i+1)-1`, then `j2(j)`; also for solve_algo 2) | the trigger (a structurally singular Jacobian at the start) can occur with the default `solve_algo = 4` | intended, in a different way: `block_decomposition` returns `nothing` when no perfect matching exists (src/steady_state/SteadyState.jl:410-412), and `block_solve!` then solves the whole system (:459-463). It never builds non-square blocks. In the entry's example DJ should succeed where MATLAB fails (inferred) | `test/parity/steady_check` covers solve_algo 2/4, but probably no structurally singular case (not checked case by case) | See Worth acting on: results can differ from MATLAB on singular-at-start models. |
| 870 | fsolve with `maxit ≤ 1`: Octave's fsolve leaves `fjac` undefined | no (Octave-specific: MATLAB's fsolve always returns its outputs). The call is at dynare_solve.m:201/209 | yes (`solve_algo = 0`) | intended: DJ's `solve_algo = 0` is `trust_region.m`, not fsolve (SteadyState.jl:544-545; documented at :143-149), and returns a failure flag | none | |


## Subagent C: forecasts, k-order, order >= 2, other first-order solvers, preprocessor, Dynare's test suite


Read-only triage of pydynare's `DYNARE_BUGS.md` entries against Dynare.jl (branch `occbin-smoother`,
2026-12-21). Nothing was run: MATLAB-side facts come from reading
`/Applications/Dynare/7.2-arm64/matlab/` and from `grep -a` on the 7.2 binaries; Julia-side facts
from reading `src/` and the pinned sibling packages (LinearRationalExpectations `8476730` in
`~/GitHub/LinearRationalExpectations.jl`, KOrderPerturbations `30bbb20` in
`~/GitHub/KOrderPerturbations.jl`, PolynomialMatrixEquations 0.2.2 in
`~/.julia/packages/PolynomialMatrixEquations/bQnaC`). "jll" = the pinned preprocessor
`~/.julia/artifacts/25f3b99.../bin/dynare-preprocessor` (7.0). Paths without a prefix: MATLAB
files are relative to `matlab/` of the 7.2 install, Julia files to the Dynare.jl checkout.

### C: Facts used in several rows (verified by reading)

- **Cycle reduction.** MATLAB: `stochastic_solver/dyn_first_order_solver.m:161` calls
  `cycle_reduction(A1,B1,C1, options_.dr_cycle_reduction_tol, options_.dr_cycle_reduction_maxiter)`;
  default tol is **1e-7** (`default_option_values.m:763`), maxiter 100 (`:773`). The shipped
  `.m` fallback (`missing/mex/cycle_reduction/cycle_reduction.m:1`) takes `(A0,A1,A2,cvg_tol,max_it,ch)`,
  but its own doc line (`:4`) and the MEX's strings ("Too many input arguments", "Argument 5 should be
  a Matlab object") match a 5-argument `(…, cvg_tol, ch)` interface: consistent with #180, not proof.
  Dynare.jl: default tol **1e-8** (`src/perturbations.jl:61`, also LRE's `CyclicReductionOptions`
  default), solver `PolynomialMatrixEquations.cyclic_reduction!` (`CyclicReduction.jl:56-129`):
  same stopping rule as the `.m` file, **no residual check** (`cyclic_reduction_check` exists but is
  never called by LRE `linear_rational_expectations.jl:206-215`), and NaN/Inf or `max_it` throw
  `UndeterminateSystemException`/`UnstableSystemException` (`:97-104`, `:115-121`).
- **Zero Hessian.** MATLAB: `M_.hessian_eq_zero = isempty(M_.nonzero_hessian_eqs)` (preprocessor
  template, structural); `stoch_simul.m:57-60` sets `options_.order = 1`, and `:446` restores
  `options_ = options_old`, so `options_.order` is k again after the command. Dynare.jl:
  `korder_solution` returns the first-order solution when `all(iszero, F[2])`, **numerically at the
  steady state** (`src/stoch_simul.jl:160`), then `stoch_simul_core!` sets `order = 1`
  (`:621-625`) and stores `ss.order = 1` (`:641`), which `forecast!` reads (`src/forecast.jl:239-240`).
- **varexo_det.** `forecast` raises "models with varexo_det are not supported yet"
  (`src/forecast.jl:304-305`). For `stoch_simul` there is no explicit guard in `src/`;
  `PORTING_STATUS.md:28` says it fails (no `ghud`), and `test/parity/forecast` `small_det` is
  `@test_broken` (`test_forecast.jl:130-136`). Rows below treat varexo_det as not reachable on that basis.
- **Orders.** `stoch_simul` accepts orders 1-3 only (`src/stoch_simul.jl:352`, `korder_check_order`
  `:202-207`). `k_order_solver` is parsed and stored (`src/perturbations.jl:102-103`) and read nowhere:
  orders 2 and 3 always go through KOrderPerturbations (pure Julia, no `Threads` in its `src/` at
  `30bbb20`: deterministic).
- **Preprocessor call.** Dynare.jl always runs the preprocessor with `language=julia json=compute`
  (`src/DynarePreprocessor.jl:5`) and turns any failure into `error("")` (`:28-33`, an empty message);
  MATLAB's `dynare` runs it without `json=`. The jll writes the JSON AST (`"abstract_syntax_tree"`,
  `"AST"` strings in the jll; `modfile.json` files in `test/` contain `"AST"`).
- **Native lines.** A MATLAB line such as `options_.risky_steadystate = true;` is evaluated as Julia and
  raises "Unrecognized statement native …" (`src/DynareParser.jl:314-326`).

### C: Forecasts (`forecast`, `conditional_forecast`)

| # | title (one line) | affects MATLAB 7.2 | reachable in Dynare.jl | Dynare.jl behaviour (class + file:line) | parity test | note |
|---|---|---|---|---|---|---|
| 80 | `dr.exo_det_length` counts det. shocks of every exogenous variable | yes: `stochastic_solvers.m:268-272` (`if M_.det_shocks(i).exo_id` is always true) | no (varexo_det) | not reachable (`PORTING_STATUS.md:28`) | none (`small_det` is `@test_broken`) | only a longer `oo_.dr.ghud`; no numerical effect in MATLAB either |
| 81 | 6.4's varexo_det forecast bands upside down / fail with ME | no (6.4 only; 7.2's `simult_varexo_det.m:115` negates the width) | no | not reachable (`src/forecast.jl:304-305`) | none | |
| 82 | 6.5's conditional_forecast at estimated params solves at old params | no (7.2: `+conditional_forecasts/run.m:121` `set_parameters_locally`) | yes (`parameter_set` ≠ calibration) | intended: forecasts at θ (`src/conditional_forecast.jl:144-179`) | `test/parity/conditional_forecast` `fs_cf_est`, `sw_cf_est`, `sw_cf_est_two` (posterior_mode, within 7.8e-13) | **side effect**: `problem(θ)` → `loglikelihood` → `set_estimated_parameters!` (`src/estimation/likelihood.jl:286-287`) writes `context.work.params`, and nothing restores it; 7.2 leaves the global `M_` unchanged (run.m returns only `forecasts`). See Worth acting on. |
| 83 | 6.4's varexo_det forecasts are those of the first variables | no (6.4 only) | no | not reachable (`src/forecast.jl:304-305`) | none | |
| 368 | 7.2's varexo_det forecasts at order 2 are the first declared variables | yes: `stochastic_solver/simult_varexo_det.m:95` subsets `ivar` in the order-1 branch only; order-2 branch `:126-127` does not; bands use `y_simul(ivar,…)` `:144` | no | not reachable (`src/forecast.jl:304-305`) | none | when varexo_det is ported, do not copy this (wrong labels, no error) |
| 960 | forecast above order 1 fails on a model whose Hessian is zero | yes: `stoch_simul.m:57-60` + `:446` restore order k; `+forecasts/stochastic_classical.m:58,108` simulate at `options_.order` with order-1 rules | yes | intended: forecast runs at order 1 (`src/stoch_simul.jl:621-625,641`; `src/forecast.jl:239-240`) | none (status: "the zero-Hessian fallback to order 1" untested) | Dynare.jl's test is numerical (`stoch_simul.jl:160`), MATLAB's structural: a Hessian that is zero only at the steady state sends Dynare.jl to order 1 even at order 3, where MATLAB computes nonzero third-order terms. See Worth acting on. |
| 968 | conditional_forecast bands with replic=1 are one value (min over periods) | yes: `+conditional_forecasts/run.m:273-278` (`sort(squeeze(FORCS1(i,:,:))')` sorts over periods when replic=1; also `:284-288`, `:307-311`); plain m-code semantics | yes | intended: per-period order statistics, 2 x (periods+1) (`src/conditional_forecast.jl:226-238`) | none (fixtures use replic 50/100) | user-visible difference in `ci` shape/values; document in Known discrepancies |
| 973 | conditional_forecast with replic=0 stops on out-of-bound index | yes: `run.m:63-64` only replaces empty replic; `:266-267` t1=1, t2=0; `tmp(t1,:)` on an empty array errors (message is Octave's in the entry; MATLAB's differs) | yes | error: `sort(X[i,t,:])[t1]` on an empty vector → BoundsError (`src/conditional_forecast.jl:232-233`; replic read at `:123`, no check) | none | both error; neither checks the option. A clear "replic must be positive" would be an improvement |

### C: k_order_perturbation and k_order_simul (`k_order_solver`)

| # | title (one line) | affects MATLAB 7.2 | reachable in Dynare.jl | Dynare.jl behaviour (class + file:line) | parity test | note |
|---|---|---|---|---|---|---|
| 430 | k_order_perturbation's g_2 changes in the last bits between calls | unconfirmed (C++ in the MEX; `k_order_perturbation.mexmaca64` strings show `thread_pool` and `options_.threads.k_order_perturbation`, consistent) | yes (order 2/3) | intended: KOrderPerturbations is serial and deterministic (no `Threads` in its `src/` at `30bbb20`) | `test/parity/stoch_simul` (orders 2, 3; tol 1e-9), `test/parity/dsge_mod_sweep` | MATLAB fixtures may move ~1e-15 between runs; far below the 1e-9 tolerance |
| 431 | (not a bug) setup of pydynare's 6.5 references with 7.2 MEX files | no (setup note) | no | not reachable (no MEX in Dynare.jl) | none | |
| 432 | 6.5's k_order_solver fails on models without lags or leads | no (6.5 only; 7.2 solves) | yes (`k_order_solver` at order 1) | intended: option ignored (`src/perturbations.jl:102-103`), order 1 by LRE as 7.2 | none | side finding: 7.2 errors at order ≥ 2 on purely forward (`stochastic_solvers.m:64-70`) and purely backward models (`:231-237`, `k_order_pert.m:29-31`); `src/` has no such check (no "purely" guard in `stoch_simul.jl`/`perturbations.jl`): unknown what Dynare.jl does. See Worth acting on. |
| 433 | 6.5's k_order_perturbation aborts on a zero Hessian | no (6.5 only; direct MEX call) | yes (zero-Hessian model at order 2) | intended: falls back to order 1 (`src/stoch_simul.jl:160,621-625`) | none | see #960 for the numerical-vs-structural test |
| 810 | k_order_welfare aborts after k_order_perturbation (macOS build) | unconfirmed (MEX / dynamic linker; Octave session) | no (`evaluate_planner_objective` missing, `PORTING_STATUS.md` command table) | not reachable | none | |

### C: Perturbation at order 3 and above (stoch_simul / k-order / simult_ / pruning entries only)

No rows, as instructed: 872, 873, 874 (k_order_welfare), 875, 876, 877, 878, 969 (particle filters),
880, 881 (identification).

| # | title (one line) | affects MATLAB 7.2 | reachable in Dynare.jl | Dynare.jl behaviour (class + file:line) | parity test | note |
|---|---|---|---|---|---|---|
| 879 | pruned_state_space_system: wrong order-3 moment derivatives; E_xrd left at zero | yes for the derivative part (identification only); `E_xrd = zeros` (`+pruned_SS/pruned_state_space_system.m:808`, used in `E_z` `:1171`) is correct by Gaussianity, not a bug | moments yes, derivatives no | same as MATLAB for the means (`src/stoch_simul_pruned.jl:436-437` puts zeros for xrd); no parameter derivatives in Dynare.jl (not reachable) | `test/parity/stoch_simul` `a_o3p` (order-3 pruned moments) | |
| 882 | persistent commutation matrices keyed by size only | yes in the m-file (`pruned_state_space_system.m:244`, `:598-599` test `size(K_u_xx,1)` only); reaching it needs two runs in one session, which under MATLAB depends on `clear_persistent_variables` (not checked) | yes (order-3 pruned moments) | intended: rebuilt on every call (`src/stoch_simul_pruned.jl:172,239-241`) | `a_o3p` (one model per run) | |
| 883 | last bits of order-3 rules depend on free memory | unconfirmed (C++: `Journal` symbols in the MEX; `SystemResources` not visible) | yes | intended: Dynare.jl does not read the machine's memory; deterministic | `test/parity/stoch_simul` order 3, `dsge_mod_sweep` o3 | affects only MATLAB fixture reproducibility at ~1e-15 |
| 959 | k_order_solver fails with varexo_det | unconfirmed (MEX) | no (varexo_det) | not reachable (`PORTING_STATUS.md:28`) | none | |
| 962 | k_order_simul segfaults when rules have no pruning field (order ≥ 4) | unconfirmed (MEX; the string "dr.pruning should be a struct" is in `k_order_simul.mexmaca64`) | no (orders > 3 raise, `src/stoch_simul.jl:352`) | not reachable | none | at orders 2-3 a forecast after a failed stoch_simul: `src/forecast.jl:245` raises "decision rules have not been computed" when `ss.dr.order == 0` (not traced whether a failed solve leaves order 0) |
| 963 | 6.5 aborts when an endogenous variable is absent from the current period (order 3) | no (6.5 only) | yes (e.g. `ze_1(-1)` only, order 3) | unknown: no MEX; whether KOrderPerturbations handles a variable with no current-period column (`model.i_current`, `src/stoch_simul.jl:164-173`) like 7.2 is untested | none | experiment: pydynare's `decision_rules/second_order/ds1.mod` at order 3 in both |

### C: stoch_simul's other first-order solvers (cycle and logarithmic reduction, AIM, partial information)

| # | title (one line) | affects MATLAB 7.2 | reachable in Dynare.jl | Dynare.jl behaviour (class + file:line) | parity test | note |
|---|---|---|---|---|---|---|
| 180 | cycle_reduction's 5th argument is both maxiter and the check flag | yes on the m-side (`dyn_first_order_solver.m:161` passes maxiter as arg 5); the MEX's reading of it is unconfirmed (strings only, see facts) | yes (`dr=cycle_reduction`, `src/perturbations.jl:67-68`) | intended: maxiter honoured, no residual check, so no info 403 (`CyclicReduction.jl:84-129`) | `test/parity/stoch_simul` `d_o1_cr` (example1, example2, caldara2012: ghx, ghu within 1e-9) | default tol differs: 1e-8 (`src/perturbations.jl:61`) vs MATLAB 1e-7 (`default_option_values.m:763`); also 7.2 rejects `dr=cycle_reduction` with `k_order_solver` (`k_order_pert.m:36-38`, i.e. at order 3), Dynare.jl runs it. See Worth acting on. |
| 182 | AIM error codes 2-5 fail on undefined `aimCode` | yes: `AIM_first_order_solver.m:137` (`aimCode`; variable is `aimcode`) | no | not reachable: `aim_solver` raises (`src/perturbations.jl:71-72`); `dr=aim` is a syntax error in the jll (`PORTING_STATUS.md:612-613`) | `d_o1_aim.mod` noted in `test_stoch_simul.jl:339-341` | |
| 183 | partial information with noprint: undefined `PCL_varobs` | yes: `stoch_simul.m:123` opens `if ~options_.noprint`, `PCL_varobs` set at `:200/:203`, used at `:241`, `:277` | no | not reachable: `partial_information` raises (`src/perturbations.jl:137-138`) | none | |
| 184 | partial information's steady check uses undefined `options` | no (6.5 only; 7.2 `partial_information/PCL_resol.m:46` calls `evaluate_steady_state`) | no | not reachable (`src/perturbations.jl:137-138`) | none | |
| 841 | 0/0 eigenvalue reported as a dgges failure | no (6.5 only; 7.2 tests `info1 == -30` → info 7, `dyn_first_order_solver.m:~180-184`) | yes (a 0/0 generalized eigenvalue) | error: LRE's Schur solver has no 0/0 detection (`qz_zero_threshold` raises, `src/perturbations.jl:139-140`); the eigenvalue is classified by modulus and a BK exception (`GeneralizedSchurDecompositionSolver.jl:43-45`) or a solution results, not MATLAB's info 7 message | none | different message from 7.2; not traced which branch a 0/0 pair takes |
| 976 | reductions' `info` tested with `if info` | yes: `dyn_first_order_solver.m:165` (`if info` on the two-element info: NaN residual → conversion error; info(2)=0 taken as success); m-code semantics, MATLAB also errors on NaN | yes (`dr=cycle_reduction` diverging) | error: exceptions on NaN/Inf and on `max_it` (`CyclicReduction.jl:97-104,115-121`); prints "max_it" to stdout | none (only the success path) | both error; Dynare.jl's is a clean BK-type exception |

### C: Preprocessor: coverage cases (statements Dynare.jl has)

No rows for 860 (`pac_target_info`) and 864 (`trend_component_model`): statements Dynare.jl lacks.

| # | title (one line) | affects MATLAB 7.2 | reachable in Dynare.jl | Dynare.jl behaviour (class + file:line) | parity test | note |
|---|---|---|---|---|---|---|
| 861 | a non-constant lag `y(-a)` segfaults 7.2's preprocessor | unconfirmed (C++, not traced) | yes (any model block) | error: the jll either crashes or rejects it (not checked which); Dynare.jl reports `error("")` (`src/DynarePreprocessor.jl:28-33`) | none | invalid model either way; the empty message is the only Dynare.jl issue |
| 862 | `deterministic_trends` of an endogenous variable is an error (`M_.endogenous_names`) | yes: the template `strmatch('…',M_.endogenous_names,'exact')` is in the 7.2 binary (and in the jll) | yes | intended: read from the JSON, coefficients set (`src/deterministic_trends.jl:1-12`, `src/DynareParser.jl:259-260`) | none (`test/models/stochastic_trend_drift.mod` uses it, Dynare.jl-only, `PORTING_STATUS.md:687-693`) | MATLAB has no working reference; the coefficient must be a parameter name (`symboltable[value]`, `:10`) |
| 863 | JSON of an `estimated_params_bounds` bound is the raw expression | yes: both the 7.2 binary and the jll contain `"estimated_params_bounds", … "lower_bound": ` without an opening quote, unlike `estimated_params` (`"lower_bound": "`) | yes (any bound that is not a plain number, e.g. negative) | error: `JSON.parse` of `modfile.json` fails (`src/DynareParser.jl:10-15`) before `bound_value` (`src/small_commands.jl:189`) sees it; MATLAB runs (it uses the `.m` driver) | `test/parity/small_commands` `ep_*` (plain positive bounds only) | `PORTING_STATUS.md:82,685` record it for `corr` lines only; the entry says any line. See Worth acting on. |
| 866 | a model constant outside float range aborts the JSON output (`stof`) | unconfirmed (C++; `stof` and `out_of_range` strings in both binaries); MATLAB's normal run has no `json=` so it does not hit it | yes (every Dynare.jl run uses `json=compute`) | error: preprocessor abort → `error("")` (`src/DynarePreprocessor.jl:5,28-33`), where MATLAB 7.2 runs | none | rare (|constant| > 3.4e38 or < 1.2e-38); Dynare.jl does not read the AST (`grep AST src/` empty) |
| 867 | a file named as the model's basename aborts the preprocessor | unconfirmed (C++; `remove_all` visible in the jll's strings only) | yes | error, as MATLAB (`src/DynarePreprocessor.jl:28-33`, empty message) | none | |

### C: Preprocessor: options without a lexer token

| # | title (one line) | affects MATLAB 7.2 | reachable in Dynare.jl | Dynare.jl behaviour (class + file:line) | parity test | note |
|---|---|---|---|---|---|---|
| 267 | `occbin_setup(likelihood_brute_force_regime_guess)` is a syntax error | unconfirmed (the 7.2 binary has the grammar symbol `o_occbin_likelihood_brute_force_regime_guess` and the field `likelihood.brute_force_regime_guess`; a missing flex token can't be seen in strings) | no | not reachable: the jll has no trace of the option (no string), so it is a syntax error there too; if accepted, `set_occbin_simul_options!` would raise "not supported yet" (`src/occbin/occbin.jl:78-79`) | none | |
| 268 | `likelihood_brute_force_extra_regime_guess` is a syntax error | unconfirmed (as #267) | no | not reachable (as #267) | none | |
| 269 | `likelihood_first_period_binding_regime_allowed` is a syntax error | unconfirmed (as #267) | no | not reachable (as #267) | none | |
| 270 | `likelihood_first_period_occbin_update` is a syntax error | unconfirmed (as #267) | no | not reachable (as #267) | none | NKM fixtures set these in native MATLAB code if at all; Dynare.jl would reject such a native line (`src/DynareParser.jl:314-326`) |

### C: Dynare's test suite: tests that fail as shipped (features Dynare.jl has)

No rows for 812 (`pooled_fgls`), 814 (particle data), 819 (PAC). The test files are not in the 7.2
install; pydynare's copies (`tests/dynare_tests/7.2/...`) were read as data.

| # | title (one line) | affects MATLAB 7.2 | reachable in Dynare.jl | Dynare.jl behaviour (class + file:line) | parity test | note |
|---|---|---|---|---|---|---|
| 811 | risky_ss/jermann98.mod: `zbar` has no value (order 3) | unconfirmed (not run; `zbar` is declared and never set, line 17 of the file) | yes | error: Dynare.jl stops earlier, at the native `options_.risky_steadystate = true;` (file line 94; `src/DynareParser.jl:314-326`) | none | `zbar` does not appear in the model; Dynare.jl has no "params contains NaN" check before KOrderPerturbations: without the native line it may run where MATLAB errors. See Worth acting on. |
| 813 | ramst_histval_file.mod: data file missing | unconfirmed (not run) | yes (`histval_file(datafile=…m)`) | error, as MATLAB (missing file; `src/initialization.jl:208-224`) | none | |
| 815 | kalman_filter_fast fs2000_a0/a1: data file missing | no (6.5 only; directory gone in 7.2) | — | error (missing datafile) | none | |
| 816 | pi2004/ireland1.mod: initval too far, `steady` fails | unconfirmed (not run) | yes | unknown: Dynare.jl's `steady` ports `trust_region.m` (`src/steady_state/SteadyState.jl:144-147`) and may fail the same way or converge | `test/parity/steady_check` (other models) | experiment: run `ireland1.mod`'s `steady` in Dynare.jl; MATLAB's failure (SSR 11303498.1741) is in the entry |
| 817 | risky_ss/agent2stock2.mod: portfolio model, no determinate steady state | unconfirmed (not run) | yes | error: stops at the native `options_.risky_steadystate` line (file line 47) before `stoch_simul`; MATLAB fails at the steady state | none | |
| 818 | particle filtering without measurement errors | unconfirmed (not run) | no | not reachable: `estimation(order=2)` raises (`src/estimation/estimation.jl:229-230`) | none | |
| 820 | sim_histvalf_stoch_simul.mod: histval_file with one observation | no in the 6.5 sense: 7.2's preprocessor rejects `nobs` | no | not reachable: `series` and `nobs` raise (`src/initialization.jl:213-214,224`) | none | the jll accepts `nobs` (Dynare.jl needs the explicit error): a 7.0/7.2 parsing difference, harmless |

### C: Other stoch_simul/steady/check/resid entries

Entries in other sections that mention `stoch_simul`, `steady`, `check` or `resid` and are not about
identification, PAC, MoM, BVAR, sbvar, Markov switching, heterogeneity, GSA, reporting, osr, optimal
policy, DSGE-VAR, figures or accessors. Left to the estimation areas: 842 (dynare_estimation_init's
debug), 117 (analytic derivation), 365 (slice sampler), 473 (posterior statistics), 76 (OccBin smoother).
The other grep hits (39, 141, 230, 162, 261-264, 307, 313, 381, 606, 835, 369, 371, 413) use "check" as a
verb or concern other commands.

| # | title (one line) | affects MATLAB 7.2 | reachable in Dynare.jl | Dynare.jl behaviour (class + file:line) | parity test | note |
|---|---|---|---|---|---|---|
| 163 | evaluate_steady_state_file's penalty for complex params is 0 | yes: `evaluate_steady_state_file.m:78-83` sums `imag(params)` (the old, real ones) | yes (a `steady_state_model` block making a parameter complex, e.g. `sqrt` of a negative) | intended: Julia raises a DomainError in the block, reported as info 19 (`src/steady_state/SteadyState.jl:631-638`), not 23; estimation treats it as infeasible | none | message/code differ from MATLAB (23); MATLAB's penalty is 0 |
| 164 | `solve1` goes on with complex residuals | yes: `optimization/solve1.m:72` tests `any(idNan)` where `idCpx` (`:54`) was meant | yes (`solve_algo` 1, 2, 12 from a point where the residuals are complex) | intended: residual errors become NaN and the solver stops (`src/steady_state/SteadyState.jl:169-178`) | `steady_check` a06-a08 `@test_broken` (same class, Newton solvers) | already documented: `PORTING_STATUS.md:532-535,551-553,654-656` (MATLAB can reach a root through complex iterates) |
| 1018 | clear_persistent_variables does not clear package functions' persistent variables | no (Octave-specific: Octave's `clear` of package functions) | — | intended for `pruned_state_space_system` (no cross-run state, `src/stoch_simul_pruned.jl:172,239-241`); other functions not checked | none | |
| 792 | 6.5: PCL_resol calls the steady state file with two arguments | no (6.5 only) | no | not reachable (`partial_information` raises, `src/perturbations.jl:137-138`) | none | |
| 793 | 6.5: dr1_PI with ramsey_model reads `it_` | no (6.5 only) | no | not reachable (as #792) | none | |
| 796 | 6.5: partial information drops EXPECTATION(0) terms | no (6.5 only) | no | not reachable (as #792) | none | |


## Worth acting on (ranked)

Ranked by how likely a user is to see a wrong or different result. Each entry has its experiment.

1. **#34: Weibull priors probably fail in Dynare.jl for every `weibull_pdf` prior** (the sign error is verified;
   the failure is inferred). `find_zero(f, (0, 100))` has no bracket, so Roots throws an `ArgumentError` when the
   `estimated_params` block is parsed (`src/estimation/priors.jl:556-561`); MATLAB estimates the model. Fixing the
   sign is not enough: f(0) is NaN, so start the bracket above 0 (MATLAB uses `fminbnd` on [1e-9, 100], then
   `fzero`). `priors.jl:173` also passes a std where a variance is expected. *Experiment:* in Julia,
   `Dynare.weibull_specification(1.0, 0.04)` (expect the error). In MATLAB, `weibull_specification(1, 0.04, 0)`
   gives the reference values, and `weibull_specification(1, 1e-8, 0)` checks whether #34's negative shape also
   happens with MATLAB's `fzero`. No parity test has a Weibull prior.
2. **#985: calibrated shock covariances or correlations with an estimated stderr give a different log
   likelihood.** (a) `var e, u = c;` with `stderr e` estimated and no `corr`: MATLAB sets the covariance to 0
   (its bug, `estimation/check_for_calibrated_covariances.m:44-63`, `set_all_parameters.m:122-124`), Dynare.jl
   keeps c. (b) `corr e, u = r;`: MATLAB keeps the correlation and rescales; Dynare.jl freezes the covariance
   computed when the `shocks` block was read (`src/initialization.jl:902-920`). Also inferred: an estimated
   `corr` listed before its `stderr` uses the previous evaluation's variance (`src/estimation/likelihood.jl:188-193,
   245-273`). *Experiment:* fs2000 with `var e_a, e_m = 1e-6;`, then with `corr e_a, e_m = 0.3;`, stderrs
   estimated: log likelihood at one fixed point in both; a third variant with `corr` estimated and listed first.
3. **#960: the zero-Hessian fallback.** Dynare.jl drops to order 1 when the Hessian is zero *at the steady
   state* (`src/stoch_simul.jl:160, 621-625`). MATLAB drops only when it is structurally zero
   (`M_.hessian_eq_zero`, `stoch_simul.m:57-60`). So `y = rho*y(-1) + y(-1)^3 + e` at order 3 loses MATLAB's
   nonzero `ghxxx`. A forecast after the fallback also runs at order 1, where MATLAB 7.2 errors. *Experiment:*
   that model at `order=3` in both, compare `oo_.dr`.
4. **#863: unquoted bounds in `estimated_params_bounds`.** Both preprocessors write the bound expression raw into
   the JSON (verified in the jll's template). Bounds that print as an expression rather than a JSON number break
   `JSON.parse` of the whole `.mod` (`src/DynareParser.jl:10-15`), while MATLAB runs. `PORTING_STATUS.md`
   records this for negative `corr` bounds only. *Experiment (preprocessor only):* run the jll on
   `estimated_params_bounds; alp, -0.5, 1/2; end;` and `JSON.parse` the result.
5. **#418: a `corr` of measurement errors with an unobserved variable.** MATLAB silently scales the observed
   variable's measurement-error variance by the "correlation" (wrong numbers, no error; `set_prior.m:156-159`).
   Dynare.jl probably stops with a bare `MethodError` when it reads `estimated_params`: it pushes
   `Pair(k1, nothing)` (`src/estimation/priors.jl:392-396`). *Fix:* a clear error naming the unobserved
   variable. *Experiment:* fs2000 with `corr gy_obs, c, ...;` in `estimated_params`.
6. **#230: lmmcp `error` and `success`** (`src/perfectforesight/deterministic_simulation.jl:742-744`). Dynare.jl
   counts the residuals of the equations at their bounds in `error`, and calls any finite path a success.
   MATLAB zeroes the residuals at the bounds (correctly with one constraint) and takes the solver's status. The
   parity test does not compare `error` for lmmcp. *Experiment:* l01 (`pf_lmmcp.mod`) with PATHSolver, compare
   `error` with MATLAB's 6.55e-9.
7. **#977: a bad starting point of csminwel/newrat is reported as the posterior mode** (inferred).
   `csminwel1`/newrat hand back x0 with an error code, and Dynare.jl goes on to the Hessian, the table and the
   Laplace approximation (`src/estimation/csminwel.jl:306-311`, `newrat.jl:584-587, 966-969`). MATLAB stops,
   though with an unrelated error. *Experiment:* fs2000_rho005 from an indeterminate starting point,
   `mode_compute=4` and `5` in both; see what Dynare.jl prints.
8. **#21b: newrat with the OccBin inversion filter can crash near convergence, on both sides.** The IVF objective
   has no per-period contributions, so the diagonal-Hessian fallback, run when an iteration improves by less than
   `ftol`, has no Hessian. MATLAB fails in `csminit1` on the empty `H0` (`newrat.m:219-223`, `csminit1.m:80`).
   Dynare.jl fails with a `MethodError` on `diag(nothing)` (`src/estimation/newrat.jl:653-655`). *Experiment:*
   a full `estimation(mode_compute=5)` with `occbin_setup(likelihood_inversion_filter)` on NKM in MATLAB: does it
   reach the fallback? `test/parity/newrat` replays only two iterations. Whatever the answer, give Dynare.jl a
   clear message, or a documented choice such as keeping the iteration's point.
9. **#82 (side effect): `conditional_forecast(parameter_set=...)` leaves θ in `context.work.params`**
   (`src/estimation/likelihood.jl:286-287`). MATLAB 7.2 uses `set_parameters_locally`, so a later command runs at
   other parameters in Dynare.jl. *Experiment:* estimation, then `conditional_forecast(parameter_set=prior_mean)`,
   then `stoch_simul`; compare the IRFs.
10. **#266: `smoother2histval` after an MCMC on a model with auxiliary variables.** MATLAB's posterior smoothed
   variables exclude auxiliaries (`prior_posterior_statistics.m:118-120`), so MATLAB warns and leaves them at the
   steady state. Dynare.jl copies their smoothed values (`src/estimation/posterior_smoother.jl:179`,
   `smoother.jl:686-699`). *Experiment:* an MCMC on a model with a lag of 2, `smoother2histval`, then compare
   `M_.endo_histval`.
11. **#965/#967: `lin_solve.m` defaults missing in `sim1!`** (`deterministic_simulation.jl:473-481`). MATLAB returns
   a zero step when `norm(b) < sqrt(eps)`, and zeroes non-finite step entries by default. B's hypothesis is that
   the first explains the documented `tolf = 1e-10` mismatches t_s04 and t_g01. *Experiment:* add the shortcut in
   a scratch copy and rerun those two cases.
12. **#180/#976: cycle reduction.** The default tolerance is 1e-8 in Dynare.jl (`src/perturbations.jl:61`) and
    1e-7 in MATLAB (`default_option_values.m:763`). Dynare.jl has no residual check (no error 403), and it runs
    `dr=cycle_reduction` at order 3, which 7.2 rejects (`k_order_pert.m:36-38`). *Experiment:* `d_o1_cr` with
    `dr_cycle_reduction_tol=1e-7`, and SW2007 with `dr=cycle_reduction` in MATLAB (does 403 fire?).
13. **#341: `initval_file!` is legacy code, not a port** (`src/initialization.jl:464-562`): `nobs` is parsed as a
    string, `start`/`stop` stay `nothing` with `first_obs`/`last_obs`, and `required_leads` and `df` are
    undefined. *Experiment:* `initval_file(datafile=..., first_obs=2)` and `(nobs=5)` in Dynare.jl. The remedy is
    to port it from `histvalf_initvalf.m`, as `histval_file!` was.
14. **#983 / `parameter_set = prior_mode` with a uniform prior.** Dynare.jl uses the mean
    (`Distributions.mode(Uniform)`); MATLAB's prior mode is NaN (`set_prior.m:299`). *Experiment:*
    `calib_smoother(parameter_set=prior_mode)` on fs2000 with one uniform prior, in both.
15. **#968: `conditional_forecast(replic=1)`.** MATLAB's bands collapse to one 2 x 1 value (a `squeeze` over
    periods); Dynare.jl gives per-period bands. Record this in Known discrepancies or replicate it.
16. **#46: a structurally singular Jacobian at the start with `solve_algo` 2/4.** Dynare.jl does a full solve
    (`src/steady_state/SteadyState.jl:410-412, 459-463`); MATLAB's block loop solves the wrong variables and can
    fail. *Experiment:* `x1^2 = 0; x2 = 1` from `[0; 0.5]`, `steady(solve_algo=4)` in both; record the result.
17. Low: #303 (equation tags with a backslash may make the jll's JSON invalid: run the jll on such a tag and parse
    the JSON), #432 side finding (no guard for order >= 2 on purely forward or backward models: 7.2 errors),
    #811 side finding (no NaN-parameter check at orders 2 and 3), #866 (a constant beyond single-precision range
    aborts the jll's `json=compute` with an empty `error("")` message: give a message), #408 (`mshocks` options
    with commas).


**OccBin (the user's main interest): no entry makes a successful OccBin estimation give a different number in
Dynare.jl than in MATLAB.**
- #75 (the IF_likelihood shock selection, `kalman_update_algo_1.m:457-458`): can't be reached in Dynare.jl. It
  can't be set from an `occbin_setup` option in MATLAB either; it is native only.
- #68 (`unpack_simulations` naming shocks by order): dead code in 7.2. No preprocessor template or m-file calls
  it. Dynare.jl stores positions (`exo_pos`) and they are tested exactly.
- #74: a failure path. Dynare.jl returns a failed update, where MATLAB would crash on unassigned outputs. In the
  likelihood loop it looks hard to reach.
- #76: a failure path in the redux k-step smoother. Both stop in `calib_smoother` and in
  `estimation(smoother)`. The one behavioural difference: in `estimation` without the `smoother` option,
  Dynare.jl logs "no OccBin smoother results" and goes on, while MATLAB stops.
- #21b is the OccBin entry most likely to be met: the IVF objective with newrat (item 8 above).

An open question, not in pydynare's list: `+occbin/IVF_core.m:93-96` runs `regime_history(this_period) = []`
when `dynare_solve` fails in period 1, before `regime_history` exists.
- This may be a deliberate way to define the output as empty. pydynare's `ivf_solver_maxit` case reaches this
  path and lists no bug.
- What MATLAB does there was not checked. Dynare.jl returns error 304 (`src/occbin/ivf.jl:236`).
- *Experiment:* in MATLAB, the IVF likelihood at a point where period 1's shocks can't be found.

## Case families of pydynare's test files that exercise ported options, not yet covered by `test/parity/`

Sources: the header comments and case descriptions of `tests/occ_branch_cases.txt`, `occ_stress_cases.txt` and
`est_branch_cases.txt`; the option lines of the cases named below were printed.

Most OccBin branch cases set `options_.occbin.*` in native MATLAB lines, and Dynare.jl rejects any native line
(`src/DynareParser.jl:314-326`). Those cases are left out. The cases listed set natively, at most, `nograph`,
`options_.occbin.smoother.plot = false`, `debug` or `noprint`. These lines don't change the numbers, but they
must be deleted before Dynare.jl can run the case.

Coverage was checked by grepping `test/parity/` for the option and by reading the READMEs, not case by case.

OccBin:
- `smo_missing`: the OccBin PKF smoother with missing observations. `occbin_pkf_missing` covers the likelihood
  only; PORTING_STATUS says the smoother with missing observations is "not compared with MATLAB yet".
- `smo_allnan`, `lik_allnan_first`: periods without any observation, in the smoother and at the start of the
  sample. `occbin_pkf_missing` covers one empty period (80), in the likelihood only.
- `smo_univ_me`: the OccBin smoother with measurement errors, which is not compared yet. It also sets
  `kalman_algo=2` in `calib_smoother`; whether Dynare.jl accepts that with OccBin was not checked.
- `smo_redux`: `calib_smoother(smoother_redux, filter_step_ahead=[1 2])` with the OccBin PKF smoother. Only the
  estimation smoother's redux on NKM is covered, and only its success path (#76 is the failure path).
- `smo_bk`: an OccBin `calib_smoother` at an explosive calibration (rhor 1.2), the linear smoother's error path.
- `ivf_bk`, `ivf_prior_inf`, `smo_ivf_bounds`, `smo_ivf_outside`: the IVF objective and smoother at a
  Blanchard-Kahn failure, at a zero prior density, outside the prior bounds, and outside the prior's support.
- `pkf_form`, `pkf_strict` (stress): constraints written as expressions (negation, products, sums) or with a
  strict `<`. They exercise the compilation of `occbin_constraints` (`src/occbin/constraints.jl`).
- `pkf_long` (stress): a persistent shock and a sample that ends inside the binding regime.
- `pkf_flip` (stress): the solver loops between regimes (errors 310, 313) inside the filter.
- `simul_flip`, `simul_floor` (stress): `occbin_solver` with loops (310/313) and with bind/relax/re-bind
  sequences. `test/parity/occbin_solver` has no 310/313 case. Both use `shocks(surprise, overwrite)`, and
  Dynare.jl can't see `overwrite` (documented): use a single block.
- `ivf` (stress): the IVF likelihood and smoother along a scan of points of a second model. `occbin_ivf` covers
  NKM only.
- `mcmc_mh` (stress): two csminwel iterations, then RWMH with `mcmc_jumping_covariance=prior_variance` on an
  OccBin model. It sets `cova_compute=0`, which Dynare.jl rejects; the rest is ported.

Estimation:
- `me_unobserved`, `me_second_observable_only`: a measurement error on an unobserved variable; one on the second
  observable only. See also #418.
- `sigma_e_asymmetric_pattern`, `_values`, `_at_tolerance`, `zero_variance_shocks`: covariances of the shocks
  from the `shocks` block (see #985); more observables than shocks with a positive variance.
- `corr_outside_bounds`, `prior_inf_init`, `ig_zero_init`: initial values outside the bounds or at a zero prior
  density.
- `uniform_bounds_and_moments`, `uniform_inf_std`, `prior_beta_unbounded_density`, `prior_beta_two_modes`,
  `prior_beta_std_too_large`, `prior_beta_shapes_at_one`, `prior_beta_shape_below_one`,
  `prior_weibull_mean_below_lb`: edge cases of the prior specification (Weibull: see #34).
- `mh_drop_1`, `sub_draws_0`, `subdraws_too_many_irf`, `_moments`, `_smoother`: edge values of the MCMC options.
- `load_mh_no_files`, `blocks_mismatch_load`, `tune_jscale_not_pd`, `init_scale_reduced`: errors of
  `load_mh_file`; `mh_tune_jscale` with an inverse Hessian that is not positive definite; an
  `mh_init_scale_factor` too large for the bounds.
- `diffuse_unobserved_root`, `diffuse_missing_root`, `univariate_diffuse_i2`: the diffuse filter with an
  unobserved unit root, with its first observations missing, and on an I(2) model.
- `filter_step_ahead_zero`: `filter_step_ahead=0` with the smoother.
- `occbin_bayesian_irf`, `occbin_moments_varendo`: MATLAB's "not compatible with OccBin" messages. Dynare.jl
  prints them (`src/estimation/posterior_analysis.jl:359-371`); not compared.
- `occbin_prefilter`, `occbin_forecast`, `occbin_ivf_shocks`, `occbin_ivf_zero_variance`, `occbin_ivf_me`,
  `occbin_ivf_smoother_options`: OccBin with options that MATLAB refuses or handles specially. Dynare.jl gives
  MATLAB's prefilter error (`estimation.jl:473`) and raises for the IVF without one shock per observable, with
  zero-variance shocks and with measurement errors (`ivf.jl:171-185`). The IVF smoother's
  `filter_covariance`/`filter_step_ahead` (MATLAB stores nothing for them) is not compared.
