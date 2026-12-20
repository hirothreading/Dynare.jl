# What Dynare.jl accepts today of the Smets and Wouters (2007) files

A static reading of the sources on 2026-12-20 (branch `occbin-smoother`, working tree with another agent's uncommitted edits in `src/estimation/` and `src/occbin/`, so line numbers may move; no Julia was run).
"supported" means the code has a handler or option that takes it; it does not say that the
result matches MATLAB. "unclear" means I could not decide from the code. The `.mod` files'
statements were listed by running the 7.2 preprocessor (`dynare-preprocessor model.mod
json=compute onlyjson`; it accepts all four files) and reading `statements` in the JSON: the
`statementName` values and the estimation options' JSON names are the ones below.

Two general points:

- `parser` (`src/DynareParser.jl:221-236`) catches an error of `parse_statements!` and prints it,
  unless the command-line option `stoponerror` is given; the statements after the failing one
  are then not run. A "not supported" row below therefore ends the run at that statement,
  without a Julia exception, in the default mode.
- `StochSimulOptions` (`src/perturbations.jl:13-45`) ignores options it doesn't know (no error).
  This breaks the rule of CLAUDE.md §8 and is noted for the `stoch_simul` rows.

## Statements of `Smets_Wouters_2007_45.mod` (the untouched snapshot)

| Statement / block | Status | Based on |
|---|---|---|
| `var`, `varexo`, `parameters`, `model(linear)` with `#` model-local variables and `[name=...]` tags | supported by the preprocessor's JSON (`get_symbol_table`, `get_model`, `src/DynareParser.jl:177-195`). `model(linear)`: unclear, `is_linear` exists in `src/global/types.jl:33` but nothing reads it; the equations are evaluated as given, which is right for a model that is already linear | `src/DynareParser.jl:174-200` |
| `x = value;` parameter initialisations (`param_init`) | supported | `src/DynareParser.jl:292-294`, `src/initialization.jl:312` |
| `cbeta=.9995;` (not a declared parameter: the preprocessor emits a `native` statement) | unclear: handled by `dynare_parse_eval` (`Meta.parse` and `eval` of the string, `src/DynareParser.jl:286-291`); an error gives "Unrecognized statement native ..." | `src/DynareParser.jl:286-291, 344-357` |
| `steady_state_model;` | supported (the preprocessor's JSON flag `steady_state_model`, then the generated functions) | `src/DynareParser.jl:177`, `PORTING_STATUS.md` line 57 (tested on `test/models/example3ss`) |
| `shocks; var x; stderr s; end;` | supported | `src/DynareParser.jl:322-324` |
| `estimated_params;` with `stderr` and parameter lines, priors BETA, GAMMA, NORMAL, INV_GAMMA, bounds and initial values | supported (`PORTING_STATUS.md` says "partial"; the priors of this model are all among the supported shapes) | `src/DynareParser.jl:262-263`, `src/estimation/priors.jl:147-170` |
| `varobs` | supported (JSON `varobs`) | `src/DynareParser.jl:187` (`get_varobs`) |
| `all_positive = false; while ~all_positive ... end` (MATLAB code) | not supported: each line is a `native` statement, which `dynare_parse_eval` can't evaluate (MATLAB `while`/`end`/`~`) | `src/DynareParser.jl:286-291` |
| `prior_function(function='PC_slope');` (JSON statement `prior_posterior_function`) | not supported: no handler, "Unrecognized statement prior_posterior_function" | `src/DynareParser.jl:337` |
| `[f,xi] = ksdensity(...)`, `figure(...)`, `plot(xi,f)` (MATLAB code) | not supported (MATLAB only) | `src/DynareParser.jl:286-291` |
| `estimation(...)` | supported with the options below | `src/DynareParser.jl:266-267`, `src/estimation/estimation.jl:148` |
| `write_latex_prior_table;` | not supported: no handler (`PORTING_STATUS.md` line 41-44 lists the `write_latex_*` commands as missing) | `src/DynareParser.jl:337` |
| `shock_decomposition y;` | not supported: no handler (`PORTING_STATUS.md` line 94: missing) | `src/DynareParser.jl:337` |

## `estimation` options

Source: `ESTIMATION_OPTIONS` (`src/estimation/estimation.jl:67-89`) and `translate_estimation_options`
(`:116-146`): an option that is not a key raises "estimation: option X is not supported yet" (`:122-124`).
The names are the preprocessor's JSON names; the manual's name is in brackets.

| Option | In the original file | In `sw2007_default.mod` | In `sw2007_original.mod` | Status | Line |
|---|---|---|---|---|---|
| `datafile=usmodel_data` (no extension, `.mat`) | yes | | | not supported: data are read with `CSV.File(filename)` of the name as given, so a `.csv` file with the extension, and no `.mat`, `.m`, `.xls` reader exists | `src/data.jl:298-299` |
| `datafile='usmodel_data.csv'` | | yes | yes | supported (CSV columns named as `varobs`, no date column: undated periods; extra columns are dropped by the selection of `varobs`) | `src/data.jl:298-319, 87-100`, `src/estimation/estimation.jl:68` |
| `first_obs=1` | yes | yes | yes | supported | `estimation.jl:69, 125-131` |
| `mode_file=usmodel_mode` | yes | yes | yes | supported: `usmodel_mode.mat` next to the `.mod`, read with MAT.jl; it has no `parameter_names`, so the file's order is assumed to be Dynare's, as MATLAB does | `estimation.jl:76, 164-176`, `src/estimation/mode_file.jl:33-48, 59-70, 118-131` |
| `mode_compute=0` | yes | yes | yes | supported (0 and 5 only) | `estimation.jl:75, 132-133, 161-162` |
| `mh_replic=0` | yes | yes | yes | supported | `estimation.jl:77` |
| `mh_nblocks=2` (JSON `mh_nblck`) | yes | | yes | supported | `estimation.jl:78` |
| `mh_jscale=0.20` | yes | | yes | supported | `estimation.jl:79` |
| `mh_drop=0.2` | yes | | yes | supported | `estimation.jl:80` |
| `nograph` | yes | yes | yes | supported | `estimation.jl:72` |
| `nodiagnostic` | yes | yes | yes | supported (accepted, changes nothing) | `estimation.jl:73` |
| `plot_priors=0` | | yes | | supported | `estimation.jl:71, 134-135` |
| `smoother` | | yes | yes | supported (classical smoother of a stationary model) | `estimation.jl:84, 188, 232, 237, 250-275` |
| `consider_all_endogenous` | | yes | yes | supported (accepted; the smoother covers all endogenous variables in any case) | `estimation.jl:88, 138-141` |
| `filter_step_ahead=[1:4]` | | yes | | supported | `estimation.jl:85, 136-137` |
| `smoothed_state_uncertainty` | | yes | | supported | `estimation.jl:86` |
| `presample=4` | yes | | yes | not supported: no key, error "option presample is not supported yet" (the likelihood is computed with `presample = 0`, hard-coded) | `estimation.jl:865` (`presample = 0`) |
| `lik_init=2` | yes | | yes | not supported: no key (the filter is started at the stationary variance, MATLAB's `lik_init=1`) | `estimation.jl:858-863` (`P` set to the stationary variance) |
| `prefilter=0` | yes | | yes | not supported: no key (0 is the default; the error is raised even for 0) | `estimation.jl:122-124` |
| `optim=('MaxIter',200)` (JSON `optim_opt`) | yes | | | not supported: not a key | `estimation.jl:99-100` (name table only) |
| `tex` (JSON `TeX`) | yes | | | not supported: not a key | `estimation.jl:99-100` |
| `lik_init`, `presample`, `prefilter` together | | | | the original estimation command can't run until the three are added, in addition to `.mat` data | |

## Commands after `estimation`

| Command | Status | Based on |
|---|---|---|
| `shock_decomposition y;` | not supported (no handler) | `src/DynareParser.jl:337`, `PORTING_STATUS.md:94` |
| smoother at the mode with `mode_compute=0` and a mode file | supported (`estimation_smoother!` at the mode from the file) | `estimation.jl:188, 232, 237, 250-275` |
| smoother with unit roots / diffuse filter | not supported: raises an error with `smoother` (the SW model is stationary at the mode: `lik_init=2` is MATLAB's choice, not a need) | `estimation.jl:255-261` |

## `sw2007_stoch_simul.mod`: `stoch_simul(order=1, irf=20, nograph);`

| Option | Status | Based on |
|---|---|---|
| `order=1` | supported | `src/perturbations.jl:37-38` |
| `irf=20` | supported (IRFs at order 1 only: `irfs!` and `plot_irfs`) | `src/perturbations.jl:31-32, 475-487` |
| `nograph` | accepted without effect: `StochSimulOptions` has no field for it and `plot_irfs` is called whenever `irf > 0` (graphs written to `<model>/graphs/`) | `src/perturbations.jl:13-41, 481-487` |
| variance decomposition, correlations, autocorrelations (`nar=5`, default) | supported (displayed; `variance_decomposition = true`) | `src/perturbations.jl:61-69, 465` |
| `model(linear)` solved by `stoch_simul` | unclear, as above | |
| parameters `ccs`, `cinvs`, `crdpi` declared but never initialised (MATLAB leaves them NaN; unused in the model) | unclear: Dynare.jl's `work.params` values for them are not read here | `src/initialization.jl:312` |

## What is missing to run each file unchanged

- `sw2007_stoch_simul.mod`: nothing known; the parity run decides.
- `sw2007_default.mod`: nothing known; the parity run decides (all options are keys of `ESTIMATION_OPTIONS`).
- `sw2007_original.mod`: `presample`, `lik_init=2` (conditional likelihood with Harvey's diffuse
  start, `Harvey_scale_factor`), `prefilter`, and `shock_decomposition y`.
- `Smets_Wouters_2007_45.mod` itself: all of the above, `.mat` data, `optim`, `tex`,
  `write_latex_prior_table`, `prior_function` and the MATLAB code (`while`, `ksdensity`, `figure`),
  which a `.mod` for Dynare.jl must drop.
