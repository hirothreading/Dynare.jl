# Parity test: more options of the `estimation` command

Dynare.jl against MATLAB Dynare 7.2 for `additional_optimizer_steps`, `silent_optimizer`, the keys `NumgradAlgorithm` 3, 5, 13 and 15 of `optim` (csminwel),
`cova_compute`, `huge_number`, `dirname`, `selected_variables_only`, `consider_only_observed` (and `consider_all_endogenous_and_auxiliary`), recursive
estimation (`nobs = [a:b]`) and rolling windows (`first_obs = [a:b]`), `mh_initialize_from_previous_mcmc` (`_directory`, `_record`, `_prior`),
`load_results_after_load_mh`, `mh_posterior_mode_estimation`, `endogenous_prior`, and a `.m` file as `datafile`. Test: `test_estimation_options4.jl`.

## Task notes

MATLAB files ported (Dynare 7.2, `matlab/`) and where:

- `optimization/numgrad3.m`, `numgrad5.m`, `numgrad3_.m`, `numgrad5_.m`, `csminwel1.m` (`get_num_grad`): `numgrad` in `src/estimation/csminwel.jl`.
- `estimation/dynare_estimation_1.m` (the loop over the optimizers, `cova_compute`), `optimization/dynare_minimize_objective.m` (`silent_optimizer`,
  `huge_number`), `check_list_of_variables.m`, `estimation/dynare_estimation_init.m` and `kalman/store_smoother_results.m` (`selected_variables_only`),
  `estimation/dynare_estimation.m` (`dirname`): `src/estimation/estimation_steps.jl`.
- `estimation/dynare_estimation.m` (the loop over the samples, `oo_recursive_`, `oo_.RecursiveForecast`): `src/estimation/recursive_estimation.jl`.
- `estimation/posterior_sampler_initialization.m`, `load_last_mh_history_file.m`, `compute_posterior_covariance_matrix.m`, `fill_mh_mode.m`, `dynare_estimation_1.m`:
  `src/estimation/mcmc_restart.jl` and `posterior_sampler!` in `mcmc.jl`.
- `estimation/endogenous_prior.m`, `dsge_likelihood.m`: `src/estimation/endogenous_prior.jl`.
- `load_m_file_data_legacy.m`: `src/estimation/m_datafile.jl` (no MATLAB code runs: assignments of numbers only).

Models: Smets and Wouters (2007) with five estimated parameters (`sw_few.inc`; four or two for the MCMCs that the others start from) on 30 to 70 observations, and
Dynare 7.2's NKM with its constraint and five estimated parameters (`nkm_few.inc`). `sw_sample.m` is part of `../sw2007/usmodel_data.csv` as a MATLAB script.

## Fixtures

`run_matlab.sh <script>` runs a script on copies in a temporary folder, on the stock files of Dynare 7.2 (`../_common/use_stock_dynare72.m`).

- `make_fixtures.m` (3 minutes), the cases of `cases.txt`. `dsge_likelihood` and `dynare_minimize_objective` are replaced in the temporary folder by wrappers
  (`*_recorder.m`) that call the original and record: `searches.csv` (each search: optimizer, start, end, counts), `traces.csv` (each evaluation: `info(1)`,
  `info(4)`, value, point), `dliks.csv` (the contributions of the periods, for newrat). `values.csv` and `fields.csv`: values and field names of `oo_` (and the names of the variables in the
  `_mode.mat` file). `gradients.csv`, `toy_traces.csv`: the gradients and csminwel on `../newrat/toy_objective.m`. `sw_few_mode.mat`: the mode file that the
  other cases read, made by the first case.
- `make_mcmc.m` (1 minute), the cases of `mcmc_cases.txt`. As in `../mcmc_options`, copies of `rand_multivariate_normal.m` and `posterior_sampler_iteration.m` record the
  random numbers: `normals.csv`, `iterations.csv`, `chains.csv`, `mcmc_values.csv`. `mcmc_prev_sw/`, `mcmc_prev_nkm/`: the files of the two previous
  runs (`metropolis`, `prior/definition.mat`, and `Output/<model>_results.mat` with `oo_` only).
- `make_behaviour.m` (1 minute), the cases of `behaviour_cases.txt`: MATLAB's error message or the fields and folders it leaves (`matlab_behaviour.txt`).

MATLAB R2026a, Apple M4 Mac mini, 2026-12-28.

## What is compared

Tolerance: `|Julia - MATLAB| <= 1e-9 max(1, |MATLAB|)` for every number. No point is listed as ill conditioned.

- **Gradients**: each formula at two points with steps of 1e-6 and 0.3 (where the formulas differ visibly); csminwel with each formula replayed.
- **Mode searches**: replayed evaluation by evaluation, each search from MATLAB's start. Dynare.jl's optimizer gets MATLAB's value for each point it asks for, and must ask for MATLAB's points in order,
  stop where MATLAB stops, with MATLAB's counts and exit flag. MATLAB's starts are checked: each search from the end of the one before; in a recursive
  estimation, from the end of the first sample's. Dynare.jl's own objective is compared at the start and at the end of each search.
- **The commands' own searches** (Dynare.jl's likelihood) are reported, not compared: the finite differences turn the rounding of the
  likelihood into another path (see `../newrat/README.md`).
- **At given parameters** (`mode_compute = 0`): the mode, standard deviations, covariance, Laplace approximation, smoother, filter and forecasts, and which fields and variables exist.
- **MCMC**: replayed with MATLAB's normal vectors and uniforms: initial points, draws, log posteriors, acceptance ratios, the mode and
  covariance from the draws. Dynare.jl reads MATLAB's files of the previous run.
- **Dynare.jl's own files** (not parity): the same options on a previous run of Dynare.jl.

## Results

Apple M4 Mac mini, Julia 1.12 (`--check-bounds=yes --threads=4`), 2026-12-28: 1388 of 1388 checks pass with either preprocessor (75 s after compilation).

- Mode searches: points asked for within 4.6e-15 of MATLAB's, objective at the ends within 1.5e-13 (Smets and Wouters) and 1.5e-14 (NKM).
- At given parameters: mode, covariance and Laplace approximation within 2.5e-14, smoother within 1.3e-11, forecasts within 1.3e-12, recursive samples within 3.5e-11.
- MCMC: draws and log posteriors within 3.2e-12, with all of MATLAB's random numbers used.
- The commands' own searches end close to MATLAB's with csminwel (minus log posterior within 1e-5; 0.03 for `sw_endogenous`, at 54727) and further with newrat, stopped after one to three
  iterations: 637.1576 against 637.2132 (`sw_steps_nohess`), -826.3816 against -826.1966 (`nkm_nohess`), -827.4107 against -827.4886 (`nkm_steps`).

## MATLAB's code against its manual, and faults of Dynare met here

- `mh_initialize_from_previous_mcmc` with several chains stops in MATLAB ("Scalar structure required for this assignment.", `posterior_sampler_initialization.m`,
  line 316: pydynare's `DYNARE_BUGS.md` #363, checked in MATLAB, `previous_two_chains`). Dynare.jl starts the chains (the points are those that MATLAB computes before it stops).
- `numgrad5_.m` (`NumgradAlgorithm` 15) doesn't put a parameter back to its value after its derivative. Reproduced.
- `numgrad3_.m` (13) takes the fourth output of the objective for its exit flag, so that its messages about the penalty never appear, or stop at an undefined variable
  (#19). No effect on the gradient; Dynare.jl has no such message.
- A window of a rolling estimation without `nobs` has the length of the first, to the end of the data: MATLAB stops at the second (`rolling_without_nobs`). Dynare.jl asks for `nobs`.
- `check_mode_file.m` stops with "Unrecognized field name "parameter_names"" for a mode file of an old version of Dynare with another number of parameters,
  after its message. Dynare.jl has its own error.
- A mode file without Hessian with `cova_compute = 1` stops MATLAB with "Arrays have incompatible sizes for this operation." (#472, `mode_file_no_hessian`); Dynare.jl says that the
  file has no Hessian.
- `mh_initialize_from_previous_mcmc_directory` needs a folder with the name of the previous model (#604); Dynare.jl accepts another name if the folder has
  the files of one model.
- The figures of the recursive forecasts are drawn in MATLAB whatever `nograph` (#59); not in Dynare.jl.
- `mh_initialize_from_previous_mcmc_directory` (or `_record`, `_prior`) without `mh_initialize_from_previous_mcmc` has no effect (`previous_not_asked`); Dynare.jl warns.
