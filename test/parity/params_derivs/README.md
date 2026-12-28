# Derivatives of the solution with respect to the parameters

`src/params_derivs.jl` against MATLAB Dynare 7.2 (stock files): `+identification/get_perturbation_params_derivs.m` at order 1, without its
second derivatives (`d2flag = 0`), in its four modes (`analytic_derivation_mode` 0, 1, -1 and -2). The kernel of identification, of
`analytic_derivation` and of the standard errors of the method of moments; no command uses it yet.

| File | What it is |
|---|---|
| `cases.txt` | the cases: model, macro variables, standard errors, correlations, parameters, modes, commands |
| `fs2000.mod` | fs2000 with a `steady_state_model` block, or (`NUMERICAL_STEADY_STATE`) an `initval` block |
| `sw2007.mod` | Smets and Wouters (2007), `../sw2007/sw2007_common.inc`, at the initial values of its `estimated_params` block; all its 36 estimated parameters |
| `nkm.mod` | the NKM of `../occbin_nkm` without its OccBin constraint (Dynare rejects `occbin_constraints` beside `identification`); its `steady_state_model` block sets two parameters |
| `nk.mod` | a small New Keynesian model with three correlated shocks, `STEADY_STATE()` and a numerical steady state |
| `unit_root.mod`, `static.mod`, `one_variable.mod` | a singular static Jacobian; no lags and leads; one endogenous variable |
| (`../no_lags/fwd.mod`, `bwd.mod`) | purely forward and purely backward models |
| `make_fixtures.m`, `run_matlab.sh` | write `fixtures.csv`, `noise.csv`, `gaps.csv`, `info.csv` (M4 Mac mini, MATLAB R2026a; about a minute) |
| `check_faults.m` | writes `checks.txt` (`run_matlab.sh check_faults`) |
| `test_params_derivs.jl` | the test |

The MATLAB script calls the routine directly after `dynare` has solved the model, with the `estim_params_` that the `estimated_params` block and
`dynare_estimation_init` would give. The preprocessor writes `static_params_derivs.m` and `dynamic_params_derivs.m` only for a file with a
command that needs them: the `.mod` files end with an `identification` command that is not executed.

## What is compared

- Everything (`dYss`, `dg1`, `dghx`, `dghu`, `dOm`, `dSigma_e`, `dCorrelation_matrix`) at `1e-9*max(1, |MATLAB|)` in modes 0, 1 and -2, and in
  mode -1 except `dghx` and `dghu`. The steps of the finite differences are MATLAB's.
- `dghx` and `dghu` of **mode -1**, the finite differences of the output of the QZ decomposition: its rounding errors are divided by the distance of the
  two points, 2e-5. They are ill conditioned by construction: the elements for which `10*move` exceeds the plain tolerance have the
  measured-noise criterion (`../measured_noise.jl`), with the moves of MATLAB's own results in `noise.csv`. The others keep the plain tolerance.
- `dOm` of Smets and Wouters is in the fixtures for mode 0 only (the size of the file).
- Where the steady state is exact, modes 0 and 1 also against the two-sided finite differences of Dynare.jl's own solution (mode -1) with Richardson's
  extrapolation (steps 4e-4, 2e-4, 1e-4), at 1e-9 or, where it is larger, at the error of these finite differences: the distance of two extrapolations.
- The two sources of the derivatives of the model: forward differentiation of the model's functions (the default, for any model) and the preprocessor's
  files `DynamicParamsDerivs.jl` and `StaticParamsDerivs.jl` (from a `.mod` file with `identification`, which the test takes out of the JSON). Not for the
  models with `STEADY_STATE()`, where the preprocessor aborts, nor for Smets and Wouters, whose file takes Julia five minutes to compile.
- The solution at the point itself, except the steady state of the auxiliary variables: after a numerical solution MATLAB computes them from the others,
  Dynare.jl keeps the solver's values (8e-9 apart in `fs2000_numerical`).

## Where the modes disagree (MATLAB's `gaps.csv`)

- **Numerical steady state** (`fs2000_numerical`, `nk_corr`): modes -1 and -2 are wrong, by 100 % for some elements, in MATLAB and here alike. The solver starts at the
  steady state of the unperturbed parameters, and with a step of 1e-5 (`dynatol.x`) the residuals there are often below its tolerance
  (`solve_tolf`, 6e-6): it returns the starting point, and the derivative is 0.
- **Parameters set by the `steady_state_model` block** (`nkm`): modes 0 and 1 hold them constant, -1 and -2 don't. `dynare_estimation_init.m` switches from
  mode 0 to -2 then.
- **Unit root** (`unit_root`): modes 0 and 1 give the derivatives of one of the steady states of the nonstationary variables (-0.5 and 0.5 for `x` and `y`
  with respect to `mu`), not of the one of the block (0 and 1). The other derivatives agree.
- **Calibrated covariances beside an estimated correlation** (`nk_corr_kept`): the analytic `dSigma_e` of a standard deviation keeps the correlations
  constant; mode -1, as the likelihood, keeps the calibrated covariances constant.

## Faults of Dynare 7.2 (`info.csv`, `checks.txt`)

- Static models fail in every mode (`lead_lag_incidence` has one row), models of one endogenous variable too (`legacy_dynamic_g1.m`), and purely forward
  models in mode -1 (an empty index range). Dynare.jl gives the derivatives.
- Modes -1 and -2 fail with `estim_params_ = []`, which `+osr/objective.m` passes.
- With a unit root and an empty `qz_criterium`, `dYss` is NaN: the routine makes it `1 - 1e-6`, and no eigenvalue of the static Jacobian counts as zero. The
  fixtures use `1 + 1e-6`.
- `sylvester3.m` gives a wrong solution when a 2 x 2 block of the Schur form of `c` starts at column `n` (`i == n` for `i == 1`): only with more columns than
  rows, so not at order 1.
