# Parity test: the OccBin PKF with measurement errors

The piecewise Kalman filter with measurement errors (`H`, MATLAB's `M_.H`): `nkm_pkf_me.mod` is
the NKM model of `../occbin_nkm` with calibrated measurement errors on two of its three observed
variables (standard deviations 0.002 on `yg` and 0.001 on `pi`; none on `inom`).

## Task notes

MATLAB files (Dynare 7.2): the PKF of `../occbin_nkm` (`matlab/+occbin/kalman_update_algo_1.m`
and its callers) already adds `H` to the variance of the forecast errors,
`F = Z P Z' + H(di,di)`; Dynare.jl's port did too, but raised an error when the model had
measurement errors. It now takes `H` from `context.work.Sigma_m` (in the order of `varobs`, as
`M_.H`). Not covered: estimated measurement errors (`stderr` of observed variables in
`estimated_params`), correlated measurement errors, the IVF with measurement errors (still an
error).

## Fixtures

`make_fixtures.m` (through `run_matlab.sh`, under a minute): MATLAB's estimation objective
(`dsge_likelihood` with the PKF), its error code and the log likelihood at the prior mean, the
mode-file point and the 200 prior draws of `../occbin_nkm/pkf_branch_scan.csv`.

## Criteria and tolerances (set before the first comparison)

| Check | Tolerance |
|---|---|
| Log likelihood at the prior mean and the mode-file point | abs 1e-6 (as without measurement errors) |
| Prior draws: failure (error 320) at the same draws | equal |
| Prior draws: log likelihood where both succeed | abs 1e-6, except at draws where MATLAB's own result is ill-conditioned without measurement errors (draws 7, 37 and 47 of `../occbin_nkm`, see its README), which are reported |

## What the first run found

At one of the prior draws, with measurement errors, the PKF's regime iteration cycles: MATLAB
then takes the regime of the cycle with the highest likelihood and projects conditional on it
(`filter.periodic_solution`, true by default; `kalman_update_algo_1.m`). No draw of
`../occbin_nkm` reached that branch, and Dynare.jl raised an error there. It is now ported; the
criteria are unchanged.

## Results

MATLAB Dynare 7.2 with MATLAB R2026a and Dynare.jl on Julia 1.12 (`--check-bounds=yes`), M4 Mac
mini, 2026-12-20. 5 of 5 checks pass (about 12 seconds).

- Prior mean and mode-file point: log likelihoods equal to 10 decimals (1609.7626500969 and
  1628.9706797149).
- Prior draws: both fail at the same 8 draws (error 320); at the other 189 regular draws the log
  likelihoods agree within 7.7e-9, and at the three ill-conditioned draws within 6.3e-9.
