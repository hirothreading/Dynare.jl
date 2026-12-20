# Parity test: the OccBin PKF with missing observations

`nkm_pkf_missing.mod` is `nkm_pkf.mod` of `../occbin_nkm` with gaps in the data
(`nkm_data_missing.csv`, made from `../occbin_nkm/nkm_data.csv` by blanking 10 entries):
`yg` in periods 10–12, `inom` in periods 30, 31 and 45 (45 is inside the stretch where the ZLB
binds), `pi` in period 50, and all three in period 80.

## Task notes

MATLAB files (Dynare 7.2): `matlab/kalman/likelihood/missing_observations_kalman_filter.m`
(its OccBin branch passes the observed variables of each period, `data_index`, to
`occbin.kalman_update_engine`) and `+occbin/kalman_update_algo_1.m` (`F = Z(di,:) P Z(di,:)' +
H(di,di)`, and the likelihood term `length(di)*log(2*pi)`; nothing when `di` is empty). Dynare.jl's
port already used the per-period indices; the filter now builds them from the missing entries
of the data, instead of raising an error. The IVF with missing observations still raises one.

## Fixtures

`make_fixtures.m` (through `run_matlab.sh`, under a minute) checks that the gaps reach MATLAB's
filter as NaN at the intended entries, then records MATLAB's estimation objective
(`dsge_likelihood` with the PKF), its error code and the log likelihood at the prior mean, the
mode-file point and the 200 prior draws of `../occbin_nkm/pkf_branch_scan.csv`.

## Criteria and tolerances (set before the first comparison)

| Check | Tolerance |
|---|---|
| Log likelihood at the prior mean and the mode-file point | abs 1e-6 |
| Prior draws: failure (error 320) at the same draws | equal |
| Prior draws: log likelihood where both succeed | abs 1e-6, except at draws where MATLAB's own result is ill-conditioned without gaps (draws 7, 37 and 47 of `../occbin_nkm`), which are reported |

## Results

MATLAB Dynare 7.2 with MATLAB R2026a and Dynare.jl on Julia 1.12 (`--check-bounds=yes`), M4 Mac
mini, 2026-12-20. 5 of 5 checks pass (about 12 seconds).

- Prior mean and mode-file point: log likelihoods equal to 10 decimals (1557.0052715769 and
  1603.4843601197).
- Prior draws: both fail at the same 14 draws (error 320); at the other 183 regular draws the log
  likelihoods agree within 3.8e-7 (larger than without gaps, 1e-8, but within the tolerance).
  At the three ill-conditioned draws: 5.2e-5 (draw 7), 2.0e-6 (draw 37), 1.4e-7 (draw 47); the
  test marks them with one aggregate `@test_broken` (two exceed 1e-6), as
  `../occbin_nkm/test_occbin_pkf.jl` does for the same draws without gaps.
