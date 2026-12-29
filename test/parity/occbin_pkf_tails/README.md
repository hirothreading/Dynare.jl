# The piecewise Kalman filter in the tails of the priors

MATLAB Dynare 7.2 against Dynare.jl: the log likelihoods of the piecewise Kalman filter (PKF) and of the inversion filter (IVF) of the NKM model
(`../occbin_nkm/`, wide priors of `NKM_common.inc`) at 100 prior draws, observations 36 to 51 (the constraint binds from about the 5th on).
Written because the samplers of `../smc_samplers` met draws where the two PKF values differ by up to 4e-8 relative.

**Result: rounding, in both programs.** No regime, no number of iterations and no fallback differs; the gap is at most 1.2 times the movement of MATLAB's
own value when the parameters are nudged by 1e-13. Nothing in `src/` was changed.

| File | What it is |
|---|---|
| `make_fixtures.m`, `run_matlab.sh` | Write `fixtures.csv` (draws, objectives, MATLAB's own moves) and `regimes.csv` (the regimes of every period, and in how many of the 4 perturbed runs they are the same). Mac Pro, MATLAB R2025b, about 12 minutes. |
| `test_occbin_pkf_tails.jl` | The test. |
| `diagnose/make_stages.m`, `diagnose/compare_stages.jl` | Where the gap comes from (below). Not a test; `stages.mat` is not kept. |

## Tolerance
The setting (wide priors, this sample, both filters) is listed as ill conditioned as a whole, by its cause, not draw by draw: the measured-noise criterion of
`../measured_noise.jl`, `|Julia - MATLAB| <= 10 move + 1e-9 max(1, |MATLAB|)`. Where `10 move` is below the plain tolerance, `measured_noise_check` keeps
the plain tolerance. The regimes must be equal in every period, and infinite objectives infinite on both sides.

## Cause
At these draws the constraint binds for up to 18 periods ahead, the transition matrix of such a regime is large (norm 8 to 130, against 2 to 4 in the reference regime) and
the forecast error variance `F` is badly conditioned (largest value 4e3 to 7e5; about 300 or less at half of the draws). Two formulas of `+occbin/kalman_update_algo_1.m`, which Dynare.jl
repeats, then lose digits, and the next periods amplify the loss:
1. the variance of the updated state, `P - K*P`: a rounding error of `K` (of the order of `eps * cond(F)`) enters it at first order;
2. the updated state: it is not `a + K*v`, but is rebuilt by the OccBin solver from the *smoothed* state of the period before, `a1 + P1*r`, where `r` contains `inv(F)*v`.

Evidence, from the scripts in `diagnose/` (log likelihood, absolute values, draw 1 is an ordinary one; "exact": the same filter in 256-bit arithmetic with the matrices and regimes of each side):

| Draw | gap | MATLAB - exact | Dynare.jl - exact | exact, one side's matrices against the other's |
|---|---|---|---|---|
| 1 | 7.7e-13 | 3.3e-12 | 1.5e-12 | 1.0e-12 |
| 15 | 1.2e-06 | 1.8e-06 | 3.0e-06 | 1.6e-12 |
| 56 | 8.3e-05 | 3.1e-05 | 5.3e-05 | 9.9e-12 |
| 97 | 1.2e-05 | 5.3e-06 | 7.1e-06 | 2.3e-12 |
| 98 | 2.0e-05 | 3.6e-06 | 2.3e-05 | 9.8e-12 |

The matrices of the regimes agree to 1e-12 or better and give the same exact likelihood to 1e-11: the gap is not born in the solution, in the OccBin
solver or in the regimes. Both filters are off the exact value by the same order. The first gap appears in the update of the 2nd period, where the inputs agree to 1e-12
and the new state only to 1e-10 or 1e-11 (at draw 15 `P` too, to 3e-10); it grows most in the periods of the longest binding regimes and just after them (7th to 9th).

With the two formulas replaced, on both sides, by ones that are equal in exact arithmetic (`JOSEPH=1`: `L*P*L'`; `FILTERED=1`: `a + K*v`), the gap is:

| Draw | as in Dynare | `JOSEPH` | `FILTERED` | both |
|---|---|---|---|---|
| 1 | 7.7e-13 | 3.9e-12 | 7.4e-13 | 1.2e-12 |
| 15 | 1.2e-06 | 1.2e-06 | 2.4e-07 | 1.2e-09 |
| 56 | 8.3e-05 | 7.7e-05 | 1.6e-05 | 5.7e-09 |
| 97 | 1.2e-05 | 1.2e-05 | 2.3e-06 | 3.3e-09 |
| 98 | 2.0e-05 | 3.9e-05 | 8.5e-07 | 2.0e-08 |

Either alone is not enough; both together remove the gap. The IVF, which has no covariance and no smoother, agrees at these draws to 2e-13 relative.
The three draws of `../occbin_nkm/pkf_branch_scan.csv` listed there (7, 37, 47; 120 observations) have the same cause: with both changes Dynare.jl is within 1.3e-9 of the exact
value there (2.0e-5, 3.3e-6 and 2.7e-7 without).

Some draws also have moves near 1e-8 with a well-conditioned `F`: there the exact likelihood itself moves with the parameters (the same move in both filters).

## Regenerate
```
DYNARE_REF=/Applications/Dynare/7.2-x86_64 MATLAB=/Applications/MATLAB_R2025b.app/bin/matlab ./run_matlab.sh
OUT_DIR=<folder> [JOSEPH=1] [FILTERED=1] ./run_matlab.sh diagnose/make_stages
[JOSEPH=1] [FILTERED=1] julia --project=../../.. diagnose/compare_stages.jl <folder>
```
MATLAB runs with one computational thread; the fixtures come from one machine (header).
