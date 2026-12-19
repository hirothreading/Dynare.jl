# Benchmark results

Protocol: CLAUDE.md §7. Same machine, `.mod`, options and data on both sides; warm-up excluded;
medians of repeated runs; load, thread counts and versions recorded. A speedup may only be quoted
if both sides are recorded here.

## OccBin estimation, NKM model: MATLAB baseline (2026-12-19)

Model, data and scripts: `test/parity/occbin_nkm/` (Dynare 7.2's `tests/occbin/filter/NKM`, one
ZLB constraint, 3 observables, 120 observations, 9 estimated parameters).

What is timed: one evaluation of the estimation objective (minus log posterior), the unit that
drives both the mode search and MCMC. Piecewise Kalman filter (PKF): `dsge_likelihood`;
inversion filter (IVF): `occbin.IVF_posterior`. Both are set up as
`matlab/estimation/evaluate_likelihood.m` does and called directly with `tic`/`toc`; 5 warm-up
calls excluded, then 50 timed calls. Three separate MATLAB sessions: two with MATLAB's default
thread count and one with `maxNumCompThreads(1)` (`benchmark/occbin_nkm/matlab_timings_run1.csv`,
`_run2.csv`, `_1thread.csv`; `time_matlab.m` writes `matlab_timings.csv`, renamed after each run).
The ZLB binds in these evaluations: in 28 of 120 periods with the IVF, and the PKF log
likelihood is 278–377 above the linear filter's (`test/parity/occbin_nkm/check_zlb.txt`).

| Filter | Point | Objective | Median, run 1 | Median, run 2 | Median, 1 thread | IQR, run 1 |
|---|---|---|---|---|---|---|
| PKF | prior mean | −1615.0006 | 63.0 ms | 63.2 ms | 61.8 ms | 61.1–67.5 ms |
| PKF | mode-file point | −1663.9454 | 59.3 ms | 59.4 ms | 60.0 ms | 58.5–60.9 ms |
| IVF | prior mean | −1610.3669 | 95.3 ms | 96.1 ms | 94.0 ms | 94.5–96.0 ms |
| IVF | mode-file point | −1660.9589 | 96.2 ms | 97.8 ms | 94.3 ms | 95.5–97.7 ms |

One thread is as fast as ten: at this model size the time isn't spent in multithreaded linear
algebra. The 1-thread figures are the fair comparison for a Julia run pinned to one thread.

Setup: Apple M4 (10 cores), 16 GB, macOS 27.3; MATLAB R2026a Update 3 (26.1.0.3276743),
`maxNumCompThreads` 10 (runs 1 and 2) or 1; Dynare 7.2 (`/Applications/Dynare/7.2-arm64`).
1-minute load averages before the runs: 2.15, 2.25 and 3.96 (1 thread). Running at the same time: the two idle MATLAB MCP server
processes, and macOS's `biomesyncd` at about 97% of one core.

Julia: not yet; Dynare.jl has no OccBin support.
