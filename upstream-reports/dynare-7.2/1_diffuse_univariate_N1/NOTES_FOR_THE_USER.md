# Notes on report 1 (not for posting)

- Run here: the reproducer on stock 7.2 and with `fix.patch`, each with `kalman_algo` 4 and 3 (`kalman_algo=3` by changing that one option; same tables).
- **OccBin was not run in this task.** That it uses this smoother is read from `DsgeSmoother.m`, and the report says "from the code".
- From reading only, not in the report: with OccBin, `smoothed_state_uncertainty` and an MCMC, `prior_posterior_statistics_core.m` (lines 273-292) draws the initial state of each draw from the period-0 variance, which is built from the same `N_1`.
- The equation reference is the one written in Dynare's own comment. I did not have the papers, so check it if you want to cite them directly; the argument in the report does not depend on it.
- Merge request !2577 (merged 2026-03-05, "Diffuse smoother bug fixes correcting state uncertainty") changed the same recursion (sign in `N_2`, `Pstar1`/`Pinf1` in `V`). Its changes are in 7.2; this bug is another one. A maintainer may think that it was fixed there.
- Why their tests miss it: from reading its opening lines, the model of the test added by !2577 has a single observed variable, which loads on the unit root from the first period.
- Possible objection: "negative variances are rounding". They are not: -0.5 in a model with unit variances.
- I found no open or closed issue with this file name that describes it (public issue search, title and description, 2026-12-25). Closed issue #1339 concerns the same file, from 2016; I saw only its title.
- `run_fixed.sh` made the two outputs. It is for you, not for the issue.
