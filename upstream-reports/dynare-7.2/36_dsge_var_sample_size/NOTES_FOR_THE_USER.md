# Notes on this report (not for posting)

- Confirmed here on stock 7.2 (MATLAB R2026a, arm64), with the reproducer only; the patch was tested on it and not on Dynare's test suite.
- pydynare's `DYNARE_BUGS.md`: nothing found on this fault (searched by file name and by words, not read in full).
- The patch changes the likelihood and so the marginal densities of every DSGE-VAR estimation. A maintainer may ask whether conditioning on the initial observations was intended to count them; the case with an infinite weight answers that, since no choice of prior is involved.
- `PosteriorIRF.m` and the other files that use `nobs` with a DSGE-VAR were not checked.
- In the same area, seen in the port and not in the report: `dynare_estimation_init.m` (lines 547-550) sets `options_.noconstant = 0` in both branches of its test, so the VAR always has a constant.
- Check before posting: that the lines quoted are still in `master` (I could not see it: it may have fixed this already), and the open and closed issues of the Dynare GitLab for the file name.
