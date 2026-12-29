# Notes on this report (not for posting)

- Confirmed here on stock 7.2 (MATLAB R2026a, arm64), with the reproducer only; the patch was tested on it and not on Dynare's test suite.
- pydynare's `DYNARE_BUGS.md`: nothing found on this fault (searched by file name and by words, not read in full).
- With the patch the solver goes on with the homotopy, which fails too; hence `status = 0` and the residual of its last attempt.
- The tolerance is absolute (`options_.dynatol.f`, 1e-5 by default). A linear model in very large units could have a rounding residual above it; a maintainer may prefer a relative test.
- Whether MATLAB returns finite numbers for a singular sparse matrix depends on the matrix: another singular model I tried gave `NaN`, and the solver reported the failure.
- Check before posting: that the lines quoted are still in `master` (I could not see it: it may have fixed this already), and the open and closed issues of the Dynare GitLab for the file name.
