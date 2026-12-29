# Notes on this report (not for posting)

- Confirmed here on stock 7.2 (MATLAB R2026a, arm64), with the reproducer only; the patch was tested on it and not on Dynare's test suite.
- pydynare's `DYNARE_BUGS.md`: nothing found on this fault (searched by file name and by words, not read in full). Its entry #985 concerns `check_for_calibrated_covariances.m` too, but another case (no correlation estimated: the calibrated covariance of the shocks is dropped).
- The other reading is that the likelihood should keep the correlation constant and the derivatives are right. `check_for_calibrated_covariances.m` is explicit about the covariance, so I took the likelihood as the reference.
- The line numbers of `dsge_likelihood.m` are those of the file of the release (the installed copy here has a local patch elsewhere in the file; the run used the original).
- Check before posting: that the lines quoted are still in `master` (I could not see it: it may have fixed this already), and the open and closed issues of the Dynare GitLab for the file name.
