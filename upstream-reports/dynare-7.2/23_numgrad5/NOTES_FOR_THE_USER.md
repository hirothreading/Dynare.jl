# Notes on this report (not for posting)

- Confirmed here on stock 7.2 (MATLAB R2026a, arm64), with the reproducer only; the patch was tested on it and not on Dynare's test suite.
- pydynare's `DYNARE_BUGS.md`: nothing found on this fault (searched by file name and by words, not read in full). Its entry #19 concerns `numgrad3_.m`.
- The step here is 1e-2, to make the error visible. With the default step (`options_.gradient_epsilon`, 1e-6) it is small: 2e-6 times the second derivatives. So a small fault, and an easy one to fix.
- Check before posting: that the lines quoted are still in `master` (I could not see it: it may have fixed this already), and the open and closed issues of the Dynare GitLab for the file name.
