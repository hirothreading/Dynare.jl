# Notes on this report (not for posting)

- Confirmed here on stock 7.2 (MATLAB R2026a, arm64).
- pydynare's `DYNARE_BUGS.md`: nothing found on this fault (searched by file name and by words, not read in full).
- Whether the gradient is right with missing observations and the univariate filter: in the port's parity folder `analytic_derivation` it agrees with finite differences. Not checked again here.
- `analytic_derivation_mode` is not in the grammar of `estimation`, so the file sets it in `options_`: a maintainer may say that mode -1 is not supported there.
- Check before posting: that the lines quoted are still in `master` (I could not see it: it may have fixed this already), and the open and closed issues of the Dynare GitLab for the file name.
