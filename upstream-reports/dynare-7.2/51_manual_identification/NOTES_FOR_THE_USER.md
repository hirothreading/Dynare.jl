# Notes on this report (not for posting)

- Confirmed here on stock 7.2 (MATLAB R2026a, arm64). The manual is the HTML one of the package.
- pydynare's `DYNARE_BUGS.md`: nothing found on this fault (searched by file name and by words, not read in full).
- `periods` is described for the case where the analytic Hessian is not available. It is also the length of the simulated sample behind the analytic one: cases 4 and 5 of the file (50 and 300 periods) give information on `rho` of 124 and 824. Not in the report; could be added.
- That `advanced=1` and `no_identification_reducedform` behave like this was read in the code, not run.
- Check before posting: that the lines quoted are still in `master` (I could not see it: it may have fixed this already), and the open and closed issues of the Dynare GitLab for the file name.
