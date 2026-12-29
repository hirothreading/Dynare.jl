# Notes on this report (not for posting)

- Confirmed here on stock 7.2 (MATLAB R2026a, arm64).
- pydynare's `DYNARE_BUGS.md`: nothing found on this fault (searched by file name and by words, not read in full).
- The factor 0.1 in the equation is there on purpose: without it the residual is 1e-5, above the tolerance, and the derivatives are right. In the port's tests fs2000 with an `initval` block has the fault without any such scaling, for some parameters (`test/parity/params_derivs`).
- Modes -1 and -2 are not the default. Mode -2 is chosen by Dynare itself when the `steady_state_model` block changes parameters, but then the steady state is not numerical.
- Check before posting: that the lines quoted are still in `master` (I could not see it: it may have fixed this already), and the open and closed issues of the Dynare GitLab for the file name.
