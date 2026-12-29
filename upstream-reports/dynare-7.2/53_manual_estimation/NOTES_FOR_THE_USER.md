# Notes on this report (not for posting)

- Confirmed here on stock 7.2 (MATLAB R2026a, arm64): 1 to 5 by the runs above, 6 by a search of the package's files.
- pydynare's `DYNARE_BUGS.md`: nothing found on this fault (searched by file name and by words, not read in full).
- Other differences seen in the port and left out: the slice sampler starts one chain at the prior mode where the manual says a random point; `mixture_measurement_shocks` has no effect; `analytic_derivation` works with missing observations and the univariate filter (report 44); several options of the slice sampler are not in the manual.
- `initial_state_prior_std` is used as a variance, in spite of its name; the manual describes it as an element of the covariance matrix, which is right.
- Check before posting: that the lines quoted are still in `master` (I could not see it: it may have fixed this already), and the open and closed issues of the Dynare GitLab for the file name.
