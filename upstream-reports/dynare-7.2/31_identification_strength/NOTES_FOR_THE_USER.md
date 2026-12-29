# Notes on this report (not for posting)

- Confirmed here on stock 7.2 (MATLAB R2026a, arm64), with the reproducer only; the patch was tested on it and not on Dynare's test suite.
- pydynare's `DYNARE_BUGS.md`: nothing found on this fault (searched by file name and by words, not read in full).
- Not in the report: when the information matrix is singular, `analysis.m` (lines 334-338) divides by it, and the norms `si_d*norm` of rows that depend on parameters that are not identified are rounding errors (seen in the port's parity folder `identification_strength` with Smets and Wouters). I have no small example where it changes something a user reads.
- Also by reading only: `min(eig(AHess))<-tol_rank` with the default `tol_rank='robust'` compares with characters (pydynare #102).
- Check before posting: that the lines quoted are still in `master` (I could not see it: it may have fixed this already), and the open and closed issues of the Dynare GitLab for the file name.
