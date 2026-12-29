# Notes on this report (not for posting)

- Confirmed here on stock 7.2 (MATLAB R2026a, arm64), with the reproducer only; the patch was tested on it and not on Dynare's test suite.
- pydynare's `DYNARE_BUGS.md` lists it as #161, #967 and #160 (cases 1, 4, and 5 and 6): its author may post it. Agree with them who does. Nothing found there on cases 2 and 3.
- pydynare #162 (swapped arguments in the message about `shocks(learnt_in=...)`, `controlled_paths_by_period.m` line 113) is visible in the code and was seen in the port's tests; not in this report.
- Check before posting: that the lines quoted are still in `master` (I could not see it: it may have fixed this already), and the open and closed issues of the Dynare GitLab for the file name.
