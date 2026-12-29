# Notes on this report (not for posting)

- Confirmed here on stock 7.2 (MATLAB R2026a, arm64), with the reproducer only; the patch was tested on it and not on Dynare's test suite.
- pydynare's `DYNARE_BUGS.md`: nothing found on this fault (searched by file name and by words, not read in full).
- It is the longest patch of this group (three files). A maintainer may prefer another form; the report stands without it.
- The size of the error depends on the model: in the port's tests the integral was between 0.70 and 1.57 times the variance in two other models, and right to 6e-5 in a New Keynesian one. No rank changed in the cases tested there: say so if asked how much it matters.
- In `get_jacobians.m` the same file has the faults of reports 18; the patches don't overlap, but post 15, 17 and 18 as a group.
- Check before posting: that the lines quoted are still in `master` (I could not see it: it may have fixed this already), and the open and closed issues of the Dynare GitLab for the file name.
