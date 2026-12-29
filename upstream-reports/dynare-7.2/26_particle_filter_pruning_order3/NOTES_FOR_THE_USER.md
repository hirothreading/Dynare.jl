# Notes on this report (not for posting)

- Confirmed here on stock 7.2 (MATLAB R2026a, arm64), with the reproducer only; the patch was tested on it and not on Dynare's test suite.
- pydynare's `DYNARE_BUGS.md`: nothing found on this fault (searched by file name and by words, not read in full).
- The effect here is about 0.7 log points, from the first periods: it depends on how persistent the states are.
- `auxiliary_particle_filter.m`, line 82, has the same line, but that filter stops at order 3 with pruning for another reason (`Unrecognized function or variable 'ghx'`, line 86; pydynare #877). Could be mentioned in the same issue.
- Check before posting: that the lines quoted are still in `master` (I could not see it: it may have fixed this already), and the open and closed issues of the Dynare GitLab for the file name.
