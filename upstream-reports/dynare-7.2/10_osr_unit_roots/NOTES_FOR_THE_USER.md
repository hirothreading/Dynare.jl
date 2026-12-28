# Notes on this report (not for posting)

- Confirmed here on stock 7.2 (both faults).
- First fault: nothing found in pydynare's list. Second: **pydynare #90**, credited in the report. It could be posted separately or left to pydynare's author.
- Whether `u` has zero entries depends on the directions `lyapunov_symm` returns: with unit roots that mix into a variable, `any` and `all` agree by luck. Here each random walk is its own direction.
- `print_info` behaviour with the second patch: a maintainer may prefer a warning.
- Check before posting: that the lines quoted are still in `master` (I could not see it), and the Dynare GitLab's open and closed issues for the file name.
