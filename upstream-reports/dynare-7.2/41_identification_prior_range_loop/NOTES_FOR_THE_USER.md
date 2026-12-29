# Notes on this report (not for posting)

- Confirmed here on stock 7.2 (MATLAB R2026a, arm64), with the reproducer only; the patch was tested on it and not on Dynare's test suite.
- pydynare's `DYNARE_BUGS.md`: nothing found on this fault (searched by file name and by words, not read in full).
- `run_fixed.sh` runs the patched version only, since the stock one never ends.
- The line `STOPPED after 61 s ...` in the output comes from the script that ran MATLAB and ended it.
- `dprior` is a class: the patched file must be beside the other files of `@dprior` (the script copies the folder).
- Check before posting: that the lines quoted are still in `master` (I could not see it: it may have fixed this already), and the open and closed issues of the Dynare GitLab for the file name.
