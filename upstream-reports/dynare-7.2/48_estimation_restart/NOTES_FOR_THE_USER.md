# Notes on this report (not for posting)

- Confirmed here on stock 7.2 (MATLAB R2026a, arm64), with the reproducer only; the patch was tested on it and not on Dynare's test suite.
- pydynare's `DYNARE_BUGS.md` lists it as #363 and #472 (cases 1 and 3): its author may post it. Agree with them who does. Nothing found there on the old mode file.
- Case 3 sets `options_.cova_compute = 1` between the two commands because the option of the first one stays in `options_`.
- Case 4 writes the old mode file by hand (`xparam1`, `hh`), as I had no real one.
- Check before posting: that the lines quoted are still in `master` (I could not see it: it may have fixed this already), and the open and closed issues of the Dynare GitLab for the file name.
