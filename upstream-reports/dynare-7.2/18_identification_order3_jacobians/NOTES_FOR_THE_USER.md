# Notes on this report (not for posting)

- Confirmed here on stock 7.2 (MATLAB R2026a, arm64), with the reproducer only; the patch was tested on it and not on Dynare's test suite.
- pydynare's `DYNARE_BUGS.md` lists it as #880 (the first of the three; nothing found on the other two): its author may post it. Agree with them who does.
- The comparison of the spectrum shows the third fault only. The spectral density itself is wrong at order 3 for another reason (report 15), in both modes, so these numbers for `G` are not the right ones even with this patch.
- The second fault (`DYNAMIC`) is seen in the last line of the output: 2 nonzero elements before, 8 after.
- Check before posting: that the lines quoted are still in `master` (I could not see it: it may have fixed this already), and the open and closed issues of the Dynare GitLab for the file name.
