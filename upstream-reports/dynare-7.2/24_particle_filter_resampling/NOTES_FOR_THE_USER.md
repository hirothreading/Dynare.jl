# Notes on this report (not for posting)

- Confirmed here on stock 7.2 (MATLAB R2026a, arm64), with the reproducer only; the patch was tested on it and not on Dynare's test suite.
- pydynare's `DYNARE_BUGS.md` lists it as #377, #382 and #386 (one each): its author may post it. Agree with them who does.
- The differences that remain with the patch (up to about 2) are the sampling error of 2000 to 10000 particles.
- `threshold=1` shows that the threshold is a separate fault: with the stock file it still does not resample in every period.
- `residual_resampling.m` and the online filter were not looked at.
- Check before posting: that the lines quoted are still in `master` (I could not see it: it may have fixed this already), and the open and closed issues of the Dynare GitLab for the file name.
