# Notes on this report (not for posting)

- Confirmed here on stock 7.2 (MATLAB R2026a, arm64), with the reproducer only; the patch was tested on it and not on Dynare's test suite.
- pydynare's `DYNARE_BUGS.md` lists it as #884 (cases 1 and 2): its author may post it. Agree with them who does. Nothing found there on cases 4 and 5; its entry #979 is the same `ghxx` error in `identification`.
- The manual says "For SMM and IRF matching, you can choose an arbitrary order": because of cases 1 and 2 nothing above 2 runs.
- Check before posting: that the lines quoted are still in `master` (I could not see it: it may have fixed this already), and the open and closed issues of the Dynare GitLab for the file name.
