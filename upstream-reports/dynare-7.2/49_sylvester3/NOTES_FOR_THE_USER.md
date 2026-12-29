# Notes on this report (not for posting)

- Confirmed here on stock 7.2 (MATLAB R2026a, arm64), with the reproducer only; the patch was tested on it and not on Dynare's test suite.
- pydynare's `DYNARE_BUGS.md` lists it as #101 (the same diagnosis): its author may post it. Agree with them who does.
- I have no model where it changes a result of Dynare. The routine is called for the derivatives of the decision rule; at order 1 `c` is never larger than `a`, at orders 2 and 3 it is. `sylvester3a.m`, called after it, refines the solution and can hide the error.
- Check before posting: that the lines quoted are still in `master` (I could not see it: it may have fixed this already), and the open and closed issues of the Dynare GitLab for the file name.
