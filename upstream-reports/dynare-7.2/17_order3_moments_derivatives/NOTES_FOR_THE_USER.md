# Notes on this report (not for posting)

- Confirmed here on stock 7.2 (MATLAB R2026a, arm64), with the reproducer only; the patch was tested on it and not on Dynare's test suite.
- pydynare's `DYNARE_BUGS.md` lists it as #879 (both parts): its author may post it. Agree with them who does.
- The options `tol_rank=1e-6, tol_deriv=1e-5` keep the ranks away from the noise of the finite differences (the smallest singular value of an exact Jacobian is a rounding error).
- The entry of pydynare also says that `E_xrd` and `dE_xrd` stay at zero. I did not look into that.
- Check before posting: that the lines quoted are still in `master` (I could not see it: it may have fixed this already), and the open and closed issues of the Dynare GitLab for the file name.
