# Notes on this report (not for posting)

- Confirmed here on stock 7.2 (MATLAB R2026a, arm64), with the reproducer only; the patch was tested on it and not on Dynare's test suite.
- pydynare's `DYNARE_BUGS.md`: nothing found on this fault (searched by file name and by words, not read in full).
- A third fault, from the port's parity folder `params_derivs` and not in the report: `objective.m` passes `[]` for `estim_params_`, so that `analytic_derivation_mode=-1` and `-2` stop with `Unrecognized field name "param_vals"` (`get_perturbation_params_derivs.m`, line 253).
- Check before posting: that the lines quoted are still in `master` (I could not see it: it may have fixed this already), and the open and closed issues of the Dynare GitLab for the file name.
