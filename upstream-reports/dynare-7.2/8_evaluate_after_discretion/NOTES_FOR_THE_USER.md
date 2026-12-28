# Notes on this report (not for posting)

- Confirmed here on stock 7.2.
- A linear model, or one with a zero Hessian, does not reach the failing branch.
- pydynare: nothing found (searched ghxx and planner).
- A first patch that only added `&& ~options_.discretionary_policy` to line 148 failed (`Unrecognized field name "ghs2"` in `th_autocovariances.m`); the report's patch was tested.
- Check before posting: that the lines quoted are still in `master` (I could not see it), and the Dynare GitLab's open and closed issues for the file name.
