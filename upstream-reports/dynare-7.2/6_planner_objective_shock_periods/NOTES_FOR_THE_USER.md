# Notes on this report (not for posting)

- Confirmed here on stock 7.2 (the four cases).
- This is the approximated welfare (order 1 or 2) after `stoch_simul`, not the perfect foresight branch, which uses `oo_.endo_simul` and does not have this fault. (The task called it "welfare under perfect foresight".)
- Seen by reading, not run and not in the report: a period-1 shock on a `varexo_det` would be written into the `varexo` of the same number, since `exo_id` counts within its own type.
- pydynare: nothing found on `get_initial_state` (its entry 80 concerns `det_shocks` in forecasts, a different fault).
- Check before posting: that the lines quoted are still in `master` (I could not see it), and the Dynare GitLab's open and closed issues for the file name.
