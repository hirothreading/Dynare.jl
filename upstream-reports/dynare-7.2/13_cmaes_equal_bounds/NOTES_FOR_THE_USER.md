# Notes on this report (not for posting)

- Confirmed here on stock 7.2: `dynare equal_bounds` did not return in the time I let it run (see `output_stock.txt`), and the loop alone runs 1e6 steps with no exit.
- No patch: choose between an error and holding the parameter fixed.
- pydynare: nothing found on equal bounds or these warnings (#25, #797, #798 are other CMA-ES faults).
- The warnings are a small separate matter; a maintainer may like it better as its own one-line issue.
- Check before posting: that the lines quoted are still in `master` (I could not see it), and the Dynare GitLab's open and closed issues for the file name.
