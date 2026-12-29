# Notes on this report (not for posting)

- Confirmed here on stock 7.2 (MATLAB R2026a, arm64), with the reproducer only; the patch was tested on it and not on Dynare's test suite.
- pydynare's `DYNARE_BUGS.md`: nothing found on this fault (searched by file name and by words, not read in full). Its entry #365 concerns the calls of `set_init_state` in the same file.
- The reproducer calls `slice_sampler` directly with an artificial density. I did not make an estimation file that shows the loop.
- By reading only: with `fast_likelihood_evaluation_for_rejection`, line 146 evaluates `theta` in the place of `candidate`, so that `use_prior_draws` accepts candidates whatever their density.
- Check before posting: that the lines quoted are still in `master` (I could not see it: it may have fixed this already), and the open and closed issues of the Dynare GitLab for the file name.
