# Notes on this report (not for posting)

- Confirmed here on stock 7.2.
- `cmaes.m` is Nikolaus Hansen's code, shipped by Dynare: the line may come from the original. Check the current upstream `cmaes.m`; a maintainer may ask to report it there.
- Dynare sets `StopOnEqualFunctionValues` from the default, so users can't turn it off through `optim` (only the keys listed in case 9 are passed on).
- With the patch a search whose first generations fail entirely is still stopped, by other criteria (flat history, `tolfun`).
- With `osr` (`opt_algo=9`) from a start without solution I saw the same: stock stopped early by `equalfunvals`; in that run the patched search ran longer and also found nothing.
- pydynare: nothing found.
- Check before posting: that the lines quoted are still in `master` (I could not see it), and the Dynare GitLab's open and closed issues for the file name.
