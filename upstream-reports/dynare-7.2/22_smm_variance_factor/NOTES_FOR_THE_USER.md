# Notes on this report (not for posting)

- Confirmed here on stock 7.2 (MATLAB R2026a, arm64), with the reproducer only; the patch was tested on it and not on Dynare's test suite.
- pydynare's `DYNARE_BUGS.md` lists it as #454 (the wrong field name; not the direction of the two corrections): its author may post it. Agree with them who does.
- The two references are from memory: check them (the formula is standard, and the experiment supports it independently).
- The experiment is one model with 300 samples: the ratios have a sampling error of about 4 %. With `simulation_multiple=5` the stock test rejects in 5.0 % of the samples, which looks right by chance: GMM on the same data rejects in 3.0 % (the statistic is a little small in samples of 1000 periods), and so does SMM with the patch, within the sampling error.
- The factor supposes that the simulated series is as long as `simulation_multiple*nobs`, as in `run.m`; with missing observations the port did not look into it.
- The patch also changes the standard errors of every SMM estimation: tell the maintainers.
- Check before posting: that the lines quoted are still in `master` (I could not see it: it may have fixed this already), and the open and closed issues of the Dynare GitLab for the file name.
