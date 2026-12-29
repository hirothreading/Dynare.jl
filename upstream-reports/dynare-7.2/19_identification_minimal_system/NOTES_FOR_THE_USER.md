# Notes on this report (not for posting)

- Confirmed here on stock 7.2 (MATLAB R2026a, arm64), with the reproducer only; the patch was tested on it and not on Dynare's test suite.
- pydynare's `DYNARE_BUGS.md` lists it as #729 (the same diagnosis): its author may post it. Agree with them who does.
- The sentence on Smets and Wouters comes from the port's parity folder (`test/parity/identification`: rank 281 of 281 with the stock file, 279 with the correction, pairs `[cmap, crhopinf]` and `[cmaw, crhow]`), measured there in MATLAB and not run again for this report.
- Dynare's test suite has `cgg_criteria_differ.mod`, whose title says that the criteria differ due to numerical errors: in the port's runs they agree with this correction. Worth telling the maintainers.
- Check before posting: that the lines quoted are still in `master` (I could not see it: it may have fixed this already), and the open and closed issues of the Dynare GitLab for the file name.
