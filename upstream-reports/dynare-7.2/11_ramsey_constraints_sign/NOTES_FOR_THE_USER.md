# Notes on this report (not for posting)

- Confirmed here on stock 7.2 with `lmmcp`. PATH (`solve_algo=11`) was not run.
- I could not test a fix: the sign is set in the C++ preprocessor, and no patch is offered.
- pydynare: nothing found on `ramsey_constraints`.
- The manual's section of the block itself says nothing about the sign; check that no other page does (I searched `the-model-file.html` for "maximiz" only).
- `planner_objective` alone does not tell Dynare whether it is a loss or a utility; a maintainer may answer that it is documented elsewhere that Ramsey constraints assume minimization. Search the forum/GitLab before posting.
- Check before posting: that the lines quoted are still in `master` (I could not see it), and the Dynare GitLab's open and closed issues for the file name.
