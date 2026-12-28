# Notes on this report (not for posting)

- Confirmed here on stock 7.2, both the solver alone and the engine (retcode 62 against 0 with a rule that satisfies the model equations to 1e-12).
- The problem of the second part was found by a random search (small integer-like matrices). The same search also gave the opposite case: the installed code returns a rule where the corrected one ends with info 62. So the fault changes which fixed point, if any, the iterations reach; don't claim that the patch always finds a solution.
- The engine part calls `discretionary_policy_engine` directly, not through a `.mod` file. I did not construct a `.mod` file that shows it.
- pydynare: its #320 concerns both solvers failing; nothing on this.
- Check before posting: that the lines quoted are still in `master` (I could not see it), and the Dynare GitLab's open and closed issues for the file name.
