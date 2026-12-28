# Notes on this report (not for posting)

- Confirmed here on stock 7.2: both orders, and the example with `R=0.02`.
- pydynare: nothing found on `dyn_ramsey_static.m`, the QR step or this example (searched DYNARE_BUGS.md).
- The patch is a choice of mine, tested on this small model only (not on Dynare's test suite). Pivoting can choose other rows from one solver iteration to the next; the roots are the same but the residual's scale changes. A maintainer may prefer another formula (for example a basis of the left null space of `A`).
- The example fault is small and could be a separate one-line report or a merge request.
- Check before posting: that the lines quoted are still in `master` (I could not see it), and the Dynare GitLab's open and closed issues for the file name.
