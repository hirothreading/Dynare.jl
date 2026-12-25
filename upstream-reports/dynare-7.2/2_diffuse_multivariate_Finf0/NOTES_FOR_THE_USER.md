# Notes on report 2 (not for posting)

- **One report, not two.** The four errors are in one file, in the same branch of the same algorithm, and share the reproducer and the check. The smoothed variables come out right only with errors 1, 2 and 4 corrected, the variances only with 3 and 4, so separate reports would each show results that stay wrong after their fix.
- Run here: stock, all four changes, each change alone, and each change left out (numbers at the end of `output_fixed.txt`).
- The two points under "Seen from reading" are not corrected by `fix.patch`, and no run shows them.
- The equation references are those in Dynare's own comments; I did not have the papers.
- The measurement error on `y` and the variable `x` are there on purpose. In a first version without them, errors 2 and 3 left no trace in the printed numbers. If a maintainer simplifies the model, that can happen again.
- The line in the diff that sets `atilde` replaces the line that set `a(:,t+1)`, because line 248 sets it for every case.
- **Open merge request !2719** ("Kalman filters and smoothers: single factorization of F, ...", 2026-12-11) edits this file, close to error 1. I read its diff of this file: it corrects none of the four, but the patch may need a rebase if it is merged first.
- `kalman_algo=3` is what `diffuse_filter` selects unless `kalman_algo=4` is given (`DsgeSmoother.m`, lines 212-215).
- `run_fixed.sh` made the two tables. It is for you, not for the issue.
