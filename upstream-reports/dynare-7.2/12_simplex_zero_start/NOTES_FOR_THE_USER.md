# Notes on this report (not for posting)

- Confirmed here on stock 7.2. The script stops the loop by an error after 2000 evaluations; only two distinct points are evaluated.
- The reproducer calls `dynare_minimize_objective` directly; I did not make an estimation file that shows it.
- pydynare: #22 concerns another fault of the same file (contraction randomization); nothing on this one.
- Check before posting: that the lines quoted are still in `master` (I could not see it), and the Dynare GitLab's open and closed issues for the file name.
