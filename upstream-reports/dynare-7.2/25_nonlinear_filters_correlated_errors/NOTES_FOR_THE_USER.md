# Notes on this report (not for posting)

- Confirmed here on stock 7.2 (MATLAB R2026a, arm64), with the reproducer only; the patch was tested on it and not on Dynare's test suite.
- pydynare's `DYNARE_BUGS.md`: nothing found on this fault (searched by file name and by words, not read in full).
- Read this before posting: with the patch `nlkf` with cubature is *further* from the exact value (-277.5 against -274.3 before; exact -275.3). Its likelihood is a quadrature with a few nodes, so closeness there is no evidence either way. The evidence for the first point is algebra (`big_mat'*big_mat`) and `cpf`, where cubature and unscented give the same number with the patch and different ones without.
- `gmf` was corrected in the patch but is not in the reproducer.
- Check before posting: that the lines quoted are still in `master` (I could not see it: it may have fixed this already), and the open and closed issues of the Dynare GitLab for the file name.
