# Notes (not for posting)

**Posted on 2026-12-27** at the user's request, from his account, as issue 6421 of OpenMathLib/OpenBLAS
(`https://github.com/OpenMathLib/OpenBLAS/issues/6421`), with the text of `REPORT.md` and the patch inline. Its issues
were searched first: #1782 and #2247 (2018, 2019) are about the default allocator; nothing on the thread-local one.

- Where: an issue at `https://github.com/OpenMathLib/OpenBLAS/issues` with `REPORT.md` as the text and
  `tls_nolock.patch` attached (a copy of `benchmark/blas/openblas_tls_nolock.patch`). A pull request could follow if
  the maintainers want the change in this form.
- Checked on 2026-12-27: the lock sites are unchanged in OpenBLAS's develop branch (commit `72195b1`), and the patch
  applies there (`patch --dry-run`). Search the open issues for "USE_TLS" before posting, in case it is already
  reported: not done.
- The figures are those of `benchmark/RESULTS.md` (sections of 2026-12-26 and 2026-12-27): "A" is NKM with the
  piecewise Kalman filter, "B" and the Hessian are Smets and Wouters (2007). The first table is the agent's
  measurement, not repeated by the lead; the second is the lead's.
- "A `USE_TLS=1` build gained little" is the agent's measurement of 2026-12-26; its numbers were not kept.
- There is no stand-alone reproducer in C. The maintainers may ask for one: a loop of small `dgemm` calls in N
  pthreads, timed against N. Not written.
- The report says "we": change it to your own wording, and say who you are if you like.
