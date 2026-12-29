# Notes on this report (not for posting)

- Confirmed here on stock 7.2 (MATLAB R2026a, arm64). The draws are random, with Dynare's default seed: cases 5 and 6 need some draws with `theta` below (or above) zero.
- pydynare's `DYNARE_BUGS.md` lists it as #106, #981, #978 and #826 (cases 1, 2, 4 and 6): its author may post it. Agree with them who does. Nothing found there on cases 3 and 5. Its #105 (the first draw has no minimal system) is another one, seen in the port with Smets and Wouters, not here.
- Corrections for all of them were written for the port's fixtures as text replacements (`test/parity/identification_strength/recorded_identification.m`). They could be turned into a merge request; the six cases are more than one report should fix at once.
- Seen by reading, not in the report: the printed report of a sample never has the minimal system (`display.m`, line 104, tests a field that a sample doesn't have); a sample saved in several files loses the norms of all but the last one.
- Check before posting: that the lines quoted are still in `master` (I could not see it: it may have fixed this already), and the open and closed issues of the Dynare GitLab for the file name.
