# Notes on this report (not for posting)

- Confirmed here with the preprocessor of the 7.2 package (macOS arm64). The place in `ExprNode.cc` comes from PORTING_STATUS.md; the installed package has no C++ source and I didn't read it.
- pydynare's `DYNARE_BUGS.md`: nothing found on this fault (searched by file name and by words, not read in full). Its #409 is another fault of the same JSON: a stray quote (`"period2" :1"`), which makes the file invalid. Post them together, and agree with its author on #409.
- It matters only for programs that read the JSON (Dynare.jl, pydynare, dynare tools), not for MATLAB users.
- Check before posting: that the lines quoted are still in `master` (I could not see it: it may have fixed this already), and the open and closed issues of the Dynare GitLab for the file name.
