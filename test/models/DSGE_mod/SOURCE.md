# Source of this folder

A snapshot of https://github.com/hirothreading/DSGE_mod (a fork of Johannes Pfeifer's
https://github.com/JohannesPfeifer/DSGE_mod), commit `26c21f79e4c6a6b19b18e6330edc5b23489907a4`
(2026-03-31), GPL-3.0 (`LICENSE`). Copied unchanged, without the repository's `.github`
workflows and `.gitignore`.

The models were written for MATLAB Dynare 6.0 (see `README.md`). They are test material for
Dynare.jl: which of them run in Dynare.jl, and with which results against MATLAB Dynare 7.2, is
recorded in `PORTING_STATUS.md` as they are used. MATLAB helper files (`*_steadystate.m`, scripts)
are kept for the MATLAB side; Dynare.jl does not run MATLAB code.
