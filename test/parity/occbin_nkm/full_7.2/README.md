# Dynare 7.2's OccBin estimation test, unchanged

`NKM.mod`, `NKM_common.inc`, `dataobsfile.mat` and `NKM_mh_mode_saved.mat` from
`tests/occbin/filter/` at tag `7.2` of https://git.dynare.org/Dynare/dynare (Dynare Team, GPL-3+),
byte for byte; the sha256 sums are in `../README.md` (checked again on 2026-12-20).
`dataobsfile.mat` is a MATLAB v7.3 (HDF5) file.

This is the reference model for OccBin estimation testing (CLAUDE.md). The cleaned-up models of
`../` (`nkm_pkf.mod`, `nkm_ivf.mod`, ...) take its model and estimation setup. The goal of phase 1
of the completion plan (`PORTING_STATUS.md`) is that every Dynare command in `NKM.mod` runs in
Dynare.jl and matches MATLAB Dynare 7.2: the PKF and IVF estimations with `smoother`,
`smoother_redux`, `consider_all_endogenous`, `filter_step_ahead`, `smoothed_state_uncertainty`,
`.mat` data and mode files, `mh_replic = 50`, `smoother_inversion_filter`, `smoother2histval` and
`occbin_write_regimes`. Its inline MATLAB code (`occbin.forecast`, `occbin.irf`, `occbin.plot_*`,
figures, the `pdflatex` call) is MATLAB, not Dynare commands, and is out of scope.
