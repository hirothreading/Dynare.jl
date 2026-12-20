// Second file of the two-file use of smoother2histval (see README.md): perfect foresight from the
// initial conditions written by smoother2histval(period=42, outfile=nkm_histval_42) in
// nkm_pkf_smoother_histval_outfile.mod. The model is Dynare 7.2's tests/occbin/filter/NKM_common.inc,
// unchanged. Atkinson, Richter and Throckmorton (2019), "The zero lower bound and estimation
// accuracy", Journal of Monetary Economics. Copyright (C) Dynare Team, GPL-3+.
@#include "NKM_common.inc"

histval_file(filename=nkm_histval_42);
perfect_foresight_setup(periods=20);
perfect_foresight_solver;
