// NKM: the dseries .mat written by smoother2histval(outfile=nkm_histval_42) (made by make_fixtures.m from ../occbin_nkm/nkm_pkf_smoother_histval_outfile.mod)
@#include "NKM_common.inc"
histval_file(datafile='nkm_histval_42.mat');
stoch_simul(order=1, irf=0, nograph);
forecast(periods=6, nograph);
