// The data of the s2h_* models (s2h_data.csv, written by make_s2h_fixtures.m). See README.md.
@#include "s2h_common.inc"
set_dynare_seed(7);
stoch_simul(order=1, periods=120, drop=0, irf=0, nomoments, nograph, nofunctions);
