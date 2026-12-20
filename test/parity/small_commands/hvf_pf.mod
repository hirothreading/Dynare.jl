// small_commands fixture model (see README.md).
@#include "small2_common.inc"
histval_file(datafile='hv_nodates.csv', first_obs=3);
perfect_foresight_setup(periods=8);
perfect_foresight_solver;
