// occbin_graph parity: test/parity/occbin_solver/nkm_solver.mod (Dynare 7.2's NKM_common.inc, Dynare
// Team, GPL-3+, with surprise shocks and occbin_solver) followed by one occbin_graph command (README.md).
@#include "NKM_common.inc"

shocks(surprise);
var epss; periods 1, 8; values 6, 1;
var epsg; periods 3; values -2;
var epsi; periods 12; values 0;
end;

occbin_setup;
occbin_solver(simul_periods=100);

occbin_graph(noconstant) c epsg inom;
