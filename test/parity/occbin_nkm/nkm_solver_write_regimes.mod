// OccBin solver, then occbin_write_regimes of the simulation: the model and shocks of
// ../occbin_solver/nkm_solver.mod (Dynare 7.2's tests/occbin/filter/NKM_common.inc, unchanged;
// see README.md). Copyright (C) Dynare Team, GPL-3+.
@#include "NKM_common.inc"

shocks(surprise);
var epss; periods 1, 8; values 6, 1;
var epsg; periods 3; values -2;
var epsi; periods 12; values 0;
end;

occbin_setup;
occbin_solver(simul_periods=100);
occbin_write_regimes;
occbin_write_regimes(simul, filename=nkm_solver_regimes_named);
occbin_write_regimes(simul, periods=10, filename=nkm_solver_regimes_periods10);
