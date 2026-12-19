// OccBin solver parity: one constraint (the ZLB). The model is Dynare 7.2's
// tests/occbin/filter/NKM_common.inc, unchanged (see README.md): Atkinson, Richter and
// Throckmorton (2019), "The zero lower bound and estimation accuracy", Journal of Monetary
// Economics. Copyright (C) Dynare Team, GPL-3+.
// The surprise shocks below are chosen so that the ZLB binds from period 2 to 7 when the
// first shock hits, and the solver re-solves when the shocks at periods 3 and 8 arrive. The zero
// shock at period 12 only extends the shock sequence to 12 periods (see README.md).
@#include "NKM_common.inc"

shocks(surprise);
var epss; periods 1, 8; values 6, 1;
var epsg; periods 3; values -2;
var epsi; periods 12; values 0;
end;

occbin_setup;
occbin_solver(simul_periods=100);
