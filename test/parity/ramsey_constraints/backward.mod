/* Dynare's tests/lmmcp/purely_backward.mod without check and its own test at the end (see SOURCE.md): a model without leads. */
// Regression test for bug #1720 (in the purely backward case)
// Also tests the alternative (ASCII) representation for the perpendicular symbol
var y;
varexo eps;
parameters rho;
rho = 0.9;
model;
  y = y(-1)^rho*exp(eps) _|_ y>1;
end;
initval;
    y = 1;
  eps = 0;
end;
steady;
shocks;
    var eps;
    periods 1 10;
    values -1 1;
end;
perfect_foresight_setup(periods=20);
perfect_foresight_solver(lmmcp);
