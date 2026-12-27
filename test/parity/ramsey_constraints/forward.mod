/* Dynare's tests/lmmcp/purely_forward.mod without check and its own test at the end (see SOURCE.md): a model without lags. */
// Regression test for bug #1720 (in the purely forward case)
// Also tests the obsolete “mcp” tag syntax
var y;
varexo eps;
model;
  [ mcp='y>1' ]
  y = sqrt(y(1))*exp(eps);
end;
initval;
  y = 1;
end;
steady;
shocks;
    var eps;
    periods 1 10;
    values 1 -1;
end;
perfect_foresight_setup(periods=20);
perfect_foresight_solver(lmmcp);
