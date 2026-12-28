// A static model: neither lags nor leads (that of test/parity/no_lags/static.mod, with a steady_state_model block). Tests of params_derivs (README.md)
var y n w;
varexo e u;
parameters alpha chi eta;
alpha = 0.33; chi = 1.5; eta = 0.4;
model;
  y = exp(e)*n^(1 - alpha);
  w = (1 - alpha)*y/n;
  w = exp(u)*n^chi*y^eta;
end;
steady_state_model;
  n = (1 - alpha)^(1/(chi + alpha + (1 - alpha)*eta));
  y = n^(1 - alpha);
  w = (1 - alpha)*y/n;
end;
