// The model of ../osr/osr_example.mod with constants: the steady state of inflation depends on the parameters of the rule and is not zero. Test of
// osr(analytic_derivation) (README.md)
var y inflation r;
varexo y_ inf_;
parameters delta sigma alpha kappa gammax0 gammac0 gamma_y_ gamma_inf_;
delta = 0.44; kappa = 0.18; alpha = 0.48; sigma = -0.06;
gammax0 = 0.2; gammac0 = 1.5; gamma_y_ = 8; gamma_inf_ = 3;
model(linear);
y = delta*y(-1) + (1-delta)*y(+1) + sigma*(r - inflation(+1) - 1) + y_;
inflation = alpha*inflation(-1) + (1-alpha)*inflation(+1) + kappa*(y - 0.5) + inf_;
r = 1 + gammax0*y(-1) + gammac0*inflation(-1) + gamma_y_*y_ + gamma_inf_*inf_;
end;
initval;
y = 0.5; inflation = -0.2; r = 0.8;
end;
shocks;
var y_; stderr 0.63;
var inf_; stderr 0.4;
end;
steady;
