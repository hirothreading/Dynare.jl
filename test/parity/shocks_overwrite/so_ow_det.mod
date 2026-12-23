// shocks(overwrite) blocks: a block with a deterministic shock only (it resets the covariances too), a block
// with a correlation of a shock whose variance was reset to 0 (covariance 0, correlation 0.5 kept), a
// covariance of measurement errors, then a block without overwrite.
@#include "so_model.inc"
shocks(overwrite);
var e;
periods 1;
values 0.1;
end;
shocks(overwrite);
var u = 0.01;
corr e, u = 0.5;
var v; stderr 0.01;
var c; stderr 0.05;
var y, c = 0.0004;
end;
shocks;
var e; stderr 0.03;
var y; stderr 0.1;
end;
stoch_simul(order=1, irf=0, nograph, conditional_variance_decomposition=[1 4]);
