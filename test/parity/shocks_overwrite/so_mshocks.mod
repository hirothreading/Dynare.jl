// mshocks(overwrite) resets the deterministic shocks only (M_.det_shocks), not the covariances.
@#include "so_model.inc"
mshocks(overwrite);
var u;
periods 1:2;
values 1.5;
end;
stoch_simul(order=1, irf=0, nograph, conditional_variance_decomposition=[1 4]);
