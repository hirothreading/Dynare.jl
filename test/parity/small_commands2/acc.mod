// set_param_value and set_shock_stderr_value (matlab/accessors): the values they leave
@#include "rbc.inc"
shocks;
var e; stderr 0.01;
var u; stderr 0.002;
end;
set_param_value('rho', 0.7);
set_shock_stderr_value('e', 2*0.015);
steady;
stoch_simul(order = 1, irf = 0, nofunctions, noprint);
save_params_and_steady_state('acc.txt');
