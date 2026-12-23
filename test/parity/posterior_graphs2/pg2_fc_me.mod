// Posterior graphs fixture model (see README.md): the forecast command with measurement errors (fs2000 as
// ../forecast/fs_fc_me.mod), graph_format=(eps,pdf), conf_sig=0.8.
@#include "fs2000_common.inc"
shocks;
var gy_obs; stderr 0.002;
var gp_obs; stderr 0.001;
end;

stoch_simul(order=1, irf=0, noprint);
forecast(periods=5, conf_sig=0.8, graph_format=(eps,pdf)) gy_obs c gp_obs;
