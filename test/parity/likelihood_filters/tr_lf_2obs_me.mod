// likelihood_filters fixture model (README.md): the trend model, y and infl observed, uncorrelated measurement errors.
@#include "tr_common.inc"

observation_trends;
  y (g);
end;

varobs y infl;

shocks;
var y; stderr 0.3;
var infl; stderr 0.1;
end;

estimation(datafile='data.csv', first_obs=2, diffuse_filter, mode_compute=0, mh_replic=0, plot_priors=0, nograph, nodiagnostic);
