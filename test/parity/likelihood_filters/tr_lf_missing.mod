// likelihood_filters fixture model (README.md): the trend model, y and infl observed, missing observations (tr_data_missing.csv, written by make_fixtures.m).
@#include "tr_common.inc"

observation_trends;
  y (g);
end;

varobs y infl;

estimation(datafile='tr_data_missing.csv', first_obs=2, diffuse_filter, mode_compute=0, mh_replic=0, plot_priors=0, nograph, nodiagnostic);
