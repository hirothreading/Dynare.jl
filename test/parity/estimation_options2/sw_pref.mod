// estimation_options2 fixture model (see README.md): Smets and Wouters (2007) with the constants of the
// measurement equations set to zero and not estimated, so that prefilter = 1 is allowed (zero steady
// state of the observed variables). Smoother at the initial values (mode_compute = 0, no mode file).
@#include "sw2007_common.inc"

ctrend = 0;
constepinf = 0;
constebeta = 0;
constelab = 0;

estimated_params_remove;
ctrend;
constepinf;
constebeta;
constelab;
end;

estimation(datafile='usmodel_data.csv', first_obs=1, mh_replic=0, plot_priors=0, nograph, nodiagnostic, mode_compute=0, smoother, consider_all_endogenous, prefilter=1, filter_step_ahead=[1:2], filter_covariance);
