// Smets and Wouters (2007) with four estimated parameters and 80 observations (../simplex/sw_four.mod): the first model of the
// comparison of sw_restricted.mod. sw2007_model.inc: ../sw2007/sw2007_common.inc down to its estimated_params block (cut by
// run_matlab.sh and the test). The mode file is that of a search of MATLAB with mode_compute=4 (make_fixtures.m).
@#include "sw2007_model.inc"
estimated_params;
stderr ea,0.4618,0.01,3,INV_GAMMA_PDF,0.1,2;
stderr em,0.2397,0.01,3,INV_GAMMA_PDF,0.1,2;
cprobp,0.7813,0.5,0.95,BETA_PDF,0.5,0.10;
crpi,1.7985,1.0,3,NORMAL_PDF,1.5,0.25;
end;
varobs dy dc dinve labobs pinfobs dw robs;
estimation(datafile='usmodel_data.csv', first_obs=1, nobs=80, mode_file=sw_full_mode, mode_compute=0, mh_replic=0, plot_priors=0, nograph, nodiagnostic);
