// Posterior graphs fixture model with the prior shapes that Smets and Wouters (2007) lacks (see README.md):
// ../priors_shocks/ps_model.inc (the SW2007 model without estimated_params) with inverse gamma 1 and 2 priors
// (also with an infinite variance), Weibull (also shifted), uniform (by bounds and by mean and standard
// deviation), normal truncated by p3 and p4, a gamma with shape below 1 (its density exceeds 10 at the end of
// the grid), and two estimated measurement errors. make_fixtures.m writes pg_priors_mode.mat (the initial
// values below, Hessian = identity) and runs the estimation command at that point.
@#include "ps_model.inc"

varobs dy dc dinve labobs pinfobs dw robs;

shocks;
var ea;
stderr 0.4618;
var eb;
stderr 1.8513;
var eg;
stderr 0.6090;
var eqs;
stderr 0.6017;
var em;
stderr 0.2397;
var epinf;
stderr 0.1455;
var ew;
stderr 0.2089;
end;

estimated_params;
stderr ea,0.4618,0.01,3,INV_GAMMA_PDF,0.1,2;
stderr eb,0.1818513,0.025,5,INV_GAMMA2_PDF,0.1,2;
stderr eg,0.6090,0.01,3,INV_GAMMA_PDF,0.5,inf;
stderr eqs,0.46017,0.01,3,INV_GAMMA2_PDF,0.5,inf;
stderr em,0.2397,0.01,3,WEIBULL_PDF,0.3,0.2;
stderr epinf,0.1455,0.01,3,UNIFORM_PDF,,,0,1;
stderr ew,0.2089,0.01,3,UNIFORM_PDF,0.5,0.25;
stderr dy,0.1,0.001,1,INV_GAMMA_PDF,0.1,2;
stderr dinve,0.2,0.001,2,GAMMA_PDF,0.2,0.1;
crhoa,.9676 ,.01,.9999,BETA_PDF,0.5,0.20;
crhob,.2703,.01,.9999,BETA_PDF,0.5,0.20;
crhog,.9930,.01,.9999,BETA_PDF,0.5,0.20;
crhoqs,.5724,.01,.9999,BETA_PDF,0.5,0.20;
crhoms,.3,.01,.9999,BETA_PDF,0.5,0.20;
crhopinf,.8692,.01,.9999,BETA_PDF,0.5,0.20;
crhow,.9546,.001,.9999,BETA_PDF,0.5,0.20;
cmap,.7652,0.01,.9999,BETA_PDF,0.5,0.2;
cmaw,.8936,0.01,.9999,BETA_PDF,0.5,0.2;
csadjcost,6.3325,2,15,WEIBULL_PDF,4,1.5;
csigma,1.2312,0.25,3,NORMAL_PDF,1.50,0.375,1.0,2.0;
chabb,0.7205,0.001,0.99,BETA_PDF,0.7,0.1;
cprobw,0.7937,0.3,0.95,BETA_PDF,0.5,0.1;
csigl,2.8401,0.25,10,WEIBULL_PDF,2,0.75,0.25;
cprobp,0.7813,0.5,0.95,BETA_PDF,0.5,0.10;
cindw,0.4425,0.01,0.99,BETA_PDF,0.5,0.15;
cindp,0.3291,0.01,0.99,BETA_PDF,0.5,0.15;
czcap,0.2648,0.01,1,BETA_PDF,0.5,0.15;
cfc,1.4672,1.0,3,NORMAL_PDF,1.25,0.125;
crpi,1.7985,1.0,3,NORMAL_PDF,1.5,0.25,1.2;
crr,0.8258,0.5,0.975,BETA_PDF,0.75,0.10;
cry,0.0893,0.001,0.5,NORMAL_PDF,0.125,0.05;
crdy,0.2239,0.001,0.5,NORMAL_PDF,0.125,0.05;
constepinf,0.7,0.1,2.0,GAMMA_PDF,0.625,0.1;
constebeta,0.7420,0.01,2.0,GAMMA_PDF,0.1,0.2;
constelab,1.2918,-10.0,10.0,NORMAL_PDF,0.0,2.0;
ctrend,0.3982,0.1,0.8,NORMAL_PDF,0.4,0.10;
cgy,0.05,0.01,2.0,NORMAL_PDF,0.5,0.25;
calfa,0.24,0.01,1.0,NORMAL_PDF,0.3,0.05;
end;

estimation(datafile='usmodel_data.csv', first_obs=1, mode_compute=0, mode_file=pg_priors_mode, mh_replic=0, nodiagnostic);
