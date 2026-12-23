// Smets and Wouters (2007) with the variance of ew calibrated at 0 and not estimated, a measurement
// error on dw, and the correlation of ea and eb estimated: MATLAB tests the definiteness of the
// rows of Sigma_e that are not zero only (README.md, part b).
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
var ew = 0;
var dw; stderr 0.2;
end;
estimated_params;
stderr ea,0.4618,0.01,3,INV_GAMMA_PDF,0.1,2;
stderr eb,0.1818513,0.025,5,INV_GAMMA_PDF,0.1,2;
stderr dw, 0.2, 0.001, 3, INV_GAMMA_PDF, 0.1, 2;
crhoa,.9676 ,.01,.9999,BETA_PDF,0.5,0.20;
corr ea, eb, 0.1, -0.99, 0.99, NORMAL_PDF, 0, 0.3;
end;
