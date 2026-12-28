// A small nonlinear model with positive variables and a steady state that depends on an estimated parameter: the DSGE-VAR of variables in
// levels (a steady state that is not zero) and in logarithms (loglinear). The estimation command is in cases.txt; the data are written by make_inputs.m.
var y c a b;
varexo ea eb;
parameters rhoa rhob alpha phi;
rhoa = 0.8; rhob = 0.6; alpha = 0.7; phi = 0.3;
model;
log(a) = rhoa*log(a(-1)) + ea;
log(b) = rhob*log(b(-1)) + eb;
y = 2*a*(y(-1)/2)^phi;
c = 0.5*y^alpha*b;
end;
steady_state_model;
a = 1; b = 1; y = 2; c = 0.5*2^alpha;
end;
shocks;
var ea; stderr 0.02;
var eb; stderr 0.03;
end;
steady;
estimated_params;
rhoa, beta_pdf, 0.7, 0.1;
rhob, beta_pdf, 0.6, 0.1;
alpha, normal_pdf, 0.7, 0.1;
stderr ea, inv_gamma_pdf, 0.02, 2;
stderr eb, inv_gamma_pdf, 0.03, 2;
end;
varobs y c;
estimation(datafile='growth_data.csv', first_obs=4, dsge_var=.9, mode_compute=0, mh_replic=0, plot_priors=0, nograph);
