// The analytic gradient of the likelihood with a calibrated covariance beside estimated parameters. The likelihood keeps the
// calibrated COVARIANCE of e and v constant when the standard error of e moves (check_for_calibrated_covariances.m).
//   CASE=1: shocks, corr e,v calibrated and corr e,u estimated;  CASE=2: measurement errors, their correlation calibrated.
@#ifndef CASE
@#define CASE = 1
@#endif
var y c;
varobs y c;
varexo e u v;
parameters rho a;
rho = 0.7; a = 0.5;
model(linear);
y = rho*y(-1) + e;
c = a*y + 0.3*c(-1) + u + v;
end;
shocks;
var e; stderr 1;
var u; stderr 0.8;
var v; stderr 0.7;
@#if CASE == 1
corr e, v = 0.5;
corr e, u = 0.2;
@#else
var y; stderr 0.5;
var c; stderr 0.4;
corr y, c = 0.5;
@#endif
end;
stoch_simul(order=1, periods=200, irf=0, nomoments, noprint);
verbatim;
writetable(array2table(oo_.endo_simul', 'VariableNames', {'y', 'c'}), 'data1.csv');
end;
estimated_params;
rho, 0.7, beta_pdf, 0.7, 0.1;
stderr e, 1.1, inv_gamma_pdf, 1, 2;
@#if CASE == 1
corr e, u, 0.2, beta_pdf, 0, 0.3, -1, 1;
@#else
stderr y, 0.6, inv_gamma_pdf, 0.5, 2;
@#endif
end;
estimation(datafile='data1.csv', order=1, mode_compute=0, mh_replic=0, cova_compute=0, plot_priors=0, nograph, analytic_derivation);
verbatim;
gradient_check('CASE @{CASE}', M_, options_, estim_params_, bayestopt_, oo_);
end;
