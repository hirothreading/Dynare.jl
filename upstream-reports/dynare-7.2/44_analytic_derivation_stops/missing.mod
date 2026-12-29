// estimation(analytic_derivation) with missing observations: CASE=1 multivariate filter, CASE=2 univariate filter.
//   CASE=3: analytic_derivation_mode=-1 (set in options_) with an estimated measurement error.
@#ifndef CASE
@#define CASE = 1
@#endif
var y c;
varobs y c;
varexo e u;
parameters rho a;
rho = 0.8; a = 0.5;
model(linear);
y = rho*y(-1) + e;
c = a*y + 0.3*c(-1) + u;
end;
shocks;
var e; stderr 1;
var u; stderr 0.8;
var y; stderr 0.3;
var c; stderr 0.3;
end;
stoch_simul(order=1, periods=200, irf=0, nomoments, noprint);
verbatim;
Y = oo_.endo_simul';
end;
@#if CASE < 3
verbatim;
Y(20:25, 1) = NaN;
end;
@#endif
verbatim;
writetable(array2table(Y, 'VariableNames', {'y', 'c'}), 'data1.csv');
end;
estimated_params;
rho, 0.8, beta_pdf, 0.8, 0.1;
stderr e, 1, inv_gamma_pdf, 1, 2;
stderr y, 0.3, inv_gamma_pdf, 0.3, 2;
end;
@#if CASE == 1
estimation(datafile='data1.csv', order=1, kalman_algo=1, mode_compute=4, silent_optimizer, mh_replic=0, plot_priors=0, nograph, analytic_derivation);
@#endif
@#if CASE == 2
estimation(datafile='data1.csv', order=1, kalman_algo=2, mode_compute=4, silent_optimizer, mh_replic=0, plot_priors=0, nograph, analytic_derivation);
@#endif
@#if CASE == 3
options_.analytic_derivation_mode = -1;
estimation(datafile='data1.csv', order=1, mode_compute=4, silent_optimizer, mh_replic=0, plot_priors=0, nograph, analytic_derivation);
@#endif
verbatim;
fprintf('CHECK CASE @{CASE}: the estimation ended, rho = %.4f\n', oo_.posterior_mode.parameters.rho);
end;
