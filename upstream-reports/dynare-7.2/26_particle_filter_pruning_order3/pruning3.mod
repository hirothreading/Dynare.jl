// The particle filter (filter_algorithm = sis) with pruning at orders 2 and 3, on a model that is linear up to terms of 1e-7:
// the Kalman filter gives the exact log likelihood.
var y c x z;
varexo e u;
parameters rho;
rho = 0.9;
model;
x = rho*x(-1) + e;
z = 0.5*z(-1) + u;
y = x + z + 1e-7*x^2;
c = x - 0.5*z + 1e-7*z(+1)^2;
end;
steady_state_model;
x = 0; z = 0; y = 0; c = 0;
end;
varobs y c;
shocks;
var e; stderr 0.5;
var u; stderr 0.5;
var y; stderr 0.5;
var c; stderr 0.5;
end;
stoch_simul(order=1, periods=200, irf=0, nomoments, noprint);
verbatim;
[~, i] = ismember(options_.varobs, M_.endo_names);
writetable(array2table(oo_.endo_simul(i, :)', 'VariableNames', options_.varobs), 'data1.csv');
end;
estimated_params;
rho, 0.9, beta_pdf, 0.85, 0.05;
end;
estimation(datafile='data1.csv', nobs=100, order=3, filter_algorithm=sis, number_of_particles=20000, mode_compute=0, mh_replic=0, cova_compute=0, plot_priors=0, nograph);
verbatim;
cases = {'order=2, without pruning', 'o.order = 2;'
         'order=2, with pruning', 'o.order = 2; o.particle.pruning = true; o.pruning = true;'
         'order=3, without pruning', ''
         'order=3, with pruning', 'o.particle.pruning = true; o.pruning = true;'
         '  the same with 80000 particles', 'o.particle.pruning = true; o.pruning = true; o.particle.number_of_particles = 80000;'};
compare_filters(cases, M_, options_, estim_params_, bayestopt_, oo_);
end;
