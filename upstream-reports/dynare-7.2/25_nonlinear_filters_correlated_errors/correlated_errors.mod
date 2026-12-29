// The nonlinear filters with correlated measurement errors, on a model that is linear up to terms of 1e-7: the Kalman filter
// gives the exact log likelihood.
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
var y; stderr 1.5;
var c; stderr 1;
corr y, c = 0.7;
end;
stoch_simul(order=1, periods=200, irf=0, nomoments, noprint);
verbatim;
[~, i] = ismember(options_.varobs, M_.endo_names);
writetable(array2table(oo_.endo_simul(i, :)', 'VariableNames', options_.varobs), 'data1.csv');
end;
estimated_params;
rho, 0.9, beta_pdf, 0.85, 0.05;
end;
estimation(datafile='data1.csv', nobs=100, order=2, filter_algorithm=nlkf, mode_compute=0, mh_replic=0, cova_compute=0, plot_priors=0, nograph);
verbatim;
unsc = 'o.particle.proposal_approximation.cubature = false; o.particle.proposal_approximation.montecarlo = false; o.particle.proposal_approximation.unscented = true;';
cuba = 'o.particle.proposal_approximation.unscented = false; o.particle.proposal_approximation.montecarlo = false; o.particle.proposal_approximation.cubature = true;';
name = 'o.particle.filter_algorithm = "%s"; o.particle.algorithm = "%s";';
cases = {'nlkf, proposal_approximation=unscented (default)', unsc
         'nlkf, proposal_approximation=cubature', cuba
         'gf, proposal_approximation=unscented', [sprintf(name, 'gf', 'gaussian_filter') unsc]
         'gf, proposal_approximation=cubature', [sprintf(name, 'gf', 'gaussian_filter') cuba]
         'cpf, proposal_approximation=unscented, 5000 particles', [sprintf(name, 'cpf', 'conditional_particle_filter') unsc 'o.particle.number_of_particles = 5000;']
         'cpf, proposal_approximation=cubature, 5000 particles', [sprintf(name, 'cpf', 'conditional_particle_filter') cuba 'o.particle.number_of_particles = 5000;']};
compare_filters(cases, M_, options_, estim_params_, bayestopt_, oo_);
end;
