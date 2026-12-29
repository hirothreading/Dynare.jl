// Restarting an estimation from the files of an earlier one.
//   CASE=1: mh_initialize_from_previous_mcmc with two chains;  CASE=2: with one chain;
//   CASE=3: a mode_file without Hessian (written with cova_compute=0), mode_compute=0;
//   CASE=4: a mode_file without the variable parameter_names (written by an old version of Dynare) with another number of parameters.
@#ifndef CASE
@#define CASE = 1
@#endif
@#define CHAINS = 2
@#if CASE == 2
@#define CHAINS = 1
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
end;
stoch_simul(order=1, periods=200, irf=0, nomoments, noprint);
verbatim;
writetable(array2table(oo_.endo_simul', 'VariableNames', {'y', 'c'}), 'data1.csv');
end;
estimated_params;
rho, 0.8, beta_pdf, 0.8, 0.1;
a, 0.5, normal_pdf, 0.5, 0.3;
end;
@#if CASE < 3
estimation(datafile='data1.csv', order=1, mode_compute=4, silent_optimizer, mh_replic=100, mh_nblocks=@{CHAINS}, plot_priors=0, nodiagnostic, nograph);
verbatim;
copyfile('restart', 'earlier/restart');
end;
estimation(datafile='data1.csv', order=1, mode_compute=4, silent_optimizer, mh_replic=100, mh_nblocks=@{CHAINS}, plot_priors=0, nodiagnostic, nograph,
           mh_initialize_from_previous_mcmc, mh_initialize_from_previous_mcmc_directory='earlier/restart');
@#endif
@#if CASE == 3
estimation(datafile='data1.csv', order=1, mode_compute=4, silent_optimizer, cova_compute=0, mh_replic=0, plot_priors=0, nograph);
verbatim;
options_.cova_compute = 1;
end;
estimation(datafile='data1.csv', order=1, mode_compute=0, mode_file='restart/Output/restart_mode', mh_replic=0, plot_priors=0, nograph);
@#endif
@#if CASE == 4
verbatim;
xparam1 = 0.8; hh = 1; save('old_mode.mat', 'xparam1', 'hh');
end;
estimation(datafile='data1.csv', order=1, mode_compute=4, silent_optimizer, mode_file='old_mode', mh_replic=0, plot_priors=0, nograph);
@#endif
verbatim;
fprintf('CHECK CASE @{CASE}: the estimation ended\n');
end;
