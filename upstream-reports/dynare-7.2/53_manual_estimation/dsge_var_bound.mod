// The smallest weight of the DSGE prior in a DSGE-VAR: one estimated parameter, two observed variables, 4 lags, 100 observations.
// WEIGHT: dsge_var; MODE: mode_compute.
@#ifndef WEIGHT
@#define WEIGHT = 0.05
@#endif
@#ifndef MODE
@#define MODE = 0
@#endif
var y c;
varobs y c;
varexo e u;
parameters rho;
rho = 0.8;
model(linear);
y = rho*y(-1) + e;
c = 0.5*y + 0.3*c(-1) + u;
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
end;
estimation(datafile='data1.csv', dsge_var=@{WEIGHT}, dsge_varlag=4, first_obs=21, nobs=100, order=1, mode_compute=@{MODE}, silent_optimizer, mh_replic=0, plot_priors=0, nograph);
verbatim;
fprintf('CHECK dsge_var = @{WEIGHT}, mode_compute = @{MODE}: the estimation ended\n');
end;
