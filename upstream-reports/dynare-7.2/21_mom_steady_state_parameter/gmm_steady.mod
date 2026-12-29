// Standard errors of GMM, analytic and by finite differences, when the steady_state_model block sets the parameter a from rho.
// CASE=1: only rho is estimated (and a standard error). CASE=2: a is estimated too, so the block changes an estimated parameter.
@#ifndef CASE
@#define CASE = 1
@#endif
var y c;
varobs y c;
varexo e u;
parameters rho a;
rho = 0.8; a = 0.48;
model(linear);
y = rho*y(-1) + e;
c = a*y + 0.3*c(-1) + u;
end;
steady_state_model;
a = 0.6*rho;
y = 0;
c = 0;
end;
shocks;
var e; stderr 1;
var u; stderr 2;
end;
verbatim;
t = (1:60)';
writetable(table(sin(t) + 0.3*cos(2.1*t), cos(1.7*t) + 0.5*sin(t), 'VariableNames', {'y', 'c'}), 'data2.csv');
end;
estimated_params;
rho, 0.8, 0, 0.99;
stderr u, 1.5, 0, 10;
@#if CASE == 2
a, 0.5, 0, 1;
@#endif
end;
matched_moments;
y*y; c*c; y*c(-1); y*c;
end;
method_of_moments(mom_method=GMM, datafile='data2.csv', mode_compute=0, nograph);
verbatim;
numerical = oo_.mom.gmm_std_at_mode;
end;
method_of_moments(mom_method=GMM, datafile='data2.csv', mode_compute=0, nograph, analytic_standard_errors);
verbatim;
analytic = oo_.mom.gmm_std_at_mode;
fprintf('CHECK standard error of rho:      analytic %.6f, finite differences %.6f\n', analytic.parameters.rho, numerical.parameters.rho);
fprintf('CHECK standard error of stderr u: analytic %.6f, finite differences %.6f\n', analytic.shocks_std.u, numerical.shocks_std.u);
end;
