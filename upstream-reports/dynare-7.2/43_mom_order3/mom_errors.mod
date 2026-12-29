// method_of_moments where it stops with an unrelated error:
//   CASE=1 GMM, order=3;  CASE=2 GMM, order=2 with k_order_solver;  CASE=3 GMM, order=2 with a linear model;  CASE=4 SMM, bandpass_filter without values;
//   CASE=5 weighting_matrix, a .mat file without the variable weighting_matrix;  CASE=0 GMM, order=2 (runs).
@#ifndef CASE
@#define CASE = 0
@#endif
var y c;
varobs y c;
varexo e u;
parameters rho a;
rho = 0.8; a = 0.5;
@#if CASE == 3
model(linear);
y = rho*y(-1) + e;
c = a*y + 0.3*c(-1) + u + 0*c(+1);
@#else
model;
y = rho*y(-1) + e;
c = a*y + 0.3*c(-1) + u + 0.05*y*c(+1);
@#endif
end;
steady_state_model;
y = 0; c = 0;
end;
shocks;
var e; stderr 0.3;
var u; stderr 0.2;
end;
verbatim;
t = (1:60)';
writetable(table(sin(t) + 0.3*cos(2.1*t), cos(1.7*t) + 0.5*sin(t), 'VariableNames', {'y', 'c'}), 'data2.csv');
W = eye(4); save('weights.mat', 'W');
end;
estimated_params;
rho, 0.8, 0, 0.99;
stderr u, 0.2, 0, 10;
end;
matched_moments;
y*y; c*c; y*c(-1); c;
end;
@#if CASE == 0
method_of_moments(mom_method=GMM, datafile='data2.csv', order=2, pruning, mode_compute=0, nograph);
@#endif
@#if CASE == 1
method_of_moments(mom_method=GMM, datafile='data2.csv', order=3, pruning, mode_compute=0, nograph);
@#endif
@#if CASE == 2
method_of_moments(mom_method=GMM, datafile='data2.csv', order=2, k_order_solver, pruning, mode_compute=0, nograph);
@#endif
@#if CASE == 3
method_of_moments(mom_method=GMM, datafile='data2.csv', order=2, pruning, mode_compute=0, nograph);
@#endif
@#if CASE == 4
method_of_moments(mom_method=SMM, datafile='data2.csv', order=1, bandpass_filter, mode_compute=0, nograph);
@#endif
@#if CASE == 5
method_of_moments(mom_method=GMM, datafile='data2.csv', order=1, weighting_matrix=['weights.mat'], mode_compute=0, nograph);
@#endif
verbatim;
fprintf('CHECK CASE @{CASE}: runs, objective %.6f\n', oo_.mom.Q);
end;
