// OSR with and without analytic_derivation, in a linear model with constants: the steady state of inflation depends on the rule.
//   ANALYTIC=1 adds the option. NONLINEAR=1 declares the same model with model; in the place of model(linear);
@#ifndef ANALYTIC
@#define ANALYTIC = 0
@#endif
@#ifndef NONLINEAR
@#define NONLINEAR = 0
@#endif
var y inflation r;
varexo y_ inf_;
parameters delta sigma alpha kappa gammax0 gammac0;
delta = 0.44; kappa = 0.18; alpha = 0.48; sigma = -0.06; gammax0 = 0.2; gammac0 = 1.5;
@#if NONLINEAR
model;
@#else
model(linear);
@#endif
y = delta*y(-1) + (1-delta)*y(+1) + sigma*(r - inflation(+1) - 1) + y_;
inflation = alpha*inflation(-1) + (1-alpha)*inflation(+1) + kappa*(y - 0.5) + inf_;
r = 1 + gammax0*y(-1) + gammac0*inflation(-1) + 8*y_ + 3*inf_;
end;
initval;
y = 0.5; inflation = -0.2; r = 0.8;
end;
shocks;
var y_; stderr 0.63;
var inf_; stderr 0.4;
end;
steady;
optim_weights;
inflation 1;
y 1;
end;
osr_params gammax0 gammac0;
verbatim;
W = M_.osr.variable_weights; iv = M_.osr.variable_indices; start = M_.params;
end;
@#if ANALYTIC
osr(order=1, irf=0, nograph, noprint, silent_optimizer, analytic_derivation) inflation y;
@#else
osr(order=1, irf=0, nograph, noprint, silent_optimizer) inflation y;
@#endif
verbatim;
V = oo_.var;       % the variances of inflation and y at the end of the search
fprintf('CHECK ANALYTIC=@{ANALYTIC}: gammax0 = %.4f, gammac0 = %.4f; objective reported %.6f; variance of inflation + variance of y %.6f\n', ...
        oo_.osr.optim_params.gammax0, oo_.osr.optim_params.gammac0, oo_.osr.objective_function, V(1,1) + V(2,2));
end;
