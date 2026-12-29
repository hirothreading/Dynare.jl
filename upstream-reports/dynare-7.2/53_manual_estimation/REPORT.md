# Manual, `estimation`: defaults and limits that differ from the code (samplers, nonlinear filters, DSGE-VAR)

## Summary
1. `dsmh`: the manual gives the defaults `N` = 20 and `K` = 50; the code has 200 and 10.
2. `initial_state_prior_std` (nonlinear filters): the manual gives the default 1; the code has 0.1. The description of `nonlinear_filter_initialization=3` ("an identity matrix for the covariance matrix") doesn't hold either: it is 0.1 times the identity.
3. `initial_step_size` (slice sampler): "a real number in the interval [0,1]"; the code rejects 0 and 1.
4. `dsge_var`: the manual says that the weight must be larger than (k+n)/T with "k the number of estimated parameters". The code takes the number of coefficients of an equation of the VAR, `lags*n + 1`. Below, with one estimated parameter, two variables, 4 lags and 100 observations the manual's bound is 0.03; 0.05 is rejected.
5. `mode_compute=5`: "This value is not compatible with non-linear filters or DSGE-VAR models". It runs with a DSGE-VAR, and it is the default.
6. `filter_algorithm`: `gpf` is named in the descriptions of `proposal_approximation` and `distribution_approximation`; there is no such filter.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
```matlab
% Defaults and limits of options of estimation that differ from the manual. Run: addpath <dynare>/matlab; dynare_config; manual_defaults
M = struct('dname', 'x', 'fname', 'x', 'bytecode', false, 'block', false);
o = default_option_values(M);
d = o.posterior_sampler_options.dsmh;
fprintf('CHECK dsmh: N = %d (manual: 20), K = %d (manual: 50)\n', d.N, d.K);
fprintf('CHECK initial_state_prior_std = %g (manual: 1)\n', o.particle.initial_state_prior_std);
for size0 = [0 1]
    o = default_option_values(M);
    o.posterior_sampler_options.posterior_sampling_method = 'slice';
    o.posterior_sampler_options.sampling_opt = sprintf('''initial_step_size'',%d', size0);
    o.mh_replic = 10;
    try
        check_posterior_sampler_options([], 'x', 'x', o, struct('lb', 0, 'ub', 1), struct('name', {{'a'}}, 'pshape', 1, 'p3', 0, 'p4', 1));
        fprintf('CHECK initial_step_size = %d: accepted\n', size0);
    catch e
        fprintf('CHECK initial_step_size = %d: %s\n', size0, e.message);
    end
end
```

`dynare dsge_var_bound -DWEIGHT=0.05 -DMODE=0` and so on:

```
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
```

Output (the prefix `CHECK` of each line is left out):

```
== manual_defaults
dsmh: N = 200 (manual: 20), K = 10 (manual: 50)
initial_state_prior_std = 0.1 (manual: 1)
initial_step_size = 0: check_posterior_sampler_options:: slice initial_step_size must be between 0 and 1
initial_step_size = 1: check_posterior_sampler_options:: slice initial_step_size must be between 0 and 1
== dsge_var_bound (weight 0.05)
Error in computing likelihood for initial parameter values
Initial value of the log posterior (or likelihood): -Inf
dsge_var = 0.05, mode_compute = 0: the estimation ended
== dsge_var_bound (weight 0.12)
dsge_var = 0.12, mode_compute = 0: the estimation ended
== dsge_var_bound (weight 0.12, mode_compute=5)
dsge_var = 0.12, mode_compute = 5: the estimation ended
```

## Analysis
- 1: `matlab/default_option_values.m`, lines 572 and 574. 2: line 243, and `estimation/non_linear_dsge_likelihood.m`, line 188.
- 3: `matlab/estimation/check_posterior_sampler_options.m`, line 294.
- 4: `matlab/estimation/dsge_var_likelihood.m`, lines 102-105 and 123.

## Suggested fix
In the manual, except perhaps for the defaults of `dsmh`, where the maintainers know which ones they meant.
