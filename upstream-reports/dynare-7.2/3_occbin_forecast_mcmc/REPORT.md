# OccBin: forecasts after an MCMC are wrong (`forecast=8`) or stop the estimation (any other horizon)

## Summary
With OccBin constraints, `estimation(..., mh_replic>0, forecast=h)` calls `occbin.forecast` for each posterior draw, in `prior_posterior_statistics_core.m`. The call has a fixed horizon of 8, passes the initial state as a deviation where a level is expected, and the steady state is added to a result that is already in levels. With `forecast=8` the estimation finishes without a message and stores wrong forecasts; with any other horizon it stops after the MCMC.

Affected: `oo_.MeanForecast` and `oo_.PointForecast` with `occbin_setup` and `mh_replic>0`.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
In this model the forecast without shocks is the same for every draw and known exactly. The run takes some seconds.

```
// Forecasts after an MCMC in a model with an OccBin constraint.
//   dynare occbin_fcast                      forecast = 8: runs, the stored forecasts are wrong
//   dynare occbin_fcast -DHORIZON=12         any other horizon: stops with an error
//   dynare occbin_fcast -DMAXIT=2            a forecast simulation without shocks fails: stops
//   dynare occbin_fcast -DMAXIT=2 -DXLAST=4  a forecast simulation with shocks fails: stops
// x is an AR(1) with mean 2 and is observed without error; i = max(s, 1), and s is x less the amount
// by which the floor raised i one period earlier. Only the standard deviation of the shock is
// estimated, so the forecast without shocks is the same for every draw, and known exactly.
@#ifndef HORIZON
@#define HORIZON = 8
@#endif
@#ifndef MAXIT
@#define MAXIT = 30
@#endif
@#ifndef XLAST
@#define XLAST = 0.5
@#endif
var x s i;
varexo e;
parameters rho xbar;
rho = 0.8;
xbar = 2;
model;
x = (1-rho)*xbar + rho*x(-1) + e;
s = x - (i(-1) - s(-1));
[name='floor', relax='floor']
i = s;
[name='floor', bind='floor']
i = 1;
end;
occbin_constraints;
name 'floor'; bind s < 1; relax s > 1;
end;
steady_state_model;
x = xbar;
s = xbar;
i = xbar;
end;
shocks;
var e; stderr 0.4;
end;
steady;
varobs x;
estimated_params;
stderr e, 0.4, INV_GAMMA_PDF, 0.4, 0.2;
end;

fid = fopen('occbin_fcast_data.csv', 'w');
fprintf(fid, 'x\n');
fprintf(fid, '%g\n', [2.3 2.6 2.1 1.9 2.4 2.9 2.7 2.2 1.6 1.1 0.8 0.9 1.4 1.9 2.2 1.8 1.5 1.2 0.7 @{XLAST}]);
fclose(fid);

options_.occbin.forecast.maxit = @{MAXIT};       // 30 is the default
set_dynare_seed(1);
occbin_setup(likelihood_piecewise_kalman_filter);
try
estimation(datafile='occbin_fcast_data.csv', mode_compute=4, mh_replic=200, mh_nblocks=1, sub_draws=20, nodiagnostic, nograph, plot_priors=0, smoother, forecast=@{HORIZON}) x s i;
catch err
    fprintf('CHECK error: %s\n', err.message);
    for k = 1:numel(err.stack), fprintf('CHECK   in %s, line %d\n', err.stack(k).name, err.stack(k).line); end
    return
end

verbatim;
h = options_.forecast;
xl = oo_.SmoothedVariables.Mean.x(end); sl = oo_.SmoothedVariables.Mean.s(end); il = oo_.SmoothedVariables.Mean.i(end);
fprintf('CHECK last smoothed values: x = %g, s = %g, i = %g; steady state: %g, %g, %g\n', xl, sl, il, oo_.steady_state);
xf = zeros(h, 1); jf = zeros(h, 1);
for t = 1:h                                 % the exact forecast, from the equations
    xl = 0.4 + 0.8*xl; sl = xl - (il - sl); il = max(sl, 1);
    xf(t) = xl; jf(t) = il;
end
fprintf('CHECK oo_.MeanForecast.Mean\n');
fprintf('CHECK   h  x: Dynare     exact  i: Dynare     exact\n');
fprintf('CHECK %3d  %9.4f %9.4f  %9.4f %9.4f\n', [1:h; oo_.MeanForecast.Mean.x(:)'; xf'; oo_.MeanForecast.Mean.i(:)'; jf']);
fprintf('CHECK oo_.PointForecast.Mean (with shocks, 20 draws), x at h = 1 and h = %d: %.4f %.4f; expected value %.4f %.4f\n', h, oo_.PointForecast.Mean.x([1 h]), xf([1 h]));
end;
```

Output of `dynare occbin_fcast` (here and below without the prefix `CHECK` of each line):

```
last smoothed values: x = 0.5, s = 0.2, i = 1; steady state: 2, 2, 2
oo_.MeanForecast.Mean
  h  x: Dynare     exact  i: Dynare     exact
  1     1.2000    0.8000     3.0000    1.0000
  2     1.7600    1.0400     3.0000    1.0000
  3     2.2080    1.2320     3.0000    1.0000
  4     2.5664    1.3856     3.0000    1.0000
  5     2.8531    1.5085     3.0000    1.1661
  6     3.0825    1.6068     3.0000    1.6068
  7     3.2660    1.6854     3.0000    1.6854
  8     3.4128    1.7483     3.0000    1.7483
oo_.PointForecast.Mean (with shocks, 20 draws), x at h = 1 and h = 8: 1.2502 3.3717; expected value 0.8000 1.7483
```

Output of `dynare occbin_fcast -DHORIZON=12`:

```
error: Arrays have incompatible sizes for this operation.
  in prior_posterior_statistics_core, line 436
  in prior_posterior_statistics, line 223
  in dynare_estimation_1, line 575
  in dynare_estimation, line 105
  in driver, line 267
  in dynare, line 300
```

## Expected and actual
The forecast of `x` should start from the last value, 0.5, and return to the steady state, 2. Dynare's starts at 1.2 and passes 2 in period 3; it tends to 4, twice the steady state. The forecast of `i` is 3 in every period, although the floor of 1 binds in the first four periods.

The stored `x` is exactly `2 + (2 + 0.8^h*(0.5 - 2 - 2))`: the steady state is subtracted once too often from the initial state, and added once too often to the path.

## Analysis
`matlab/estimation/prior_posterior_statistics_core.m`:

```matlab
420                    M_.endo_histval=yyyy(oo_.dr.inv_order_var);
423                    [~, error_flag, yf] = occbin.forecast(options_,M_,...,oo_.exo_det_steady_state,8);
441                    yf = yf+repmat(SteadyState',horizon+maxlag,1);
447                    [~, error_flag, yf1] = occbin.forecast(options_,M_,...,oo_.exo_det_steady_state,8);
466                    yf1 = yf1 + repmat(SteadyState',[horizon+maxlag,1,1]);
```

1. **Horizon.** Lines 423 and 447 pass 8 instead of `horizon`. With another horizon, line 436 adds matrices of different sizes.
2. **Initial state.** `yyyy` is the last smoothed state in deviation from the steady state. `occbin.forecast` expects a level: `+occbin/forecast.m`, line 71, `options_.occbin.simul.endo_init = M_.endo_histval(:,1)-endo_steady_state;`.
3. **Steady state added twice.** `+occbin/solver.m`, lines 95-99, returns the paths in levels; lines 441 and 466 add the steady state again.

## Proposed fix
```diff
--- a/matlab/estimation/prior_posterior_statistics_core.m
+++ b/matlab/estimation/prior_posterior_statistics_core.m
@@ -417,10 +417,10 @@
             if horizon
                 yyyy = alphahat(iendo,i_last_obs);
                 if options_.occbin.smoother.status
-                    M_.endo_histval=yyyy(oo_.dr.inv_order_var);
+                    M_.endo_histval=yyyy(oo_.dr.inv_order_var)+oo_.steady_state; % in levels: occbin.forecast subtracts oo_.steady_state
                     options_.occbin.forecast.replic=0;
                     options_.occbin.simul.waitbar=false;
-                    [~, error_flag, yf] = occbin.forecast(options_,M_,oo_.dr,oo_.steady_state,oo_.exo_steady_state,oo_.exo_det_steady_state,8);
+                    [~, error_flag, yf] = occbin.forecast(options_,M_,oo_.dr,oo_.steady_state,oo_.exo_steady_state,oo_.exo_det_steady_state,horizon);
                 else
                     yf = simulate_posterior_forecasts(yyyy,dr,horizon,false,M_.Sigma_e,1);
                 end
@@ -435,7 +435,9 @@
                     % add trend, taking into account that last point of sample is still included in forecasts and only cut off later
                     yf(:,IdObs) = yf(:,IdObs)+((options_.first_obs-1)+gend+(1-maxlag:horizon)')*trend_coeff';
                 end
-                if options_.loglinear
+                if options_.occbin.smoother.status
+                    % occbin.forecast returns levels
+                elseif options_.loglinear
                     yf = yf+repmat(log(SteadyState'),horizon+maxlag,1);
                 else
                     yf = yf+repmat(SteadyState',horizon+maxlag,1);
@@ -444,7 +446,7 @@
                     options_.occbin.forecast.replic=1;
                     options_.occbin.forecast.qmc=0; % make sure we draw randn
                     options_.occbin.forecast.waitbar=false;
-                    [~, error_flag, yf1] = occbin.forecast(options_,M_,oo_.dr,oo_.steady_state,oo_.exo_steady_state,oo_.exo_det_steady_state,8);
+                    [~, error_flag, yf1] = occbin.forecast(options_,M_,oo_.dr,oo_.steady_state,oo_.exo_steady_state,oo_.exo_det_steady_state,horizon);
                 else
                     yf1 = simulate_posterior_forecasts(yyyy,dr,horizon,true,M_.Sigma_e,1);
                 end
@@ -460,7 +462,9 @@
                     yf1(:,IdObs,:) = yf1(:,IdObs,:)+repmat(((options_.first_obs-1)+gend+(1-maxlag:horizon)')* ...
                         trend_coeff',[1,1,1]);
                 end
-                if options_.loglinear
+                if options_.occbin.smoother.status
+                    % occbin.forecast returns levels
+                elseif options_.loglinear
                     yf1 = yf1 + repmat(log(SteadyState'),[horizon+maxlag,1,1]);
                 else
                     yf1 = yf1 + repmat(SteadyState',[horizon+maxlag,1,1]);
```

`oo_.steady_state` is used in the first change because it is what `occbin.forecast` is given, and subtracts.

`dynare occbin_fcast` with this change:

```
last smoothed values: x = 0.5, s = 0.2, i = 1; steady state: 2, 2, 2
oo_.MeanForecast.Mean
  h  x: Dynare     exact  i: Dynare     exact
  1     0.8000    0.8000     1.0000    1.0000
  2     1.0400    1.0400     1.0000    1.0000
  3     1.2320    1.2320     1.0000    1.0000
  4     1.3856    1.3856     1.0000    1.0000
  5     1.5085    1.5085     1.1661    1.1661
  6     1.6068    1.6068     1.6068    1.6068
  7     1.6854    1.6854     1.6854    1.6854
  8     1.7483    1.7483     1.7483    1.7483
oo_.PointForecast.Mean (with shocks, 20 draws), x at h = 1 and h = 8: 0.8502 1.7073; expected value 0.8000 1.7483
```

With `-DHORIZON=12` the estimation also finishes, and all 12 periods agree with the exact forecast. With `xbar` estimated as well, so that the steady state differs across draws, the stored means agree with the means of the exact forecasts of the 20 draws to 8.9e-16.

## Related: a forecast simulation that fails stops the estimation
`error_flag` is not used after the two calls of `occbin.forecast`. If the simulation of one draw does not converge, the estimation stops after the MCMC. This is forced here with `options_.occbin.forecast.maxit = 2`; the change above does not affect it.

Without shocks (`dynare occbin_fcast -DMAXIT=2`):

```
error: OccBin: Simulation did not converge, increase maxit or check_ahead_periods.
  in print_info, line 33
  in solver, line 91
  in forecast, line 166
  in prior_posterior_statistics_core, line 423
  in prior_posterior_statistics, line 223
  in dynare_estimation_1, line 575
  in dynare_estimation, line 105
  in driver, line 267
  in dynare, line 300
```

With shocks (`dynare occbin_fcast -DMAXIT=2 -DXLAST=4`), where the message does not name the cause:

```
occbin.forecast: forecast simulation was only successful in 0 of 1 simulations.
error: Index in position 2 exceeds array bounds.
  in forecast, line 159
  in prior_posterior_statistics_core, line 447
  in prior_posterior_statistics, line 223
  in dynare_estimation_1, line 575
  in dynare_estimation, line 105
  in driver, line 267
  in dynare, line 300
```

A draw whose smoother fails is reported and left out (`is_successful_draw = false`); the same could be done here.

## Status in `master`
Still there: commit `9da5031c`, read on 2026-12-25. The corresponding lines of `prior_posterior_statistics_core.m` are 483, 486, 504, 510 and 529. The initial state is now passed as `oo_.histval.endo`, still as a deviation, and `+occbin/forecast.m`, line 72, still subtracts the steady state. Checked by reading, not by running `master`.
