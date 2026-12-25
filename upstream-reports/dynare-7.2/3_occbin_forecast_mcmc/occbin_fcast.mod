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
