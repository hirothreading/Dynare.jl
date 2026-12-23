// A consistent calibration (control case): shocks with a correlation, measurement errors with a correlation.
shocks;
var e; stderr 0.1;
var u; stderr 0.1;
var v; stderr 0.1;
corr e, u = 0.3;
var y; stderr 0.05;
var c; stderr 0.05;
var k; stderr 0.05;
corr y, c = 0.2;
end;
estimated_params;
rho, 0.6, 0.01, 0.99, BETA_PDF, 0.6, 0.1;
end;
