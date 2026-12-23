// The same for the three measurement errors (calibrated; no correlation estimated).
shocks;
var e; stderr 0.1;
var u; stderr 0.1;
var v; stderr 0.1;
var y; stderr 0.05;
var c; stderr 0.05;
var k; stderr 0.05;
corr y, c = 0.9;
corr y, k = 0.9;
corr c, k = -0.9;
end;
estimated_params;
rho, 0.6, 0.01, 0.99, BETA_PDF, 0.6, 0.1;
end;
