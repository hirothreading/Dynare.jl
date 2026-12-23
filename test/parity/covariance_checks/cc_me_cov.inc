// A covariance of two measurement errors that implies a correlation of 5.
shocks;
var e; stderr 0.1;
var u; stderr 0.1;
var v; stderr 0.1;
var y; stderr 0.05;
var c; stderr 0.04;
var k; stderr 0.05;
var y, c = 0.01;
end;
estimated_params;
rho, 0.6, 0.01, 0.99, BETA_PDF, 0.6, 0.1;
end;
