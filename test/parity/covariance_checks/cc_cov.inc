// A covariance of two shocks that implies a correlation of 2.
shocks;
var e; stderr 0.1;
var u; stderr 0.1;
var v; stderr 0.1;
var e, u = 0.02;
end;
estimated_params;
rho, 0.6, 0.01, 0.99, BETA_PDF, 0.6, 0.1;
end;
