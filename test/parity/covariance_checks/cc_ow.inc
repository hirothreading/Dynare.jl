// shocks(overwrite) resets the variances; the second block sets a covariance of e and u, whose
// variances are then 0.
shocks;
var e; stderr 0.1;
var u; stderr 0.1;
var v; stderr 0.1;
var e, u = 0.001;
end;
shocks(overwrite);
var v; stderr 0.1;
var e, u = 0.001;
end;
estimated_params;
rho, 0.6, 0.01, 0.99, BETA_PDF, 0.6, 0.1;
end;
