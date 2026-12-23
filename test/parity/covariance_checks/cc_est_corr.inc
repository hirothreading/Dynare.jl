// Estimated correlations of the three shocks whose initial values (0.9, 0.9, -0.9) make Sigma_e
// not positive definite.
shocks;
var e; stderr 0.1;
var u; stderr 0.1;
var v; stderr 0.1;
end;
estimated_params;
rho, 0.6, 0.01, 0.99, BETA_PDF, 0.6, 0.1;
corr e, u, 0.9, -0.99, 0.99, NORMAL_PDF, 0, 0.3;
corr e, v, 0.9, -0.99, 0.99, NORMAL_PDF, 0, 0.3;
corr u, v, -0.9, -0.99, 0.99, NORMAL_PDF, 0, 0.3;
end;
