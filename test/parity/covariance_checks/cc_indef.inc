// Calibrated correlations 0.9, 0.9 and -0.9 of the three shocks: each pair is consistent, the matrix
// is not positive definite. No correlation is estimated.
shocks;
var e; stderr 0.1;
var u; stderr 0.1;
var v; stderr 0.1;
corr e, u = 0.9;
corr e, v = 0.9;
corr u, v = -0.9;
end;
estimated_params;
rho, 0.6, 0.01, 0.99, BETA_PDF, 0.6, 0.1;
end;
