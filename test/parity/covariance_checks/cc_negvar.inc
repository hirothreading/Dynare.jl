// A negative variance of a shock.
shocks;
var e = -1;
var u; stderr 0.1;
var v; stderr 0.1;
end;
estimated_params;
rho, 0.6, 0.01, 0.99, BETA_PDF, 0.6, 0.1;
end;
