// Small linear model with one random walk (z) and two stationary variables (y, c), for lik_init = 4 and 5 (README.md).
// ORDER sets the order of the declaration, which is MATLAB's order of the state vector: "zyc", "yzc" or "ycz".
@#if ORDER == "zyc"
var z y c;
@#elseif ORDER == "yzc"
var y z c;
@#else
var y c z;
@#endif
varexo e u v w;
parameters rho;
rho = 0.6;
model;
y = rho*y(-1) + e + 0.5*u;
c = 0.4*c(-1) + 0.3*y + u + v;
z = z(-1) + w + 0.2*e;
end;
steady_state_model;
y = 0;
c = 0;
z = 0;
end;
varobs y c z;
shocks;
var e; stderr 0.1;
var u; stderr 0.1;
var v; stderr 0.1;
var w; stderr 0.1;
@#ifdef ME
var y; stderr 0.05;
var c; stderr 0.04;
var z; stderr 0.03;
@#endif
@#ifdef MECORR
corr y, c = 0.5;
corr c, z = 0.3;
@#endif
end;
estimated_params;
rho, 0.6, 0.01, 0.99, BETA_PDF, 0.6, 0.1;
end;
