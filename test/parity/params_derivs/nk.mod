// A small New Keynesian model with habits and three shocks, one variable that appears with STEADY_STATE(). Its steady state is found
// numerically. Tests of params_derivs (README.md)
var y pie r a g;
varexo e_a e_r e_g;
parameters beta kappa sigma phi_pi phi_y rho_a rho_r rho_g abar;
beta = 0.99; kappa = 0.12; sigma = 1.6; phi_pi = 1.5; phi_y = 0.2; rho_a = 0.85; rho_r = 0.6; rho_g = 0.7; abar = 0.3;
model;
  (y - 0.5*y(-1) - g)^(-sigma) = beta*exp(r - pie(+1))*(y(+1) - 0.5*y - g(+1))^(-sigma);
  pie = beta*pie(+1) + kappa*(log(y) - a);
  r = rho_r*r(-1) + (1 - rho_r)*(-log(beta) + phi_pi*pie + phi_y*(y/STEADY_STATE(y) - 1)) + e_r/100;
  a = (1 - rho_a)*abar + rho_a*a(-1) + e_a/100;
  g = rho_g*g(-1) + e_g/100;
end;
initval;
  y = 1.3; pie = 0; r = 0.01; a = 0.3; g = 0;
end;
