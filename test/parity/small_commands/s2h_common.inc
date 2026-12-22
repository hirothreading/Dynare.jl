// A small estimated model with a lag of 2 (one auxiliary variable for w(-2)) whose steady state
// does not depend on the estimated parameters: smoother2histval after an MCMC
// (PYDYNARE_TRIAGE.md #266). Written for this folder, 2026-12-21. See README.md.
var w z;
varexo e u;

parameters rho1 rho2 m c;

rho1 = 0.5;
rho2 = 0.2;
m = 2;
c = 1;

model;
w - m = rho1*(w(-1) - m) + rho2*(w(-2) - m) + e;
z = c + 0.5*(w - m) + 0.3*(z(-1) - c) + u;
end;

steady_state_model;
w = m;
z = c;
end;

shocks;
var e; stderr 0.1;
var u; stderr 0.05;
end;
