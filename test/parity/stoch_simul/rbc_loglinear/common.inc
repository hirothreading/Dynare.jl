// A small RBC model with strictly positive steady-state values of all variables (needed for the
// loglinear option of stoch_simul). Written for test/parity/stoch_simul (README.md); not a published model.
var y c k a;
varexo e;
parameters alpha beta delta rho;
alpha = 0.33;
beta  = 0.99;
delta = 0.025;
rho   = 0.9;

model;
y = a*k(-1)^alpha;
c + k = y + (1-delta)*k(-1);
1/c = beta/c(+1)*(alpha*y(+1)/k + 1 - delta);
log(a) = rho*log(a(-1)) + e;
end;

steady_state_model;
a = 1;
k = (alpha*beta/(1-beta*(1-delta)))^(1/(1-alpha));
y = k^alpha;
c = y - delta*k;
end;

shocks;
var e; stderr 0.01;
end;
