// Small RBC model with equation tags and no steady_state_model block, used for the `resid` fixtures.
// The initval block is deliberately not a steady state.
var c k y a;
varexo e;
parameters alpha beta delta rho;

alpha = 0.33;
beta  = 0.99;
delta = 0.025;
rho   = 0.9;

model;
[name='Euler equation']
1/c = beta*(1/c(+1))*(alpha*exp(a(+1))*k^(alpha-1)+1-delta);
[name='Resource constraint']
c + k = exp(a)*k(-1)^alpha + (1-delta)*k(-1);
[name='Production function']
y = exp(a)*k(-1)^alpha;
[name='Technology process']
a = rho*a(-1) + e;
end;

initval;
c = 1;
k = 1;
y = 1;
a = 0.1;
end;

shocks;
var e; stderr 0.01;
end;

endval;
c = 0.5;
k = 0.5;
y = 0.5;
a = 0;
end;
resid;
