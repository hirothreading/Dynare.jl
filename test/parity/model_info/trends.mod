// a balanced-growth model: the preprocessor removes the trends (deflators) from the equations
parameters alpha beta delta rho gbar;
trend_var(growth_factor=gbar) A;
var(deflator=A) c k y;
var z;
varexo e;
alpha = 0.33; beta = 0.99; delta = 0.025; gbar = 1.005; rho = 0.9;
model;
[name='Euler equation']
1/c = beta/c(+1)*(alpha*y(+1)/k + 1 - delta);
[name='resource constraint']
c + k = y + (1-delta)*k(-1);
[name='production']
y = exp(z)*A^(1-alpha)*k(-1)^alpha;
z = rho*z(-1) + e;
end;
steady_state_model;
z = 0;
yk = (gbar/beta - 1 + delta)/alpha/gbar;
k = gbar*(gbar*yk)^(1/(alpha-1));
y = (k/gbar)^alpha;
c = y - k + (1-delta)*k/gbar;
end;
