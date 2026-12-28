// A steady_state_model block: resid after it, check with a qz_criterium, model_diagnostics
var y c k;
varexo e;
parameters alpha beta delta sigma;
alpha = 0.33;
beta = 0.97;
delta = 0.06;
sigma = 2;
model;
[name='euler']
c^(-sigma) = beta*c(+1)^(-sigma)*(alpha*exp(e)*k^(alpha-1) + 1 - delta);
[name='resources']
c + k = exp(e)*k(-1)^alpha + (1-delta)*k(-1);
[name='output']
y = exp(e)*k(-1)^alpha;
end;
steady_state_model;
k = ((1/beta - 1 + delta)/alpha)^(1/(alpha-1));
y = k^alpha;
c = y - delta*k;
end;
shocks;
var e; stderr 0.01;
end;
steady;
