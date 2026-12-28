var y c k a;
varexo e u;
parameters alpha beta delta rho sigma;
alpha = 0.33; beta = 0.99; delta = 0.025; rho = 0.9; sigma = 2;

model;
c^(-sigma) = beta*c(+1)^(-sigma)*(alpha*exp(a(+1))*k^(alpha-1) + 1 - delta);
y = exp(a)*k(-1)^alpha;
k = y - c + (1 - delta)*k(-1) + u;
a = rho*a(-1) + e;
end;

initval;
k = ((1/beta - 1 + delta)/alpha)^(1/(alpha - 1));
y = k^alpha;
c = y - delta*k;
a = 0;
end;

steady;
