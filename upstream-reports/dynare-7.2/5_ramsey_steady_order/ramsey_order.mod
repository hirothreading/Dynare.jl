// Ramsey problem of a growth model with two instruments (k and n). The two files differ only in the order in which the
// variables are declared: ZFIRST=1 (default) declares z first, -DZFIRST=0 declares it last.
@#ifndef ZFIRST
@#define ZFIRST=1
@#endif
@#if ZFIRST
var z c k n y;
@#else
var c k n y z;
@#endif
varexo e;
parameters alpha delta rho beta chi eta;
alpha = 0.33; delta = 0.1; rho = 0.9; beta = 0.96; chi = 1.2; eta = 1.5;
model;
y = exp(z)*k(-1)^alpha*n^(1-alpha);
c + k = y + (1-delta)*k(-1);
z = rho*z(-1) + e;
end;
steady_state_model;
z = 0;
y = k^alpha*n^(1-alpha);
c = y - delta*k;
end;
initval;
k = 8;
n = 0.7;
end;
shocks;
var e; stderr 0.01;
end;
planner_objective ln(c) - chi*n^(1+eta)/(1+eta);
ramsey_model(instruments=(k,n), planner_discount=beta);
steady;

verbatim;
for name = {'c', 'k', 'n', 'y', 'z'}
    fprintf('CHECK %s = %.8f\n', name{1}, oo_.steady_state(strcmp(name{1}, M_.endo_names)));
end
end;
