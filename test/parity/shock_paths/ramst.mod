// The model of Dynare's tests/deterministic_simulations/ramst_shock_paths.mod (SOURCE.md)

var c k;
varexo x g;

parameters alph gam delt bet aa;
alph=0.5;
gam=0.5;
delt=0.02;
bet=0.05;
aa=0.5;

model;
c + g + k - aa*x*k(-1)^alph - (1-delt)*k(-1);
c^(-gam) - (1+bet)^(-1)*(aa*alph*x(+1)*k^(alph-1) + 1 - delt)*c(+1)^(-gam);
end;

initval;
x = 1;
g = 0;
k = ((delt+bet)/(1.0*aa*alph))^(1/(alph-1));
c = aa*k^alph-delt*k;
end;

@#ifndef NUMERICAL_STEADY_STATE
steady_state_model;
k = ((delt+bet)/(x*aa*alph))^(1/(alph-1));
c = aa*x*k^alph-delt*k-g;
end;
@#endif

steady;
