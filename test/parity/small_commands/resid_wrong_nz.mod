// resid at initial values that are not the steady state
var x c; varexo e; parameters rho1 rho2; rho1=0.5; rho2=0.2;
model;
x = rho1*x(-1) + rho2*x(-2) + e;
c = 0.5*x + 0.5*c(+1);
end;
initval; x = 1; c = 0.3; e = 0; end;
resid(non_zero);
