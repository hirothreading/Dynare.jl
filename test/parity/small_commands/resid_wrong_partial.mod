// resid with one equation satisfied and one not, with equation names (tags)
var x c; varexo e; parameters rho1 rho2; rho1=0.5; rho2=0.2;
model;
[name='ar2']
x = rho1*x(-1) + rho2*x(-2) + e;
[name='forward']
c = 0.5*x + 0.5*c(+1);
end;
initval; x = 0; c = 0.3; e = 0; end;
resid;
resid(non_zero);
