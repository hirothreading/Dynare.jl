// model_diagnostics of a Ramsey problem with fewer instruments than omitted equations
var k z c U l;
varexo e;
parameters beta gamma alpha delta rho s;
beta = 0.987; gamma = 1; delta = 0.012; alpha = 0.4; rho = 0.95; s = 0.07;
model;
[name='capital']
k=exp(z)*k(-1)^(alpha)*l^(1-alpha)-c+(1-delta)*k(-1);
z=rho*z(-1)+s*e;
U=ln(c)-l^2/2;
end;
shocks;
var e;
stderr 1;
end;
planner_objective ln(c)-l^2/2;
ramsey_model(instruments=(c), planner_discount=beta);
initval;
   l = 1;
   k = ((1/beta-(1-delta))/alpha)^(1/(alpha-1));
   c = k^alpha-delta*k;
end;
