// a Ramsey problem with an infinite derivative with respect to a Lagrange multiplier and to variables: z^0.5 at 0
var k z c w;
varexo e;
parameters beta alpha delta rho;
beta = 0.987; delta = 0.012; alpha = 0.4; rho = 0.95;
model;
[name='capital']
k = exp(z)*k(-1)^alpha - c + (1-delta)*k(-1);
[name='shock']
z = rho*z(-1) + e;
[name='root']
w = 0.5*w(-1) + z^1.5;
end;
planner_objective ln(c);
ramsey_model(planner_discount=beta, instruments=(c));
initval;
k = ((1/beta-(1-delta))/alpha)^(1/(alpha-1));
c = k^alpha - delta*k;
end;
