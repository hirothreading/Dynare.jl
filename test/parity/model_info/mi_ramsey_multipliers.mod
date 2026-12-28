// model_info of a Ramsey problem: Lagrange multipliers (auxiliary variables) with a lag, a lead and
// none (purely static); without an auxiliary variable that has an original expression (M_.aux_vars
// without the field orig_expr), Dynare's error at the first multiplier: a lead of two (an auxiliary
// variable with one) gives the field; the multiplier of a static equation (q) is purely static
var k z c i w q;
varexo e;
parameters beta alpha delta rho;
beta = 0.987; delta = 0.012; alpha = 0.4; rho = 0.95;
model;
k = exp(z)*k(-1)^alpha - c + (1-delta)*k(-1);
z = rho*z(-1) + e;
i = k - (1-delta)*k(-1);
w = z(+2);
q = 2*c;
end;
planner_objective ln(c);
ramsey_model(planner_discount=beta, instruments=(c));
