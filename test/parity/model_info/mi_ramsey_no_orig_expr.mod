// model_info of a Ramsey problem whose auxiliary variables are all multipliers or lags (M_.aux_vars
// without the field orig_expr): Dynare's error at the first one listed
var k z c i;
varexo e;
parameters beta alpha delta rho;
beta = 0.987; delta = 0.012; alpha = 0.4; rho = 0.95;
model;
k = exp(z)*k(-1)^alpha - c + (1-delta)*k(-1);
z = rho*z(-1) + e;
i = k - (1-delta)*k(-1);
end;
planner_objective ln(c);
ramsey_model(planner_discount=beta, instruments=(c));
