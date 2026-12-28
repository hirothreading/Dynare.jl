// model_diagnostics: Jacobians infinite in a lag of an auxiliary variable (the static
// model's auxiliary variable), in a shock and in a deterministic exogenous variable
var x y;
varexo e;
varexo_det d;
model;
x = 0.5*x(-1) + e;
y = 0.5*y(-1) + sqrt(x(-2)) + sqrt(e) + sqrt(d);
end;
initval;
x = 0;
y = 0;
end;
