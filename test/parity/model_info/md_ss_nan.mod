// model_diagnostics: a steady_state_model block giving NaN
var y z;
varexo e;
parameters a b;
a = 0;
b = 1/a;
model;
y = .5*y(-1) + e;
z = y + 1;
end;
steady_state_model;
y = 0;
z = a*b;
end;
