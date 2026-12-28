// model_diagnostics: a steady_state_model block giving Inf
var y z;
varexo e;
parameters a;
a = 0;
model;
y = .5*y(-1) + e;
z = y + 1;
end;
steady_state_model;
y = 0;
z = 1/a;
end;
