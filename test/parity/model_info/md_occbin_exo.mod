// OccBin with a non-zero steady state of the exogenous variables: model_diagnostics' warning
var y i;
varexo e;
parameters rho phi;
rho = 0.5;
phi = 1.5;
model;
[name='y']
y = rho*y(-1) + e;
[name='i', bind='zlb']
i = 0;
[name='i', relax='zlb']
i = 0.01 + phi*y;
end;
occbin_constraints;
name 'zlb'; bind i <= 0; relax i > 0;
end;
initval;
e = 0.1;
y = 0.2;
i = 0.31;
end;
steady;
