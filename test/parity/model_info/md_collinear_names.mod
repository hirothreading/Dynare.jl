// model_diagnostics: a static Jacobian with one collinear relation of six variables and of six
// equations (0.5*(I - ones/6): more than five names), equations with and without name tags
var x1 x2 x3 x4 x5 x6;
varexo e;
model;
[name='first']
x1 = 0.5*x1(-1) + 0.5*(x1 + x2 + x3 + x4 + x5 + x6)/6 + e;
[name='second']
x2 = 0.5*x2(-1) + 0.5*(x1 + x2 + x3 + x4 + x5 + x6)/6;
x3 = 0.5*x3(-1) + 0.5*(x1 + x2 + x3 + x4 + x5 + x6)/6;
x4 = 0.5*x4(-1) + 0.5*(x1 + x2 + x3 + x4 + x5 + x6)/6;
x5 = 0.5*x5(-1) + 0.5*(x1 + x2 + x3 + x4 + x5 + x6)/6;
x6 = 0.5*x6(-1) + 0.5*(x1 + x2 + x3 + x4 + x5 + x6)/6;
end;
initval;
x1 = 1; x2 = 1; x3 = 1; x4 = 1; x5 = 1; x6 = 1;
end;
