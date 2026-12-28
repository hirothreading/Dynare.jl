// A steady state with an infinite value: model_diagnostics cannot compute it
var x y;
varexo e;
model;
x = 0.5*x(-1) + e;
y = 1/x + 0.1*y(+1);
end;
initval;
x = 0;
y = 1;
end;
