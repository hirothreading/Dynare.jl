// model_diagnostics with the block option: blocks evaluated forward (Dynare 7.2 skips them)
var x y z;
varexo e;
model(block);
x = 0.5*x(-1) + e;
y = x + 1;
z = 0.9*z(-1) + 0.1*y;
end;
initval;
y = 1;
z = 1;
end;
