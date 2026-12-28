// a complete steady_state_model block whose values do not solve the model
var x y;
varexo e;
parameters a;
a = 0.5;
model;
x = a*x(-1) + 1 + e;
y = x + 0.3*y(+1);
end;
steady_state_model;
x = 1/(1-a);
y = 1;
end;
