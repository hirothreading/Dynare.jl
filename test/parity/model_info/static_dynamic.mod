// equations marked static and dynamic: the static model's solution is not a steady state of the dynamic model
var x y;
varexo e;
model;
[static] x = 2;
[dynamic] x = 0.5*x(-1) + e;
y = x + 0.3*y(+1);
end;
