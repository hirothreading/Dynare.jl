// Purely backward model. Written for this folder.
var y z;
varexo e u;
parameters rho;
rho = 0.8;
model;
  y = rho*y(-1) + e;
  z = 0.5*z(-1) + y + u;
end;
steady;
