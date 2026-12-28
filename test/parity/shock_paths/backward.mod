// A purely backward model. Written for this folder.
var a b;
varexo u v;
parameters rho phi;
rho = 0.8; phi = 0.3;
model;
  a = rho*a(-1) + u;
  b = phi*b(-1) + a^2 + v;
end;
initval;
  a = 0; b = 0; u = 0; v = 0;
end;
steady;
