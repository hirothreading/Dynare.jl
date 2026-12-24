// cc_diffuse.inc with the sum s of the two random walks, for the diffuse smoother where only s is observed
// (cases_smoother_diffuse.txt): their difference is a unit root that the data don't identify.
var y c z x s;
varexo e u v w;
parameters rho;
rho = 0.6;
model;
y = rho*y(-1) + e + 0.5*u;
c = 0.4*c(-1) + 0.3*y + u + v;
z = z(-1) + w;
x = x(-1) + 0.5*v;
s = z + x;
end;
steady_state_model;
y = 0;
c = 0;
z = 0;
x = 0;
s = 0;
end;
