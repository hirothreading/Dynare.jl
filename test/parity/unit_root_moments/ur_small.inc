// A random walk x (root rho_x, 1 in ur_coint), a stationary AR(1) z, y = x + z (nonstationary), its first
// difference dy (stationary: y is cointegrated with x) and a forward-looking stationary variable w.
// Three states: x, z, y (eigenvalues rho_x, rho_z, 0).
var x z y dy w;
varexo ex ez;
parameters rho_x rho_z;
rho_z = 0.8;
model(linear);
x = rho_x*x(-1) + ex;
z = rho_z*z(-1) + ez;
y = x + z;
dy = y - y(-1);
w = 0.5*w(+1) + z;
end;
shocks;
var ex; stderr 1;
var ez; stderr 0.5;
end;
