// Small linear model with two random walks (z, x) and two stationary variables (y, c), for the diffuse
// filter and smoother with an indefinite covariance matrix (cases_smoother.txt here, and
// ../initial_estimation_checks/cases_diffuse.txt). Each case adds its varobs, shocks and commands.
var y c z x;
varexo e u v w;
parameters rho;
rho = 0.6;
model;
y = rho*y(-1) + e + 0.5*u;
c = 0.4*c(-1) + 0.3*y + u + v;
z = z(-1) + w;
x = x(-1) + 0.5*v;
end;
steady_state_model;
y = 0;
c = 0;
z = 0;
x = 0;
end;
