// The model of ../covariance_checks/cc_model.inc with an occasionally binding lower bound on y and a zero
// steady state (NKM's steady state is not zero, and MATLAB rejects prefilter = 1 with it earlier).
var y ystar c k;
varexo e u v;
parameters rho;
rho = 0.6;
model;
ystar = rho*y(-1) + e + 0.5*u;
[name = 'bound', relax = 'low']
y = ystar;
[name = 'bound', bind = 'low']
y = -0.3;
c = 0.4*c(-1) + 0.3*y + u + v;
k = 0.9*k(-1) + 0.1*y + v;
end;
steady_state_model;
y = 0;
ystar = 0;
c = 0;
k = 0;
end;
occbin_constraints;
name 'low'; bind ystar < -0.3; relax ystar > -0.3;
end;
shocks;
var e; stderr 0.1;
var u; stderr 0.1;
var v; stderr 0.1;
end;
varobs y c k;
