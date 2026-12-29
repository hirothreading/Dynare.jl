// A model of two equations written for make_behaviour.m. UNIT: the state has a unit root. EXPLOSIVE: its approximation at order 2 explodes without pruning.
var a z;
varexo e;
parameters rho, curvature;
@#ifdef UNIT
rho = 1;
@#else
rho = 0.9;
@#endif
@#ifdef EXPLOSIVE
curvature = 5;
@#else
curvature = 0;
@#endif
model;
a = rho*a(-1) + curvature*a(-1)^2 + e;
z = 0.5*z(+1) + 0.1*a + 0.01*a^2;
end;
steady_state_model;
a = 0;
z = 0;
end;
shocks;
var e; stderr 1;
var z; stderr 0.1;
end;
varobs z;
estimated_params;
stderr e, 1, inv_gamma_pdf, 1, 1;
end;
