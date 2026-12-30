// A small model whose solution can fail each of the conditions of Blanchard and Kahn (README.md). b: root of the forward-looking
// variable w; rho: root of x; kappa: the effect of w on x. With kappa = 0, abs(b) < 1 and rho > 1 the number of explosive roots is
// right and the rank condition fails: no choice of w stabilises x. With kappa != 0 the model has a solution, of the order of 1/kappa.
// SCALAR = 1: without q, one forward-looking variable. MATLAB's rcond(Z22) is then 1 unless Z22 is exactly zero.
@#ifndef SCALAR
@#define SCALAR = 0
@#endif
var y x w z;
@#if !SCALAR
var q;
@#endif
varexo e u;
parameters a b rho kappa;
a = 0.8; b = 1.5; rho = 0.6; kappa = 0;
model;
y^2 = a + x;
x = rho*x(-1) + kappa*w + e;
w(+1) = b*w - x - 0.1*z;
z = 0.4*z(-1) + 0.3*u;
@#if !SCALAR
q = 0.5*q(+1) + z + 0.2*w;
@#endif
end;
steady_state_model;
x = 0; z = 0; w = 0; y = sqrt(a);
@#if !SCALAR
q = 0;
@#endif
end;
shocks;
var e; stderr 0.1;
var u; stderr 0.2;
end;
