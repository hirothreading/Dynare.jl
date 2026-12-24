// The small model of the prior tests (README.md): three shocks, one observed variable; the parameters
// b1, ... of pb_priors.mod don't enter it.
var y z;
varexo e u v;
parameters rho b1 b2 b3 b4 b5 b6 b7 g1 g2 g3 g4 g5 g6 g7 n1 n2 n3 n4 i1 i2 i3 i4 i5 i6 i7 i8 i9
           u1 u2 u3 j1 j2 j3 j4 w1 w2 w3 w4 w5 w6;
rho = 0.6;
b1 = 0; b2 = 0; b3 = 0; b4 = 0; b5 = 0; b6 = 0; b7 = 0;
g1 = 0; g2 = 0; g3 = 0; g4 = 0; g5 = 0; g6 = 0; g7 = 0;
n1 = 0; n2 = 0; n3 = 0; n4 = 0;
i1 = 0; i2 = 0; i3 = 0; i4 = 0; i5 = 0; i6 = 0; i7 = 0; i8 = 0; i9 = 0;
u1 = 0; u2 = 0; u3 = 0; j1 = 0; j2 = 0; j3 = 0; j4 = 0;
w1 = 0; w2 = 0; w3 = 0; w4 = 0; w5 = 0; w6 = 0;
model;
y = rho*y(-1) + e + z;
z = 0.5*z(-1) + u + v;
end;
steady_state_model;
y = 0;
z = 0;
end;
shocks;
var e; stderr 0.1;
var u; stderr 0.1;
var v; stderr 0.1;
end;
varobs y;
