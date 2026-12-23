// Two unit roots (independent random walks t1, t2), nonstationary y1, y2, a stationary combination c12 of
// them and a stationary difference d2 (README.md)
var t1 t2 s y1 y2 c12 d2;
varexo e1 e2 e3;
model(linear);
t1 = t1(-1) + e1;
t2 = t2(-1) + e2;
s = 0.7*s(-1) + e3;
y1 = t1 + t2 + s;
y2 = t1 - s;
c12 = y1 - y2 - t2;
d2 = t2 - t2(-1);
end;
shocks;
var e1; stderr 1;
var e2; stderr 0.3;
var e3; stderr 0.5;
end;
stoch_simul(order=1, irf=0, nograph, ar=3, contemporaneous_correlation, conditional_variance_decomposition=[1 4]);
