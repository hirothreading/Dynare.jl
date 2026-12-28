// A purely forward model: no variable has a lag. q and v are forward-looking, r and c static. Tests of no_lags (README.md)
@#ifndef LINEAR
  @#define LINEAR = 0
@#endif
@#ifndef PHI
  @#define PHI = 0.8
@#endif
@#ifndef DET
  @#define DET = 0
@#endif
@#ifndef START
  @#define START = 1.02
@#endif
var r q c v;
varexo e u;
@#if DET
varexo_det z;
@#endif
parameters beta alpha delta phi;
beta = 0.96; alpha = 0.9; delta = 0.3; phi = @{PHI};
@#if LINEAR
model(linear);
  c = delta*e;
  q = beta*alpha*q(+1) + beta*c + u;
  r = q(+1) - q + 0.5*c + 0.1*v(+1);
  v = phi*v(+1) + 0.2*q - 0.3*e;
end;
@#else
model;
@#if DET
  c = exp(delta*e + z);
@#else
  c = exp(delta*e);
@#endif
  q = beta*(q(+1) + c)^alpha*exp(u);
  r = (q(+1) + c)/q + 0.1*v(+1);
  v = v(+1)^phi*q^0.2*exp(-0.3*e);
end;
@#endif
initval;
  c = @{START}; q = @{START}*7; r = @{START}*1.2; v = @{START}*1.5;
end;
