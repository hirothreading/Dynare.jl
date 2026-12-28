// A purely backward model: no variable has a lead. k and a have a lag, y and i are static. Tests of no_lags (README.md)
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
var y k i a;
varexo e u;
@#if DET
varexo_det z;
@#endif
parameters s alpha delta rho;
s = 0.25; alpha = 0.33; delta = 0.1; rho = @{PHI};
@#if LINEAR
model(linear);
  y = a + alpha*k(-1) + 0.2*u;
  k = (1 - delta)*k(-1) + delta*i;
  i = y + 0.1*u;
  a = rho*a(-1) + e;
end;
@#else
model;
  y = a*k(-1)^alpha*exp(0.2*u);
  k = (1 - delta)*k(-1) + i;
  i = s*y*exp(0.1*u);
@#if DET
  a = a(-1)^rho*exp(e + z);
@#else
  a = a(-1)^rho*exp(e);
@#endif
end;
@#endif
initval;
  k = @{START}*3.9; a = @{START}; y = @{START}*1.5; i = @{START}*0.38;
end;
