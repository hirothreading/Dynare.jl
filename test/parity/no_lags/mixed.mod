// The control: a model with lags and leads (k both, a purely backward, c purely forward, y static). Tests of no_lags (README.md)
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
var y c k a;
varexo e u;
@#if DET
varexo_det z;
@#endif
parameters beta alpha delta rho;
beta = 0.96; alpha = 0.33; delta = 0.1; rho = @{PHI};
@#if LINEAR
model(linear);
  y = a + alpha*k(-1);
  c = c(+1) - 0.13*(a(+1) + (alpha - 1)*k) + 0.1*u;
  k = 0.96*k(-1) + 0.35*y - 0.3*c;
  a = rho*a(-1) + e;
end;
@#else
model;
  y = a*k(-1)^alpha;
  1/c = beta/c(+1)*(alpha*a(+1)*k^(alpha - 1) + 1 - delta)*exp(0.1*u);
  k = (1 - delta)*k(-1) + y - c;
@#if DET
  a = a(-1)^rho*exp(e + z);
@#else
  a = a(-1)^rho*exp(e);
@#endif
end;
@#endif
initval;
  k = @{START}*3.6; a = @{START}; y = @{START}*1.5; c = @{START}*1.2;
end;
