// A static model: neither lags nor leads. Tests of no_lags (README.md)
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
var y n w;
varexo e u;
@#if DET
varexo_det z;
@#endif
parameters alpha chi eta;
alpha = 0.33; chi = 1.5; eta = 0.5*@{PHI};
@#if LINEAR
model(linear);
  y = (1 - alpha)*n + e;
  w = y - n;
  w = chi*n + eta*y + u;
end;
@#else
model;
@#if DET
  y = exp(e + z)*n^(1 - alpha);
@#else
  y = exp(e)*n^(1 - alpha);
@#endif
  w = (1 - alpha)*y/n;
  w = exp(u)*n^chi*y^eta;
end;
@#endif
initval;
  y = @{START}*0.8; n = @{START}*0.8; w = @{START}*0.7;
end;
