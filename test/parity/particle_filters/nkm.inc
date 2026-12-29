// The NKM of nkm_states.inc with a measurement error on each observed variable and five estimated parameters: phipi, h, rhos, sigs and sigi.
// CORR: correlated measurement errors. ME: the measurement errors are estimated too. ERRORS: the number of measurement errors (3 by default). NO_SHOCK: a
// shock without variance.
@#ifndef ERRORS
@#define ERRORS = 3
@#endif
@#include "nkm_states.inc"
shocks;
@#if ERRORS > 0
var yg; stderr 0.002;
var pi; stderr 0.001;
@#endif
@#if ERRORS > 2
var inom; stderr 0.0005;
@#endif
@#ifdef NO_SHOCK
var epsi; stderr 0;
@#endif
var epss; stderr 1;
@#ifdef CORR
corr yg, pi = @{CORR};
corr yg, inom = 0.1;
@#endif
end;
@#ifdef ME
estimated_params;
stderr yg, 0.002, inv_gamma_pdf, 0.002, 0.001;
stderr pi, 0.001, gamma_pdf, 0.001, 0.0005;
end;
@#endif
estimated_params_remove;
varphip; phiy; rhoi; sigz;
end;
