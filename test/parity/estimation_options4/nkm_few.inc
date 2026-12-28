// The NKM of Dynare 7.2's tests/occbin/filter (../occbin_nkm/NKM_common.inc) with its constraint and five estimated parameters:
// phipi (unbounded prior), h, rhos, sigs and sigi.
@#include "NKM_common.inc"

estimated_params_remove;
varphip; phiy; rhoi; sigz;
@#ifdef FOUR
h;
@#endif
end;
occbin_setup(likelihood_piecewise_kalman_filter);
