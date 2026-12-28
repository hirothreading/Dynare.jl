// Dynare 7.2's NKM without its constraint (nkm_unconstrained.inc). IRFs of output growth, the interest rate and inflation to the risk premium and the interest rate shocks.
// nkm_data.inc: the model's own IRFs at other parameter values, written by make_inputs.m.
@#include "nkm_unconstrained.inc"

estimated_params_remove;
sigz;
end;
@#include "nkm_data.inc"

method_of_moments(mom_method = irf_matching, nograph);
