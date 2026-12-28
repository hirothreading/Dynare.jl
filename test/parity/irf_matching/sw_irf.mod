// Smets and Wouters (2007): nine parameters from the IRFs of output growth, inflation, the interest rate and hours to the
// productivity and the monetary policy shocks. sw_data.inc: the model's own IRFs at other parameter values, written by make_inputs.m.
@#include "sw2007_common.inc"
@#include "sw_params.inc"
@#include "sw_data.inc"

method_of_moments(mom_method = irf_matching, nograph);
