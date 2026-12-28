// Example 2 of Dynare 7.2's examples/estimation/rbc_irf_matching.mod (all the IRFs of the file, beta priors), with the mode search
// (newrat, the default) only. rbc_data.inc: the values and weights of rbc_irf_matching_data.csv, written by make_inputs.m.
@#include "rbc_common.inc"

estimated_params;
root_g_1 , 0.50 , 0, 1, beta_pdf      , 0.50 , 0.20;
root_g_2 , 0.10 , 0, 1, beta_pdf      , 0.50 , 0.20;
end;

@#include "rbc_data.inc"

method_of_moments(mom_method = irf_matching, order = 1);
