// rbc_bayes.mod with the random-walk Metropolis-Hastings sampler after the mode search.
@#include "rbc_common.inc"

estimated_params;
root_g_1 , 0.50 , 0, 1, beta_pdf      , 0.50 , 0.20;
root_g_2 , 0.10 , 0, 1, beta_pdf      , 0.50 , 0.20;
end;

@#include "rbc_data.inc"

method_of_moments(mom_method = irf_matching, order = 1, mh_nblocks = 2, mh_replic = 1000, nograph);
