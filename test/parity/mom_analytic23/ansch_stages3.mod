// GMM at order 3: csminwel with the analytic gradient, eight iterations in each of two stages (../mom_analytic/ansch_stages.mod at order 3)
@#include "ansch_common.inc"
estimated_params;
  psi1,            1.20,         1e-5,        10;
  psi2,            0.50,         1e-5,        10;
  rhor,            0.50,         1e-5,        0.99999;
  gamst,           0.75,         -5,          5;
  stderr e_r,      0.30,         1e-8,        5;
  stderr e_g,      0.30,         1e-8,        5;
  stderr e_z,      0.30,         1e-8,        5;
  corr e_r,e_g,    0.10,         -1,          1;
end;
@#include "ansch_moments.inc"

method_of_moments(mom_method = GMM, datafile = 'ansch_data.mat', order = 3, pruning, prefilter = 1, weighting_matrix = ['DIAGONAL', 'OPTIMAL'],
                  mode_compute = 4, optim = ('MaxIter', 8), analytic_jacobian, analytic_standard_errors, nograph);
