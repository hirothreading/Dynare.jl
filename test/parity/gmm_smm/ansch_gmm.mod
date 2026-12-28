// GMM at order 2 (AnScho_GMM_estimParams1.mod of Dynare's test suite with csminwel and two stages)
@#include "ansch_common.inc"
estimated_params;
  %tau,             1.50,         1e-5,        10;
  %kap,             0.15,         1e-5,        10;
  psi1,            1.20,         1e-5,        10;
  psi2,            0.50,         1e-5,        10;
  rhor,            0.50,         1e-5,        0.99999;
  %rhog,            0.50,         1e-5,        0.99999;
  %rhoz,            0.50,         1e-5,        0.99999;
  %rrst,            1.20,         1e-5,        10;
  %pist,            3.00,         1e-5,        20;
  gamst,           0.75,         -5,          5;
  stderr e_r,      0.30,         1e-8,        5;
  stderr e_g,      0.30,         1e-8,        5;
  stderr e_z,      0.30,         1e-8,        5;
  corr e_r,e_g,    0.10,         -1,          1;
end;
@#include "ansch_moments.inc"

method_of_moments(mom_method = GMM, datafile = 'ansch_data.mat', order = 2, pruning, mode_compute = 4, se_tolx = 1e-6, nograph);
