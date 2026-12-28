// SMM at orders 1 to 3 at fixed points (no search), with moments of order 3 and 4. YGR^3 and YGR(-1)^3 are the same moment.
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
matched_moments;
YGR; INFL; INT;
YGR^2; INFL^2; INT*INT; YGR*INFL; YGR*INT(1); INFL(-1)*YGR(1); YGR*YGR(-1); INFL*INFL(-2); INT(2)*INT(-1);
YGR^3; INFL(1)^2*YGR; INT^2*INFL(-1)^2; YGR(-1)^3;
end;

method_of_moments(mom_method = SMM, datafile = 'ansch_data.mat', order = 3, pruning, nobs = 150, burnin = 40, simulation_multiple = 2, seed = 7,
                  bartlett_kernel_lag = 5, mode_compute = 0, nograph);
