// GMM at order 3 at the calibration, without a search (../mom_analytic/rbc_gmm.mod)
@#include "rbc_common.inc"
varobs c iv n;
estimated_params;
DELTA, , 0, 1;
BETTA, , 0, 1;
B, , 0, 1;
ETAc, , 0, 10;
ALFA, , 0, 1;
RHOA, , 0, 1;
stderr u_a, , 0, 1;
end;
estimated_params_init(use_calibration);
end;
matched_moments;
c;
n;
iv;
c*c;
c*iv;
iv*n;
iv*iv;
n*c;
n*n;
c*c(-1);
n*n(-1);
iv*iv(-1);
c*c(-3);
n*n(-3);
iv*iv(-3);
c*c(-5);
n*n(-5);
iv*iv(-5);
end;

method_of_moments(mom_method = GMM, datafile = 'rbc_data.mat', order = 3, pruning, nobs = 400, prefilter = 1, weighting_matrix = ['DIAGONAL'],
                  mode_compute = 0, analytic_standard_errors, nograph);
