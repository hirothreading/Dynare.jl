// SMM with measurement errors and missing observations, first and second moments, the data in a .csv file (rbc_missing.csv) and the weighting
// matrix of the second stage in a .mat file (rbc_weights.mat), both written by make_inputs.m
@#include "rbc_common.inc"
varobs n c iv;
shocks; var c; stderr 0.004; end;
estimated_params;
B, 0.5, 0, 1;
ETAc, 1.6, 0, 10;
RHOA, 0.95, 0, 1;
stderr u_a, 0.0072, 0, 1;
stderr n, 0.01, 0, 1;
stderr iv, 0.02, 0, 1;
corr n, iv, 0.2;
end;
matched_moments;
c; n; iv;
c*c; c*iv; c*n; iv*iv; iv*n; n*n;
c*c(-1); n*n(-1); iv*iv(-1); c*iv(2);
end;

method_of_moments(mom_method = SMM, datafile = 'rbc_missing.csv', order = 2, pruning, burnin = 30, simulation_multiple = 2, bounded_shock_support,
                  prefilter = 1, weighting_matrix = ['identity_matrix', 'rbc_weights.mat'], mode_compute = 0, nograph);
