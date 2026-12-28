// Dynare 7.2's NKM without its constraint (nkm_unconstrained.inc), nonlinear: the first and second moments of output growth, the interest rate and
// inflation by GMM. nkm_data.csv: a simulation of the model at other parameter values, written by make_inputs.m.
@#include "nkm_unconstrained.inc"

estimated_params_remove;
sigz;
end;
matched_moments;
yg; inom; pi;
yg*yg; inom*inom; pi*pi; yg*inom; yg*pi; inom*pi;
yg*yg(-1); inom*inom(-1); pi*pi(-1); inom*pi(-1); pi*inom(-1); inom*inom(-4); pi*pi(-4);
end;

method_of_moments(mom_method = GMM, datafile = 'nkm_data.csv', order = 2, pruning, prefilter = 1, weighting_matrix = ['DIAGONAL'],
                  weighting_matrix_scaling_factor = 200, mode_compute = 4, nograph);
