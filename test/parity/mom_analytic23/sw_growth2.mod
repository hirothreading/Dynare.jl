// Smets and Wouters (2007) with the exact growth rates (../particle_filters/sw_growth.inc: the model itself is linear and has no order 2) by GMM at order 2, as ../mom_analytic/sw_gmm.mod:
// nine parameters, 22 centered second moments; one stage of csminwel with the analytic gradient, two iterations.
@#include "sw_growth.inc"
@#include "sw_params.inc"
matched_moments;
@#for v in ["dy", "pinfobs", "robs", "labobs"]
@{v}*@{v};
@{v}*@{v}(-1);
@{v}*@{v}(-4);
@#endfor
dy*pinfobs; dy*robs; dy*labobs; pinfobs*robs; pinfobs*labobs; robs*labobs;
dy*robs(-1); robs*dy(-1); pinfobs*labobs(-2); labobs*pinfobs(-2);
end;

method_of_moments(mom_method = GMM, datafile = 'sw_data.csv', order = 2, pruning, prefilter = 1, weighting_matrix = ['DIAGONAL'], mode_compute = 4, bartlett_kernel_lag = 10,
                  weighting_matrix_scaling_factor = 500, optim = ('MaxIter', 2), analytic_jacobian, analytic_standard_errors, nograph);
