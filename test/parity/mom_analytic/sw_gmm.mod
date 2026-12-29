// Smets and Wouters (2007) as ../gmm_smm/sw_gmm.mod (nine parameters, 22 centered second moments), with the analytic derivatives.
// csminwel stops after 15 iterations in each stage: without a limit MATLAB's first stage makes 6000 evaluations for the last 1e-3 of its value.
// sw_data.csv: a simulation of the model at other parameter values, written by ../gmm_smm/make_inputs.m.
@#include "sw2007_common.inc"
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

method_of_moments(mom_method = GMM, datafile = 'sw_data.csv', order = 1, prefilter = 1, mode_compute = 4, bartlett_kernel_lag = 10,
                  weighting_matrix_scaling_factor = 500, optim = ('MaxIter', 15), analytic_jacobian, analytic_standard_errors, nograph);
