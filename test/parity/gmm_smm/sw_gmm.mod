// Smets and Wouters (2007): nine parameters from the second moments of four observed variables, by GMM at order 1 with centered moments.
// sw_data.csv: a simulation of the model at other parameter values, written by make_inputs.m.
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

method_of_moments(mom_method = GMM, datafile = 'sw_data.csv', prefilter = 1, mode_compute = 4, bartlett_kernel_lag = 10,
                  weighting_matrix_scaling_factor = 500, nograph);
