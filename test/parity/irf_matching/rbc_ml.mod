// Example 1 of Dynare 7.2's examples/estimation/rbc_irf_matching.mod: a few values and weights, no priors, newrat then csminwel.
@#include "rbc_common.inc"

estimated_params;
root_g_1 , 0.90 , 0, 1;
root_g_2 , 0.10 , 0, 1;
end;

xx = [1.007,1.117,1.092];
ww = [51,52];

matched_irfs;
var log_y ;  varexo eps_g ;  periods 1, 2   ;  values 0.20, 0.17   ;  weights 360, 140 ;
var ghat  ;  varexo eps_g ;  periods 2 3:5  ;  values 1.01, (xx)   ;  weights 50, 20   ;
var y     ;  varexo eps_g ;  periods 10:11  ;  values (log(1.05))  ;  weights (ww)     ;
end;

method_of_moments(mom_method = irf_matching, mode_compute = 5, additional_optimizer_steps=[4]);
