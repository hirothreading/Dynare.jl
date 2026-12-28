// SMM at order 2 with a mode search by newrat, then csminwel: five of the parameters of ansch_gmm.mod
@#include "ansch_common.inc"
estimated_params;
rhor, 0.60, 1e-5, 0.99999;
gamst, 0.75, -5, 5;
stderr e_g, 0.50, 1e-8, 5;
stderr e_z, 0.30, 1e-8, 5;
psi1, 1.20, 1e-5, 10;
end;
@#include "ansch_moments.inc"

method_of_moments(mom_method = SMM, datafile = 'ansch_data.mat', order = 2, pruning, nobs = 250, burnin = 50, simulation_multiple = 2, bounded_shock_support,
                  mode_compute = 5, additional_optimizer_steps = [4], weighting_matrix = ['diagonal', 'optimal'], nograph);
