function LIK = filter_recorder(ReducedForm, Y, start, ParticleOptions, ThreadsOptions, options_, M_)
% Put by the fixture scripts in the place of the filter (options_.particle.algorithm): calls Dynare's filter, PF.algorithm, and keeps its second output (the log
% density of each period) and the reduced form.
global PF
PF.simulated = numel(PF.draws);   % the numbers drawn before belong to the simulation of nonlinear_filter_initialization = 2
PF.reduced_form = ReducedForm;
PF.lik = [];
[LIK, PF.lik] = feval(PF.algorithm, ReducedForm, Y, start, ParticleOptions, ThreadsOptions, options_, M_);
end
