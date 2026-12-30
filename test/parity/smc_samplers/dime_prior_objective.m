function fval = dime_prior_objective(x, varargin)
% Minus the log density of the prior DIME_PRIOR (a dprior object): an objective with a constant likelihood, whose posterior is the prior (make_fixtures.m). Hand-written.
global DIME_PRIOR
fval = Inf;
if DIME_PRIOR.admissible(x), fval = -DIME_PRIOR.density(x); end
end
