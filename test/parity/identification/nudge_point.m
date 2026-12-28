function [params, model_params] = nudge_point(params, model_params)
% the perturbation of the measured-noise criterion at the point of identification.analysis (make_noise.m)
global IDENT_NUDGE %#ok<GVMIS>
if isempty(IDENT_NUDGE) || IDENT_NUDGE == 0, return, end
n = numel(model_params);
S = 2*(rand(RandStream('mt19937ar', 'Seed', 20261222), n + numel(params), 4) > 0.5) - 1;
s = 1e-13*S(:, IDENT_NUDGE);
model_params(:) = model_params(:).*(1 + s(1:n)) + (model_params(:) == 0).*s(1:n);
params(:) = params(:).*(1 + s(n+1:end)) + (params(:) == 0).*s(n+1:end);
end
