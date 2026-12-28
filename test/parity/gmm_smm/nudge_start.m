function [p, x] = nudge_start(p, x)
% Called by the copy of +mom/run.m that make_noise.m writes: the parameters of the model and the starting values of the estimated ones with the
% perturbation of the measured-noise criterion for run MOM_NUDGE (0: none).
global MOM_NUDGE
if MOM_NUDGE == 0, return, end
S = 2*(rand(RandStream('mt19937ar', 'Seed', 20261222), numel(p) + numel(x), 4) > 0.5) - 1;
v = [p(:); x(:)];
v = v.*(1 + 1e-13*S(:, MOM_NUDGE)) + (v == 0).*(1e-13*S(:, MOM_NUDGE));
p(:) = v(1:numel(p));
x(:) = v(numel(p)+1:end);
end
