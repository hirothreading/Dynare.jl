function [x, M_] = nudge_estimation(x, M_)
% Called by the copy of dynare_estimation_1.m that make_noise.m writes: the initial values and the parameters of the model with the
% perturbation of the measured-noise criterion for run CMAES_NUDGE (0: none).
    global CMAES_NUDGE
    if CMAES_NUDGE == 0, return, end
    p = [x; M_.params];
    S = 2*(rand(RandStream('mt19937ar', 'Seed', 20261222), numel(p), 4) > 0.5) - 1;
    s = S(:, CMAES_NUDGE);
    p = p.*(1 + 1e-13*s) + (p == 0).*(1e-13*s);
    x = p(1:numel(x));
    M_.params = p(numel(x)+1:end);
end
