function x = cmaes_nudge(x)
% The values with the perturbation of the measured-noise criterion for the run CMAES_NUDGE, 1 to 4 (0: none), see make_noise.m.
    global CMAES_NUDGE
    if CMAES_NUDGE == 0, return, end
    S = 2*(rand(RandStream('mt19937ar', 'Seed', 20261222), numel(x), 4) > 0.5) - 1;
    s = S(:, CMAES_NUDGE);
    x = x.*(1 + 1e-13*s) + (x == 0).*(1e-13*s);
end
