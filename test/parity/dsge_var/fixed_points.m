function points = fixed_points(x0, xend, B, names)
% The fixed points of the DSGE-VAR parity test (make_fixtures.m, make_noise.m): name, estimated parameters, weight of the prior (M_.params). The starting values,
% the end of the search, points around it (within the bounds) and outside the bounds, a point without a unique solution, one with a unit root, and,
% for a calibrated weight, other weights at the starting values (one below the limit of a proper prior).
global M_ dataset_ dataset_info
iw = strcmp(M_.param_names, 'dsge_prior_weight');
kw = find(strcmp(names, 'dsge_prior_weight'));
w = M_.params(iw);
points = {'start', x0, w; 'end', xend, w};
s = RandStream('mt19937ar', 'Seed', 19);
for k = 1:4
    x = xend .* (1 + 0.15*(2*rand(s, numel(xend), 1) - 1));
    width = min(1, B.ub - B.lb);
    points(end+1, :) = {sprintf('near%d', k), max(min(x, B.ub - 0.02*width), B.lb + 0.02*width), w}; %#ok<AGROW>
end
i = find(isfinite(B.lb), 1); x = xend; x(i) = B.lb(i) - 0.1; points(end+1, :) = {'below', x, w};
i = find(isfinite(B.ub), 1);
if ~isempty(i), x = xend; x(i) = B.ub(i) + 0.2; points(end+1, :) = {'above', x, w}; end
for q = {'gampie', 0.6}'
    i = find(strcmp(names, q{1}));
    if ~isempty(i), x = x0; x(i) = q{2}; points(end+1, :) = {'indeterminate', x, w}; end
end
i = find(strcmp(names, 'rhoa') & B.ub == 1);
if ~isempty(i), x = x0; x(i) = 1; points(end+1, :) = {'unit_root', x, w}; end
minimum = (size(dataset_info.mXX, 1) + dataset_.vobs)/dataset_.nobs;
if isempty(kw)
    for v = [0.9*minimum, 1.05*minimum, 1.7, 25, Inf]
        points(end+1, :) = {sprintf('weight%.3g', v), x0, v}; %#ok<AGROW>
    end
else
    x = x0; x(kw) = 0.5*minimum; points(end+1, :) = {'low_weight', x, w};
end
end
