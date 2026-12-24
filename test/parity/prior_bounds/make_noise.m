% Measured noise of MATLAB's results for the prior i8 of pb_priors.mod (inverse gamma 1, mean 1, standard deviation
% 0.01), whose hyperparameters solve an ill-conditioned equation (README.md): the criterion for ill-conditioned test
% points, ../measured_noise.jl. Run it through PART=noise ./run_matlab.sh.
%
% pb_priors.mod is run as in make_fixtures.m. The results for i8 are then computed again from bayestopt_ as set_prior.m
% does (inverse_gamma_specification, compute_prior_mode), with the prior's mean and standard deviation as declared
% (base) and 4 times with each of the two replaced by p*(1 + 1e-13*s) (s = +-1, drawn once from a fixed seed). The
% default bounds p3 = 0 and p4 = Inf are not parameters of the .mod file and stay as they are.
% move = max over the 4 runs of |value(perturbed) - value(base)|, for
%   p5, p6, p7; lb and ub of prior_bounds with prior_trunc 1e-10 and 0.05; the log density (priordens) at the points of
%   fixtures_priors.csv; the curve of plot_priors (draw_prior_density) at points 1, 50, 100, 150, 200; and the
%   distribution function at the base's two bounds for prior_trunc = 0.05 (quantities cdf_lb, cdf_ub: with gamcdf, the
%   inverse of the gaminv of prior_bounds.m).
% The base must reproduce the rows of fixtures_priors.csv bit for bit (asserted; the script stops otherwise).
%
% Output (OUT_DIR): fixtures_noise.csv (model,point,quantity,name,value,move), value = MATLAB's base value. %.17g.
% Uses MATLAB Dynare 7.2 routines only; no value is typed in here. Runs stock Dynare 7.2
% (../_common/use_stock_dynare72.m).
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
addpath(pwd);
outdir = getenv('OUT_DIR');
assert(~isempty(outdir), 'OUT_DIR is not set');
global M_ options_ oo_ estim_params_ bayestopt_
SEED = 20261224;   % fixed in advance (2026-12-24), recorded in the output header
NRUNS = 4;
REL = 1e-13;
PRIOR = 'i8';
m = 'pb_priors';
t0 = tic;
perturb = @(v, s) (v ~= 0) .* v .* (1 + REL * s) + (v == 0) .* (REL * s);

dynare(m, 'noclearall', 'nograph');
% dynare_estimation_init as the estimation command calls it (make_fixtures.m)
options_.datafile = 'cc_data.csv';
options_.first_obs = 1;
options_.mode_compute = 0;
options_.plot_priors = 0;
if isempty(oo_.steady_state), oo_.steady_state = zeros(M_.endo_nbr, 1); end
if isempty(oo_.exo_steady_state), oo_.exo_steady_state = zeros(M_.exo_nbr, 1); end
[~, ~, ~, ~, ~, ~, ~, ~, bt0] = dynare_estimation_init({}, M_.fname, [], M_, options_, oo_, estim_params_, bayestopt_);
i = find(strcmp(bt0.name(:), PRIOR));
assert(numel(i) == 1 && bt0.pshape(i) == 4, 'prior %s: one inverse gamma 1 prior expected', PRIOR);

% the committed rows of the prior: {point, quantity, value}
committed = cell(0, 3);
for l = regexp(fileread(fullfile(outdir, 'fixtures_priors.csv')), '\r?\n', 'split')
    c = strsplit(l{1}, ',', 'CollapseDelimiters', false);
    if numel(c) == 5 && strcmp(c{1}, m) && strcmp(c{4}, ['"' PRIOR '"'])
        committed(end+1, :) = {c{2}, c{3}, str2double(c{5})}; %#ok<AGROW>
    end
end
x0 = cellfun(@str2double, committed(strcmp(committed(:, 2), 'lpdf'), 1))';
b0 = prior_bounds(bt0, 0.05);
at = [b0.lb(i), b0.ub(i)];

base = quantities(recompute(bt0, i, bt0.p1(i), bt0.p2(i)), i, x0, at);
% the base is the committed fixture, bit for bit
nchecked = 0;
for k = 1:size(base, 1)
    j = find(strcmp(committed(:, 1), base{k, 1}) & strcmp(committed(:, 2), base{k, 2}));
    if isempty(j), continue, end   % cdf_lb, cdf_ub: not in fixtures_priors.csv
    assert(numel(j) == 1 && isequaln(committed{j, 3}, base{k, 3}), 'base run: %s %s is %.17g, fixtures_priors.csv has %.17g', ...
           base{k, 1}, base{k, 2}, base{k, 3}, committed{j, 3});
    nchecked = nchecked + 1;
end
fprintf('BASE: %d values equal to fixtures_priors.csv bit for bit\n', nchecked);

stream = RandStream('mt19937ar', 'Seed', SEED);
S = 2 * (rand(stream, 2, NRUNS) > 0.5) - 1;
move = zeros(size(base, 1), 1);
for r = 1:NRUNS
    q = quantities(recompute(bt0, i, perturb(bt0.p1(i), S(1, r)), perturb(bt0.p2(i), S(2, r))), i, x0, at);
    for k = 1:size(base, 1)
        d = abs(q{k, 3} - base{k, 3});
        if isequaln(q{k, 3}, base{k, 3}), d = 0; end   % -Inf at both
        move(k) = max(move(k), d);                      % NaN (not measured) stays
        if isnan(d), move(k) = NaN; end
    end
    fprintf('RUN %d: signs %d %d, p6 %.17g, p7 %.17g\n', r, S(1, r), S(2, r), q{strcmp(q(:, 2), 'p6'), 3}, q{strcmp(q(:, 2), 'p7'), 3});
end

f = fopen(fullfile(outdir, 'fixtures_noise.csv'), 'w');
fprintf(f, '# Measured noise of MATLAB''s results for the prior %s of pb_priors.mod (criterion of ../measured_noise.jl): %d runs, the prior''s mean and standard deviation times (1 + %g s), signs from a new RandStream(''mt19937ar'', ''Seed'', %d): 2 * (rand(2, %d) > 0.5) - 1, rows mean then standard deviation: %s\n', ...
        PRIOR, NRUNS, REL, SEED, NRUNS, mat2str(S));
fprintf(f, '# value: MATLAB''s base value (equal to fixtures_priors.csv); move: max over the runs of |value(perturbed) - value(base)|. cdf_lb, cdf_ub: the distribution function at the base''s bounds for prior_trunc = 0.05.\n');
fprintf(f, '# Written by make_noise.m; do not edit. Dynare %s, MATLAB %s, %s, %s\n# Dynare files: %s\n', dynare_version(), version, computer, ...
        char(datetime('today', 'Format', 'yyyy-MM-dd')), stock_status);
fprintf(f, 'model,point,quantity,name,value,move\n');
for k = 1:size(base, 1)
    fprintf(f, '%s,%s,%s,"%s",%.17g,%.17g\n', m, base{k, 1}, base{k, 2}, PRIOR, base{k, 3}, move(k));
end
fclose(f);
fprintf('TIMING: noise %.1f s\n', toc(t0));

%% local functions
function bt = recompute(bt, i, p1, p2)
% set_prior.m, inverse gamma distribution (type 1)
bt.p1(i) = p1;
bt.p2(i) = p2;
[bt.p6(i), bt.p7(i)] = inverse_gamma_specification(bt.p1(i), bt.p2(i)^2, bt.p3(i), 1, false, bt.name{i});
bt.p5(i) = compute_prior_mode([bt.p6(i), bt.p7(i), bt.p3(i)], 4);
end

function q = quantities(bt, i, x0, at)
% {point, quantity, value} as make_fixtures.m writes them
q = {'', 'p5', bt.p5(i); '', 'p6', bt.p6(i); '', 'p7', bt.p7(i)};
b = {'trunc1e-10', prior_bounds(bt, 1e-10); 'trunc0.05', prior_bounds(bt, 0.05)};
for k = 1:size(b, 1)
    q(end+1, :) = {b{k, 1}, 'lb', b{k, 2}.lb(i)}; %#ok<AGROW>
    q(end+1, :) = {b{k, 1}, 'ub', b{k, 2}.ub(i)}; %#ok<AGROW>
end
for k = 1:numel(x0)
    q(end+1, :) = {sprintf('%.17g', x0(k)), 'lpdf', priordens(x0(k), bt.pshape(i), bt.p6(i), bt.p7(i), bt.p3(i), bt.p4(i))}; %#ok<AGROW>
end
[x, dens] = draw_prior_density(i, bt);
for k = [1 50 100 150 200]
    q(end+1, :) = {sprintf('%d', k), 'curve_x', x(k)}; %#ok<AGROW>
    q(end+1, :) = {sprintf('%d', k), 'curve_f', dens(k)}; %#ok<AGROW>
end
% P(X <= x) of the inverse gamma 1 distribution: 1/(X - p3)^2 is gamma distributed (prior_bounds.m, case 4)
cdf = @(x) 1 - gamcdf(1 / (x - bt.p3(i))^2, bt.p7(i) / 2, 2 / bt.p6(i));
q(end+1, :) = {'trunc0.05', 'cdf_lb', cdf(at(1))};
q(end+1, :) = {'trunc0.05', 'cdf_ub', cdf(at(2))};
end
