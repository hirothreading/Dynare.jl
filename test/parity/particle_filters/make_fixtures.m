% Fixtures of the parity test of the nonlinear filters (see README.md): the likelihood at order 2 and 3 at two points for each case of cases.txt, with MATLAB Dynare
% 7.2's filters. Run it through run_matlab.sh. No expected value is typed in here. ONLY=case1,case2: some cases, written to only_*.
%
% The filters are Dynare's own; rand and randn are replaced while they run by functions that round MATLAB's numbers to six decimals and record them (recorder/).
%
%   values.csv    case,point,quantity,values: fval and info(1), info(4) (minus the log posterior, non_linear_dsge_likelihood.m), lik (the log density of each period, the
%                 filter's second output), mean and variance of the initial states, simulation and filter (the row of draws.mat with the
%                 random numbers of the simulation of nonlinear_filter_initialization = 2 and of the filter)
%   points.csv    case,point,values: the estimated parameters, in MATLAB's order
%   draws.mat     d<k>: the recorded numbers times 1e6 (int32), each sequence once
%   kernels.mat   the MEX files local_state_space_iteration_2 and _3 (through iterate_law_of_motion.m and measurement_equations.m) at five states and shocks, and
%                 one resampling with each method (resample.m)
%   smooth.csv    case,seed,value: minus the log posterior at the initial values with resampling_method = smooth and 200 seeds of the filter
%   messages.txt  case,point,message: MATLAB's error in the cases that stop
stock = pf_lib('setup');
fprintf('Dynare files: %s\n', stock);
outdir = getenv('OUT_DIR');
only = getenv('ONLY');
prefix = ''; if ~isempty(only), prefix = 'only_'; end
fv = fopen(fullfile(outdir, [prefix 'values.csv']), 'w');
fx('header', fv, 'The likelihood with the nonlinear filters: case,point,quantity,values.', 'make_fixtures.m', stock);
fp = fopen(fullfile(outdir, [prefix 'points.csv']), 'w');
fx('header', fp, 'The points of values.csv (parameters in MATLAB''s order): case,point,values.', 'make_fixtures.m', stock);
fm = fopen(fullfile(outdir, [prefix 'messages.txt']), 'w');
fx('header', fm, 'MATLAB''s errors in the filters: case,point,message.', 'make_fixtures.m', stock);
D = {};
kernels = struct();
cases = pf_lib('cases', 'cases.txt');
for k = 1:size(cases, 1)
    name = cases{k, 1};
    if ~isempty(only) && ~any(strcmp(strsplit(only, ','), name)), continue, end
    A = pf_lib('arguments', cases{k, :});
    X = pf_lib('points', A);
    for p = 1:size(X, 2)
        t0 = tic;
        [fval, info, lik, draws, simulated, rf, message] = pf_lib('evaluate', A, X(:, p), 1);
        key = sprintf('%s,%d', name, p);
        fprintf('VALUE %s %.10g info %d %g (%.2f s) %s\n', key, fval, info, toc(t0), message);
        fx('row', fp, key, X(:, p));
        fx('row', fv, [key ',fval'], [fval info]);
        fx('row', fv, [key ',lik'], lik);
        fx('row', fv, [key ',mean'], rf.StateVectorMean);
        fx('row', fv, [key ',variance'], rf.StateVectorVariance);
        [D, i] = store(D, draws(1:simulated));
        fx('row', fv, [key ',simulation'], i);
        [D, i] = store(D, draws(simulated+1:end));
        fx('row', fv, [key ',filter'], i);
        if ~isempty(message), fprintf(fm, '%s,%s\n', key, message); end
        if p == 1 && any(strcmp(name, {'nlkf', 'nlkf_order3', 'sw_sis'})), kernels.(name) = kernel(rf, A); end
    end
end
kernels.resampling = resampling_kernel();
if isempty(only), smooth_likelihoods(outdir, stock); end
s = struct();
for i = 1:numel(D), s.(sprintf('d%d', i)) = D{i}; end
s.made_by = sprintf('make_fixtures.m, Dynare %s, MATLAB %s, %s', dynare_version(), version, computer);
save(fullfile(outdir, [prefix 'draws.mat']), '-struct', 's', '-v7');
kernels.made_by = s.made_by;
save(fullfile(outdir, [prefix 'kernels.mat']), '-struct', 'kernels', '-v7');
fclose('all');
fprintf('make_fixtures: done\n');

function [D, i] = store(D, x)
if isempty(x), i = 0; return, end
v = int32(round(1e6*x(:)));
for i = 1:numel(D), if isequal(D{i}, v), return, end, end
D{end+1} = v; i = numel(D);
end

function r = kernel(rf, A)
% five states around the steady state (two standard deviations of the initial distribution at most) and five shocks; the pruned iteration from other states
s = RandStream('mt19937ar', 'Seed', 1);
n = numel(rf.mf0);
sd = sqrt(diag(rf.StateVectorVariance));
r.S = rf.StateVectorMean + sd.*(4*rand(s, n, 5) - 2);
r.E = chol(rf.Q)'*(4*rand(s, size(rf.Q, 1), 5) - 2);
order = A{4}.order;
c = 1; if order == 3, c = 3; end
r.S_ = repmat(rf.state_variables_steady_state, c, 5) + repmat(sd, c, 1).*(4*rand(s, c*n, 5) - 2);
r.Y = iterate_law_of_motion(r.S, r.E, rf, A{5}, A{4}, false, false);
[r.Yp, r.Yp_] = iterate_law_of_motion(r.S, r.E, rf, A{5}, A{4}, false, true, r.S_);
r.measure = measurement_equations(r.S, rf, A{4}, A{5});
r.mf0 = rf.mf0(:); r.mf1 = rf.mf1(:);
end

function smooth_likelihoods(outdir, stock)
% With resampling_method = smooth MATLAB's result depends on the signs and the order of eigenvectors, which rounding decides (README.md): a sample over the seeds of the
% filter, for a statistical comparison. Numbers of MATLAB's own rand and randn; the function that sets the seed is replaced.
fid = fopen('set_dynare_seed_local_options.m', 'w');
fprintf(fid, 'function s = set_dynare_seed_local_options(varargin)\nglobal PF\ns = [];\nRandStream.setGlobalStream(RandStream(''mt19937ar'', ''Seed'', PF.seed));\nend\n');
fclose(fid);
clear functions; rehash
global PF
f = fopen(fullfile(outdir, 'smooth.csv'), 'w');
fx('header', f, 'Minus the log posterior with resampling_method = smooth: case,seed,value.', 'make_fixtures.m', stock);
cases = pf_lib('cases', 'smooth_cases.txt');
for k = 1:size(cases, 1)
    PF.seed = 0;
    A = pf_lib('arguments', cases{k, :});
    v = zeros(200, 1);
    for seed = 1:200
        PF.seed = seed;
        v(seed) = nonlinear_stock(A{:});
        fx('row', f, sprintf('%s,%d', cases{k, 1}, seed), v(seed));
    end
    fprintf('SMOOTH %s mean %.6g sd %.3g\n', cases{k, 1}, mean(v), std(v));
end
fclose(f);
end

function r = resampling_kernel()
% resample.m on 50 particles of four variables; the numbers of rand are recorded as in the filters
global PF
s = RandStream('mt19937ar', 'Seed', 2);
r.particles = randn(s, 50, 4)*[1 0.3 0.2 0; 0 0.8 0.1 0.5; 0 0 0.5 0.2; 0 0 0 0.3] + [1 0.5 0 -1];
w = rand(s, 50, 1).^3;
r.weights = w/sum(w);
RandStream.setGlobalStream(RandStream('mt19937ar', 'Seed', 3));
for m = {'kitagawa', 'stratified', 'smooth'}
    o = struct('kitagawa', false, 'stratified', false, 'smooth', false);
    o.(m{1}) = true;
    PF.draws = zeros(0, 1);
    PF.active = true;
    x = resample(r.particles, r.weights, struct('resampling', struct('method', o)));
    PF.active = false;
    r.(m{1}) = x;
    r.([m{1} '_draws']) = PF.draws;
end
% the smooth method depends on the signs and the order of eigenvectors: this point is one where MATLAB's result does not move with the rounding of the particles
for q = 1:4
    d = PF.draws; RandStream.setGlobalStream(RandStream('mt19937ar', 'Seed', 4));
    x = smooth_with(r.particles.*(1 + 1e-13*(2*(rand(s, 50, 4) > 0.5) - 1)), r.weights, d);
    fprintf('SMOOTH move %.3g\n', max(abs(x(:) - r.smooth(:))));
    assert(max(abs(x(:) - r.smooth(:))) < 1e-10, 'the smooth resampling moves with the rounding');
end
end

function x = smooth_with(particles, weights, draws)
% multivariate_smooth_resampling.m with the given numbers: its generator started so that the recorded rand gives them again
global PF
RandStream.setGlobalStream(RandStream('mt19937ar', 'Seed', 3));
rand(1 + numel(weights), 1);   % the numbers of the two methods before
PF.draws = zeros(0, 1);
PF.active = true;
x = multivariate_smooth_resampling(particles, weights);
PF.active = false;
assert(isequal(PF.draws, draws), 'other random numbers');
end
