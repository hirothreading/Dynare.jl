% How far MATLAB's own likelihoods move under the perturbation of the measured-noise criterion (../measured_noise.jl), for each case and point of make_fixtures.m, and its
% Hessian at the end of the search `search_simplex` of make_commands.m. Run it through run_matlab.sh, on the machine of the fixtures. No value is typed in here.
%
% Base run, then 4 runs in which every parameter p of the model (M_.params and the estimated parameters) is replaced by p*(1 + 1e-13*s) (1e-13*s for p = 0), s = +-1, the random numbers
% of the filters staying the same. Signs: RandStream('mt19937ar', 'Seed', 20261222), 2*(rand(n, 4) > 0.5) - 1 for the n parameters of the model followed by
% the estimated ones. The base run must reproduce values.csv bit for bit, or at order 3, where MATLAB's rules do not repeat themselves (PORTING_STATUS.md), the
% moves are taken from the committed value. M_.Sigma_e and M_.H are not perturbed but where their elements are estimated.
%
%   noise.csv   case,point,quantity,moves: fval; lik; and search_simplex,1,hessian and laplace: the moves of the Hessian (its elements) and of the Laplace approximation
stock = pf_lib('setup');
outdir = getenv('OUT_DIR');
only = getenv('ONLY');
prefix = ''; if ~isempty(only), prefix = 'only_'; end
committed = read_rows('values.csv');
fn = fopen(fullfile(outdir, [prefix 'noise.csv']), 'w');
fx('header', fn, 'Moves of MATLAB''s likelihoods under parameters times (1 + 1e-13 s), 4 runs, seed 20261222: case,point,quantity,moves.', 'make_noise.m', stock);
cases = pf_lib('cases', 'cases.txt');
for k = 1:size(cases, 1)
    name = cases{k, 1};
    if ~isempty(only) && ~any(strcmp(strsplit(only, ','), name)), continue, end
    A = pf_lib('arguments', cases{k, :});
    X = pf_lib('points', A);
    order3 = A{4}.order == 3;
    for p = 1:size(X, 2)
        key = sprintf('%s,%d', name, p);
        base = committed([key ',fval']); base_lik = committed([key ',lik']);
        [fval, info, lik] = pf_lib('evaluate', A, X(:, p), 1);
        same = isequaln([fval info], base) && isequaln(lik(:)', base_lik);
        fprintf('BASE %s same %d\n', key, same);
        assert(same || order3, 'make_noise: the base run of %s does not reproduce values.csv', key);
        if ~isfinite(base(1)), continue, end
        move = abs(fval - base(1)); move_lik = abs(lik(:)' - base_lik);
        for q = 1:4
            [B, x] = nudge(A, X(:, p), q);
            [f, ~, l] = pf_lib('evaluate', B, x, 1);
            move = max(move, abs(f - base(1)), 'includenan');
            move_lik = max(move_lik, abs(l(:)' - base_lik), 'includenan');
        end
        fprintf('MOVE %s %.3g %.3g\n', key, move, max(move_lik));
        fx('row', fn, [key ',fval'], move);
        fx('row', fn, [key ',lik'], move_lik);
    end
end
if isempty(only)
    % the Hessian and the Laplace approximation at the end of search_simplex, as dynare_estimation_1.m computes them
    c = read_rows('command_values.csv', 2);
    A = pf_lib('arguments', 'search_simplex', 'nkm', '-', 'order=2, filter_algorithm=nlkf');
    x0 = c('search_simplex,mode')';
    H = cell(1, 5); L = zeros(1, 5);
    for q = 0:4
        [B, x] = nudge(A, x0, q);
        H{q+1} = hessian(@non_linear_dsge_likelihood, x, B{4}.gstep, B{2:end});
        hh = reshape(H{q+1}, numel(x), numel(x));
        hsd = sqrt(diag(hh)); invhess = inv(hh./(hsd*hsd'))./(hsd*hsd'); stdh = sqrt(diag(invhess));
        L(q+1) = .5*numel(x)*log(2*pi) + .5*(log(det(invhess./(stdh*stdh')))+2*sum(log(stdh))) - non_linear_dsge_likelihood(x, B{2:end});
    end
    fprintf('BASE hessian same %d, laplace same %d\n', isequal(H{1}(:)', c('search_simplex,hessian')), isequal(L(1), c('search_simplex,laplace')));
    assert(isequal(H{1}(:)', c('search_simplex,hessian')) && isequal(L(1), c('search_simplex,laplace')), 'make_noise: the base Hessian is not that of command_values.csv');
    move = zeros(size(H{1}(:)'));
    for q = 2:5, move = max(move, abs(H{q}(:)' - H{1}(:)')); end
    fx('row', fn, 'search_simplex,1,hessian', move);
    fx('row', fn, 'search_simplex,1,laplace', max(abs(L(2:5) - L(1))));
end
fclose(fn);
fprintf('make_noise: done\n');

function [A, x] = nudge(A, x, q)
if q == 0, return, end
n = numel(A{5}.params);
S = 2*(rand(RandStream('mt19937ar', 'Seed', 20261222), n + numel(x), 4) > 0.5) - 1;
f = @(v, s) v.*(1 + 1e-13*s) + (v == 0).*(1e-13*s);
A{5}.params = f(A{5}.params, S(1:n, q));
x = f(x, S(n+1:end, q));
A{1} = x;
end

function r = read_rows(file, columns)
% the rows of a file by their first columns
if nargin < 2, columns = 3; end
r = containers.Map('KeyType', 'char', 'ValueType', 'any');
for l = splitlines(fileread(file))'
    if isempty(l{1}) || l{1}(1) == '#', continue, end
    f = strsplit(l{1}, ',', 'CollapseDelimiters', false);
    v = str2double(f(columns+1:end)); if isscalar(f(columns+1:end)) && isempty(f{end}), v = []; end
    r(strjoin(f(1:columns), ',')) = v;
end
end
