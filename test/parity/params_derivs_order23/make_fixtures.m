% MATLAB Dynare 7.2 reference fixtures for the derivatives of the decision rule of orders 2 and 3 with respect to the parameters (README.md). Run through
% run_matlab.sh, in a temporary folder. For every case of cases.txt and each of its orders, dynare() solves the model, then
% identification.get_perturbation_params_derivs is called directly in every mode of the case, with the arguments that +identification/get_jacobians.m gives it
% (d2flag = 0), with one correction of the stock file (corrected_derivs.m) and with the stock file. No expected value is typed in.
%
% The preprocessor writes the derivatives of the model with respect to the parameters only for a file with a command that needs them: the .mod file of a case ends with an
% identification command that is not executed (inside `if false`).
%
% Output (OUT_DIR):
%   <case>_<order>.mat  header; point: params, ys, endo_start, exo, Sigma_e, Correlation_matrix and the decision rule; mode_0, mode_m2, mode_m1: the derivatives.
%                 Of the columns that are equal by symmetry only the first is kept: (s1, s2) with s1 <= s2, (s1, s2, s3) with s1 <= s2 <= s3. dg2, dg3: rows (equation, column,
%                 parameter, value), of the columns (i, j) with i <= j (i <= j <= k) those that are not zero. noise_m2, noise_m1: how far the same numbers move, below.
%   gaps.csv      case,order,mode,object,gap: the largest difference between a mode and mode 0 of MATLAB, over the largest element of the array
%   stock.csv     case,order,mode,object,gap: the same between the stock file and the corrected one, where there is one
%   info.csv      case,order,mode,seconds,repeat: the time of the call; the largest difference of the decision rule between two solutions in a row, over the largest element
%                 (the order-3 MEX file of Dynare is multi-threaded)
%
% The noise (the measured-noise criterion of ../measured_noise.jl), for the modes with finite differences: 4 runs, every parameter p of the model replaced by
% p*(1 + 1e-13*s) (1e-13*s for p = 0), s = +-1: 2*(rand(n, 4) > 0.5) - 1 of a new RandStream('mt19937ar', 'Seed', 20261222) for each case, a column per run.
stock = use_stock_dynare72();
outdir = getenv('OUT_DIR');
only = getenv('ONLY');
lines = strsplit(strtrim(fileread('cases.txt')), newline);
fg = fopen(fullfile(outdir, 'gaps.csv'), 'w');
fs = fopen(fullfile(outdir, 'stock.csv'), 'w');
fi = fopen(fullfile(outdir, 'info.csv'), 'w');
fx('header', fg, 'Largest difference between a mode and mode 0 of MATLAB over the largest element: case,order,mode,object,gap.', 'make_fixtures.m', stock);
fx('header', fs, 'Largest difference between the stock file and the corrected one over the largest element: case,order,mode,object,gap.', 'make_fixtures.m', stock);
fx('header', fi, 'Seconds of the call, difference of two solutions in a row: case,order,mode,seconds,repeat.', 'make_fixtures.m', stock);
rules = {{'ghx', 'ghu', 'ghxx', 'ghxu', 'ghuu', 'ghs2'}, {'ghx', 'ghu', 'ghxx', 'ghxu', 'ghuu', 'ghs2', 'ghxxx', 'ghxxu', 'ghxuu', 'ghuuu', 'ghxss', 'ghuss'}};
stock_results = struct();
% first every case with the stock file, then with the corrected one
for pass = 1:2
corrected_derivs(pass == 2);
for k = 1:numel(lines)
    if startsWith(lines{k}, '#'), continue, end
    f = strtrim(strsplit([lines{k} ' '], '|', 'CollapseDelimiters', false));
    [name, model, defines, orders, sd, corr, par, modes, commands] = deal(f{:});
    if ~isempty(only) && ~ismember(name, strsplit(only, ',')), continue, end
    for order = str2double(words(orders))
        text = '';
        for d = words(defines), text = [text '@#define ' strrep(d{1}, '=', ' = ') newline]; end %#ok<AGROW>
        file = sprintf('%s_%d_case', name, order);
        fid = fopen([file '.mod'], 'w');
        fwrite(fid, [text fileread([model '.mod']) newline commands newline sprintf('stoch_simul(order=%d, irf=0, noprint, nomoments, nograph);', order) newline ...
                     'verbatim;' newline 'if false' newline 'end;' newline sprintf('identification(order=%d);', order) newline 'verbatim;' newline 'end' newline 'x_ = 1;' newline 'end;' newline]);
        fclose(fid);
        fx('clear');
        clear lyapunov_symm dyn_first_order_solver   % their persistent variables
        global M_ oo_ options_ %#ok<REDEFGL,TLEV>
        fprintf('\n##### %s, order %d\n', name, order);
        dynare(file, 'noclearall', 'nolog', 'nograph', 'params_derivs_order=1');
        % the parameters: indexes, and the structure that the estimated_params block and dynare_estimation_init would give
        indpmodel = index(par, M_.param_names);
        indpstderr = index(sd, M_.exo_names);
        indpcorr = zeros(0, 2);
        for c = words(corr), indpcorr(end+1, :) = index(strrep(c{1}, ':', ' '), M_.exo_names)'; end %#ok<AGROW>
        ep = struct('var_exo', indpstderr, 'var_endo', [], 'corrx', indpcorr, 'corrn', [], 'param_vals', indpmodel, 'skew_exo', [], ...
                    'nvx', numel(indpstderr), 'nvn', 0, 'ncx', size(indpcorr, 1), 'ncn', 0, 'nsx', 0, 'nendoinit', 0, 'np', numel(indpmodel));
        if isempty(indpcorr), indpcorr = []; ep.corrx = []; end
        ep = check_for_calibrated_covariances(ep, M_, []);
        o = options_;
        o.order = order;
        o.k_order_solver = order == 3;   % as +identification/run.m
        o.qz_criterium = 1+1e-6;
        solve = @(M) compute_decision_rules(M, o, oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);
        derivs = @(M, dr) identification.get_perturbation_params_derivs(M, o, ep, dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state, ...
                                                                        indpmodel, indpstderr, indpcorr, false);
        [dr, info, M_.params] = solve(M_);
        assert(info(1) == 0);
        dr2 = solve(M_);
        repeat = 0;
        for q = rules{order-1}, repeat = max(repeat, max(abs(dr.(q{1})(:) - dr2.(q{1})(:)))/max(abs(dr.(q{1})(:)))); end
        F = struct();
        F.header = sprintf('Derivatives of the decision rule of order %d with respect to the parameters. Written by make_fixtures.m; do not edit. Dynare %s, MATLAB %s, %s, %s. Dynare files: %s, and corrected_derivs.m', ...
                           order, dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')), stock);
        F.point = struct('params', M_.params, 'ys', dr.ys, 'endo_start', oo_.steady_state, 'exo', oo_.exo_steady_state, 'Sigma_e', M_.Sigma_e, 'Correlation_matrix', M_.Correlation_matrix);
        for q = rules{order-1}, F.point.(q{1}) = dr.(q{1})(:, unique_columns(q{1}, M_)); end
        reference = [];
        S = 2*(rand(RandStream('mt19937ar', 'Seed', 20261222), M_.param_nbr, 4) > 0.5) - 1;
        for m = str2double(words(modes))
            o.analytic_derivation_mode = m;
            derivs = @(M, dr) identification.get_perturbation_params_derivs(M, o, ep, dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state, ...
                                                                            indpmodel, indpstderr, indpcorr, false);
            tag = strrep(sprintf('mode_%d', m), '-', 'm');
            t0 = tic;
            D = reduced(derivs(M_, dr), M_, order);
            if pass == 1, stock_results.(file).(tag) = D; continue, end
            fprintf(fi, '%s,%d,%d,%.2f,%.2g\n', name, order, m, toc(t0), repeat);
            compare(fs, sprintf('%s,%d,%d', name, order, m), stock_results.(file).(tag), D, true);
            if m == 0, reference = D; else, compare(fg, sprintf('%s,%d,%d', name, order, m), D, reference, false); end
            for q = {'dg2', 'dg3'}
                if isfield(D, q{1}), X = D.(q{1}); [i, j, v] = find(X); np = numel(indpmodel); nc = size(X, 2)/np; D.(q{1}) = [i, mod(j-1, nc)+1, ceil(j/nc), v]; end
            end
            F.(tag) = D;
            if m >= 0, continue, end
            N = [];
            for run = 1:4
                Mn = M_;
                Mn.params = M_.params.*(1 + 1e-13*S(:, run)) + (M_.params == 0).*(1e-13*S(:, run));
                [drn, ~, Mn.params] = solve(Mn);
                Dn = reduced(derivs(Mn, drn), Mn, order);
                for q = fieldnames(D)'
                    x = Dn.(q{1});
                    y = D.(q{1});
                    if ismember(q{1}, {'dg2', 'dg3'}), x = full(x(sub2ind(size(x), y(:, 1), y(:, 2) + (y(:, 3)-1)*size(x, 2)/numel(indpmodel)))); y = y(:, 4); end
                    if run == 1, N.(q{1}) = single(zeros(size(y))); end
                    N.(q{1}) = max(N.(q{1}), single(abs(x - y)));
                end
            end
            F.(strrep(tag, 'mode', 'noise')) = N;
        end
        if pass == 1, continue, end
        save(fullfile(outdir, sprintf('%s_%d.mat', name, order)), '-struct', 'F', '-v7');
    end
end
end
fclose(fg); fclose(fs); fclose(fi);
fprintf('make_fixtures: done\n');

function D = reduced(D0, M_, order)
% the derivatives that are compared, without the columns that are equal by symmetry
D = struct('dYss', D0.dYss);
names = {'ghx', 'ghu', 'ghxx', 'ghxu', 'ghuu', 'ghs2'};
if order == 3, names = [names {'ghxxx', 'ghxxu', 'ghxuu', 'ghuuu', 'ghxss', 'ghuss'}]; end
for q = names
    x = full(D0.(['d' q{1}]));
    if strcmp(q{1}, 'ghs2'), D.dghs2 = x; continue, end
    [c, all_columns] = unique_columns(q{1}, M_);
    y = x(:, c, :);
    gap = max(abs(reshape(y(:, all_columns, :) - x, [], 1)));
    assert(gap <= 1e-6*max(abs(x(:))), 'make_fixtures: %s is not symmetric: %g', q{1}, gap);
    D.(['d' q{1}]) = y;
end
nc = M_.nspred + M_.endo_nbr + M_.nsfwrd + M_.exo_nbr;
D.dg2 = sorted_columns(D0.dg2, nc, 2);
if order == 3, D.dg3 = sorted_columns(D0.dg3, nc, 3); end
end

function x = sorted_columns(x, nc, order)
% zeros in the columns whose variables are not in ascending order
j = (0:nc^order-1)';
if order == 2, keep = floor(j/nc) <= mod(j, nc); else, keep = floor(j/nc^2) <= mod(floor(j/nc), nc) & mod(floor(j/nc), nc) <= mod(j, nc); end
[i, c, v] = find(x);
in = keep(mod(c-1, nc^order)+1);
x = sparse(i(in), c(in), v(in), size(x, 1), size(x, 2));
end

function [c, back] = unique_columns(q, M_)
% the first of the columns of dr.<q> that are equal by symmetry, and the number among them of each column
s = M_.nspred; u = M_.exo_nbr;
kinds = regexprep(q, '^gh|s2$|ss$', '');
n = ones(1, 3);
n(1:numel(kinds)) = s*(kinds == 'x') + u*(kinds == 'u');
[i3, i2, i1] = ndgrid(1:n(3), 1:n(2), 1:n(1));
i = [i1(:) i2(:) i3(:)];
% the indices of the same kind in ascending order: first the states, then the shocks
offset = [kinds == 'u', false(1, 3-numel(kinds))]*1e6;
offset(numel(kinds)+1:3) = 2e6;
[~, first, back] = unique(sort(i + offset, 2), 'rows', 'stable');
c = first';
back = back';
end

function compare(fid, prefix, A, B, only_differences)
for q = fieldnames(B)'
    a = full(A.(q{1})(:)); b = full(B.(q{1})(:));
    gap = max([0; abs(a - b)])/max([realmin; abs(b)]);
    if ~only_differences || gap > 0, fprintf(fid, '%s,%s,%.3g\n', prefix, q{1}, gap); end
end
end

function w = words(s)
w = strsplit(strtrim(s));
w = w(~cellfun(@isempty, w));
end

function i = index(names, list)
w = words(names);
i = zeros(numel(w), 1);
for j = 1:numel(w), i(j) = find(strcmp(w{j}, list)); end
end
