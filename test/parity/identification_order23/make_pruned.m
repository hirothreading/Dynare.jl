% MATLAB Dynare 7.2 reference fixtures for the pruned state space of orders 2 and 3 and its derivatives with respect to the parameters (README.md). Run through run_matlab.sh, in a temporary
% folder. For every case of pruned_cases.txt and each of its orders, dynare() solves the model, then identification.get_perturbation_params_derivs (analytic_derivation_mode = 0) and
% pruned_SS.pruned_state_space_system (compute_derivs = 1, useautocorr = 1) are called directly, with the corrections of corrected_order23.m and with the stock files. No expected value is typed in.
%
% Output (OUT_DIR):
%   pruned_<case>_<order>.mat  header, endo_start; the matrices A, B, C, D, c, d, Varinov (sparse), the moments E_y, Var_y, Var_yi, Corr_y, Corr_yi, the derivatives of the moments and of C, D, d, c, and for
%                 the parameters `kept` those of A, B and Varinov (cells of sparse matrices); at order 3 white: the matrices A, C, Varinov of the form with white-noise innovations (corrected_order23.m)
%   pruned_stock.csv  case,order,field,parameter,gap: where the stock files give another derivative (1e-9 of the largest element)
stock = use_stock_dynare72();
outdir = getenv('OUT_DIR');
only = strsplit(getenv('ONLY'), ',');
lines = strsplit(strtrim(fileread('pruned_cases.txt')), newline);
fs = fopen(fullfile(outdir, 'pruned_stock.csv'), 'w');
fx('header', fs, 'Derivatives of the pruned state space that the stock files give otherwise: case,order,field,parameter,gap over the largest element', 'make_pruned.m', [stock ', with the changes of corrected_order23.m']);
stock_results = struct();
% first every case with the stock files, then with the corrected ones
for pass = 1:2
corrected_order23(pass == 2);
for k = 1:numel(lines)
    if startsWith(lines{k}, '#'), continue, end
    f = strtrim(strsplit(lines{k}, '|', 'CollapseDelimiters', false));
    [name, model, defines, orders, obs, sd, corr, par, nlags, kept] = deal(f{:});
    if ~isempty(only{1}) && ~ismember(name, only), continue, end
    kept = str2double(words(kept));
    for order = str2double(words(orders))
        text = '';
        for d = words(defines), text = [text '@#define ' strrep(d{1}, '=', ' = ') newline]; end %#ok<AGROW>
        file = sprintf('pruned_%s_%d', name, order);
        fid = fopen([file '.mod'], 'w');
        fwrite(fid, [text fileread([model '.mod']) newline sprintf('stoch_simul(order=%d, irf=0, noprint, nomoments, nograph);', order) newline ...
                     'verbatim;' newline 'if false' newline 'end;' newline sprintf('identification(order=%d);', order) newline 'verbatim;' newline 'end' newline 'x_ = 1;' newline 'end;' newline]);
        fclose(fid);
        fx('clear');
        clear lyapunov_symm dyn_first_order_solver
        global M_ oo_ options_ %#ok<REDEFGL,TLEV>
        fprintf('\n##### %s, order %d\n', name, order);
        dynare(file, 'noclearall', 'nolog', 'nograph', 'params_derivs_order=1');
        indpmodel = index(par, M_.param_names);
        indpstderr = index(sd, M_.exo_names);
        indpcorr = zeros(0, 2);
        for c = words(corr), indpcorr(end+1, :) = index(strrep(c{1}, ':', ' '), M_.exo_names)'; end %#ok<AGROW>
        if isempty(indpcorr), indpcorr = []; end
        o = options_;
        o.order = order; o.k_order_solver = order == 3; o.pruning = true; o.qz_criterium = 1+1e-6; o.analytic_derivation_mode = 0;
        [dr, info, M_.params] = compute_decision_rules(M_, o, oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);
        assert(info(1) == 0);
        indy = dr.inv_order_var(index(obs, M_.endo_names));
        dr.derivs = identification.get_perturbation_params_derivs(M_, o, [], dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state, indpmodel, indpstderr, indpcorr, false);
        Q = pruned_SS.pruned_state_space_system(M_, o, dr, indy, str2double(nlags), 1, 1);
        if pass == 1, stock_results.(file) = Q; continue, end
        for q = fieldnames(Q)'
            if ~startsWith(q{1}, 'd') || strcmp(q{1}, 'd'), continue, end
            [x, y] = deal(stock_results.(file).(q{1}), Q.(q{1}));
            n = numel(indpmodel) + numel(indpstderr) + size(indpcorr, 1);
            gap = max(abs(reshape(x - y, [], n)), [], 1)./max(abs(y(:)));
            for j = find(gap > 1e-9), fprintf(fs, '%s,%d,%s,%d,%.2g\n', name, order, q{1}, j, gap(j)); end
        end
        for q = {'dA', 'dB', 'dVarinov'}
            x = cell(1, numel(kept));
            for j = 1:numel(kept), x{j} = sparse(Q.(q{1})(:, :, kept(j))); end
            Q.(q{1}) = x;
        end
        for q = {'A', 'B', 'Varinov'}, Q.(q{1}) = sparse(Q.(q{1})); end
        if isfield(Q, 'white')
            for q = {'A', 'C', 'Varinov'}, Q.white.(q{1}) = sparse(Q.white.(q{1})); end
            for q = {'dA', 'dC', 'dVarinov'}
                x = cell(1, numel(kept));
                for j = 1:numel(kept), x{j} = sparse(Q.white.(q{1})(:, :, kept(j))); end
                Q.white.(q{1}) = x;
            end
        end
        Q.kept = kept;
        Q.endo_start = oo_.steady_state;
        Q.header = sprintf('The pruned state space of order %d and its derivatives. Written by make_pruned.m; do not edit. Dynare %s, MATLAB %s, %s, %s. Dynare files: %s, with the changes of corrected_order23.m', ...
                           order, dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')), stock);
        save(fullfile(outdir, [file '.mat']), '-struct', 'Q', '-v7');
    end
end
end
fclose(fs);
fprintf('make_pruned: done\n');

function w = words(s)
w = strsplit(strtrim(s));
w = w(~cellfun(@isempty, w));
end

function i = index(names, list)
w = words(names);
i = zeros(numel(w), 1);
for j = 1:numel(w), i(j) = find(strcmp(w{j}, list)); end
end
