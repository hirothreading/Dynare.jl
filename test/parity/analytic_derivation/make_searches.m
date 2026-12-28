% MATLAB Dynare 7.2 reference fixtures for the mode searches with analytic_derivation (README.md): the estimation commands of searches.txt, run by
% dynare() on the stock Dynare 7.2 files, through run_matlab.sh. No expected value is typed in.
%
% Every evaluation of the objective by csminwel1.m and newrat.m goes through penalty_objective_function.m: a copy of it with one added line, in the
% temporary folder, records them. Output (OUT_DIR):
%   trace_<search>.csv   eval,x...,fval,info1,info4: the evaluations in order (%.17g)
%   derivs_<search>.csv  eval,gradient...,Hessian...: the outputs DLIK and Hess (its lower triangle, row by row; none with csminwel) of the evaluations
%                        that csminwel1.m and newrat.m make themselves, not their line searches
%   searches.csv         search,quantity,values: lb, ub (the bounds), fval, x (the mode), hh (the Hessian after the search, lower triangle),
%                        std (posterior standard deviations), laplace, iterations, fcount, exitflag
stock = use_stock_dynare72();
global AD_TRACE AD_DERIVS
outdir = getenv('OUT_DIR');
only = getenv('ONLY');
src = fileread(fullfile(fileparts(which('dynare')), 'optimization', 'penalty_objective_function.m'));
anchor = sprintf('if info(1)\n    fval = base_penalty + info(4);\nend');
assert(numel(strfind(src, anchor)) == 1, 'trace anchor not found');
probe = ['global AD_TRACE AD_DERIVS; info4_ = 0; if numel(info) >= 4, info4_ = info(4); end; AD_TRACE(end+1, :) = [x(:)'' fval info(1) info4_]; ' ...
         's_ = dbstack; if ismember(s_(2).name, {''csminwel1'', ''newrat''}), AD_DERIVS{end+1} = {size(AD_TRACE, 1), arg1, arg2}; end' newline];
fid = fopen('penalty_objective_function.m', 'w');
fwrite(fid, strrep(src, anchor, [anchor newline probe]));
fclose(fid);
clear functions
rehash
assert(startsWith(which('penalty_objective_function'), pwd), 'the copy is not used');
lines = strsplit(strtrim(fileread('searches.txt')), newline);
fs = fopen(fullfile(outdir, 'searches.csv'), 'w');
fx('header', fs, 'The mode searches of searches.txt: search,quantity,values.', 'make_searches.m', stock);
for k = 1:numel(lines)
    if startsWith(lines{k}, '#'), continue, end
    f = strtrim(strsplit(strtrim(lines{k}), '|', 'CollapseDelimiters', false));
    [name, model, defines, command] = deal(f{:});
    if ~isempty(only) && ~ismember(name, strsplit(only, ',')), continue, end
    text = '';
    for d = strsplit(defines), if ~isempty(d{1}), text = [text '@#define ' strrep(d{1}, '=', ' = ') newline]; end, end %#ok<AGROW>
    fid = fopen([name '.mod'], 'w');
    fwrite(fid, [text '@#define COMMAND = "analytic_derivation, ' command '"' newline fileread([model '.mod'])]);
    fclose(fid);
    fx('clear');
    clear lyapunov_symm dyn_first_order_solver
    global M_ oo_ options_ estim_params_ bayestopt_ %#ok<REDEFGL,TLEV>
    AD_TRACE = [];
    AD_DERIVS = {};
    fprintf('\n##### search %s\n', name);
    t0 = tic;
    dynare(name, 'noclearall', 'nolog', 'nograph');
    fprintf('##### %s: %.1f s, %d evaluations\n', name, toc(t0), size(AD_TRACE, 1));
    mode = load(fullfile(name, 'Output', [name '_mode.mat']));
    bounds = prior_bounds(bayestopt_, options_.prior_trunc);
    [~, ~, ~, lb, ub] = set_prior(estim_params_, M_, options_);
    lower = @(H) lower_triangle(H);
    info = oo_.posterior.optimization.optimization_info;
    fx('row', fs, [name ',lb'], max(bounds.lb, lb));
    fx('row', fs, [name ',ub'], min(bounds.ub, ub));
    fx('row', fs, [name ',fval'], mode.fval);
    fx('row', fs, [name ',x'], mode.xparam1);
    fx('row', fs, [name ',hh'], lower(mode.hh));
    fx('row', fs, [name ',std'], sqrt(diag(oo_.posterior.optimization.Variance)));
    fx('row', fs, [name ',laplace'], oo_.MarginalDensity.LaplaceApproximation);
    fx('row', fs, [name ',iterations'], info.iterations);
    fx('row', fs, [name ',fcount'], info.funcCount);
    fx('row', fs, [name ',exitflag'], info.exitflag);
    ft = fopen(fullfile(outdir, ['trace_' name '.csv']), 'w');
    fx('header', ft, ['Evaluations of the search ' name ': eval,x...,fval,info1,info4.'], 'make_searches.m', stock);
    for e = 1:size(AD_TRACE, 1), fx('row', ft, sprintf('%d', e), AD_TRACE(e, :)); end
    fclose(ft);
    fd = fopen(fullfile(outdir, ['derivs_' name '.csv']), 'w');
    fx('header', fd, ['Derivatives in the search ' name ': eval,gradient...,Hessian...'], 'make_searches.m', stock);
    for e = 1:numel(AD_DERIVS), fx('row', fd, sprintf('%d', AD_DERIVS{e}{1}), [reshape(AD_DERIVS{e}{2}, 1, []) lower(AD_DERIVS{e}{3})]); end
    fclose(fd);
end
fclose(fs);
fprintf('make_searches: done\n');

function v = lower_triangle(H)
Ht = H';
v = Ht(tril(true(size(H)))');
v = v(:)';
end
