% MATLAB Dynare 7.2 reference fixtures for the option analytic_derivation at fixed parameter values (README.md). Run through run_matlab.sh, in a
% temporary folder, on the stock Dynare 7.2 files. For every case of cases.txt, dynare() runs the model with an estimation command without a mode
% search (which prepares the options and structures), then dsge_likelihood is called directly, without and with analytic_derivation and
% with every analytic_Hessian of the case. No expected value is typed in.
%
% Points (MATLAB's order of the estimated parameters): 1, the initial values; the others, x0 + 0.3*u.*(p1 - x0) with the prior means p1, or x0 +
% 0.1*u.*x0 where they are equal; u = rand(n, 1) of a new RandStream('mt19937ar', 'Seed', 20261228 + point).
%
% Output (OUT_DIR): fixtures.csv, ragged rows without header (%.17g):
%   case,names,...                     (;-separated) the names of the estimated parameters
%   case,mode_after_init,m             analytic_derivation_mode after dynare_estimation_init.m
%   case,x,point,values
%   case,fval,point,values             without the option; with it for each mode of the case and each Hessian ('' first)
%   case,gradient,point,mode,values
%   case,<Hessian>,point,mode,values   the lower triangle, row by row
stock = use_stock_dynare72();
outdir = getenv('OUT_DIR');
only = getenv('ONLY');
lines = strsplit(strtrim(fileread('cases.txt')), newline);
fv = fopen(fullfile(outdir, 'fixtures.csv'), 'w');
fx('header', fv, 'dsge_likelihood with analytic_derivation at fixed points, ragged rows without header.', 'make_fixtures.m', stock);
for k = 1:numel(lines)
    if startsWith(lines{k}, '#'), continue, end
    f = strtrim(strsplit(strtrim(lines{k}), '|', 'CollapseDelimiters', false));
    [name, model, defines, data, settings, modes, hessians, npoints] = deal(f{:});
    if ~isempty(only) && ~ismember(name, strsplit(only, ',')), continue, end
    text = '';
    for d = words(defines), text = [text '@#define ' strrep(d{1}, '=', ' = ') newline]; end %#ok<AGROW>
    settings = words(settings);
    first = '';
    for s = settings, first = [first ', ' s{1}]; end %#ok<AGROW>
    first = regexprep(first, ', riccati_tol=[^,]*', '');
    fid = fopen([name '_case.mod'], 'w');
    fwrite(fid, [text fileread([model '.mod']) newline 'estimation(order=1, datafile=''' data ''', mode_compute=0, mh_replic=0, plot_priors=0, nograph, ' ...
                 'analytic_derivation' first ');' newline]);
    fclose(fid);
    fx('clear');
    clear lyapunov_symm dyn_first_order_solver
    global M_ oo_ options_ estim_params_ bayestopt_ %#ok<REDEFGL,TLEV>
    fprintf('\n##### case %s\n', name);
    dynare([name '_case'], 'noclearall', 'nolog', 'nograph');
    [dataset_, dataset_info] = makedataset(options_);
    o = select_qz_criterium_value(options_);
    for s = settings
        if startsWith(s{1}, 'riccati_tol'), eval(['o.' s{1} ';']); end
    end
    bounds = prior_bounds(bayestopt_, o.prior_trunc);
    [x0, ~, ~, lb, ub] = set_prior(estim_params_, M_, o);
    bounds.lb = max(bounds.lb, lb);
    bounds.ub = min(bounds.ub, ub);
    p1 = bayestopt_.p1(:);
    x0 = x0(:);
    x0(isnan(x0)) = p1(isnan(x0));
    fprintf(fv, '%s,names,%s\n', name, strrep(strjoin(cellstr(bayestopt_.name), ';'), ',', ''));
    fprintf(fv, '%s,mode_after_init,%d\n', name, o.analytic_derivation_mode);
    for point = 1:str2double(npoints)
        x = x0;
        if point > 1
            u = rand(RandStream('mt19937ar', 'Seed', 20261228 + point), numel(x0), 1);
            x = x0 + 0.3*u.*(p1 - x0) + (p1 == x0).*(0.1*u.*x0);
        end
        arguments_ = {x, dataset_, dataset_info, o, M_, estim_params_, bayestopt_, bounds, oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state};
        fx('row', fv, sprintf('%s,x,%d', name, point), x);
        arguments_{4}.analytic_derivation = false;
        [f0, info] = dsge_likelihood(arguments_{:});
        assert(info(1) == 0, 'the likelihood fails');
        values = f0;
        for m = str2double(words(modes))
            for h = [{''} words(hessians)]
                arguments_{4}.analytic_derivation = true;
                arguments_{4}.analytic_derivation_mode = m;
                arguments_{4}.analytic_Hessian = h{1};
                t0 = tic;
                [fa, info, ~, g, H] = dsge_likelihood(arguments_{:});
                assert(info(1) == 0 && numel(g) == numel(x));
                fprintf('##### %s point %d mode %d %s: %.2f s\n', name, point, m, h{1}, toc(t0));
                values(end+1) = fa; %#ok<SAGROW>
                if isempty(h{1})
                    fx('row', fv, sprintf('%s,gradient,%d,%d', name, point, m), g);
                    g0 = g;
                else
                    assert(max(abs(g(:) - g0(:))./max(1, abs(g0(:)))) < 1e-10);
                    if any(any(abs(H - H') > 1e-8*max(1, max(abs(H(:)))))), fprintf('##### %s point %d mode %d %s: not symmetric, %.2g\n', name, point, m, h{1}, max(max(abs(H - H')))); end
                    L = tril(true(size(H)))';
                    Ht = H';
                    fx('row', fv, sprintf('%s,%s,%d,%d', name, h{1}, point, m), Ht(L));
                end
            end
        end
        fx('row', fv, sprintf('%s,fval,%d', name, point), values);
    end
end
fclose(fv);
fprintf('make_fixtures: done\n');

function w = words(s)
w = strsplit(strtrim(s));
w = w(~cellfun(@isempty, w));
end
