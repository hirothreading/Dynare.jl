% MATLAB Dynare 7.2 reference fixtures for the third and fourth prior parameters (p3, p4) of estimated_params
% (README.md). Run it through run_matlab.sh. Uses MATLAB Dynare 7.2 routines only; no expected value is typed in here.
%
% priors: pb_priors.mod (every prior shape, default and non-default p3 and p4), after dynare and
%   dynare_estimation_init as the estimation command calls it: bayestopt_.pshape, p1 to p7, prior_bounds with
%   prior_trunc 0, 1e-10 and 0.05, the bounds of the estimation, the starting value; the log density (priordens) at p5, at 9
%   points between max(p3, p1-4*p2) and min(p4, p1+4*p2), at p3, p4 (where finite) and 0.1 outside them; the curve
%   that plot_priors draws (draw_prior_density) at points 1, 50, 100, 150, 200; and the empirical distribution
%   function of 1e5 draws of prior_draw at the 18 quantiles 5%, 10%, ... (prior_bounds with prior_trunc = 0.05, ...).
% errors: each case of cases_errors.txt with an estimation command (mode_compute = 0): whether it stops, the
%   message, and the warnings.
% models: pb_sw2007.mod and pb_nkm.mod: the priors, and at three points the log prior and the log posterior
%   (dsge_likelihood; for pb_sw2007 with riccati_tol = -1).
% mode: newrat (mode_compute = 5, called as dynare_minimize_objective.m does) on pb_sw2007 from its initial values;
%   its end point, newrat restarted there, and hessian.m, the posterior variance and the Laplace approximation there
%   (as ../newrat_sw2007).
%
% Output (OUT_DIR): fixtures_priors.csv and fixtures_models.csv (model,point,quantity,name,value),
% fixtures_errors.csv (case,quantity,text), fixtures_mode.csv (run,quantity,index,value). %.17g.
% Runs stock Dynare 7.2 (../_common/use_stock_dynare72.m).
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
addpath(pwd);
outdir = getenv('OUT_DIR');
assert(~isempty(outdir), 'OUT_DIR is not set');
part = getenv('PART');   % priors, errors, models, mode or empty (all)
global M_ options_ oo_ estim_params_ bayestopt_
header = sprintf('# Dynare %s, MATLAB %s, %s, %s\n# Dynare files: %s\n', dynare_version(), version, computer, ...
                 char(datetime('today', 'Format', 'yyyy-MM-dd')), stock_status);
t0 = tic;

%% priors
if isempty(part) || strcmp(part, 'priors')
    f = fopen(fullfile(outdir, 'fixtures_priors.csv'), 'w');
    fprintf(f, '# Prior hyperparameters, bounds, densities and draws (test/parity/prior_bounds/README.md): written by make_fixtures.m\n%s', header);
    fprintf(f, 'model,point,quantity,name,value\n');
    m = 'pb_priors';
    dynare(m, 'noclearall', 'nograph');
    [~, ~, xparam1, ~, ~, ~, ~, bt0, bounds] = estimation_init('cc_data.csv', NaN);
    write_priors(f, m, bt0, bounds, xparam1);
    names = bt0.name(:);
    np = numel(names);
    for i = 1:np
        lo = max(bt0.p3(i), bt0.p1(i) - 4 * min(bt0.p2(i), 1));
        hi = min(bt0.p4(i), bt0.p1(i) + 4 * min(bt0.p2(i), 1));
        x = [bt0.p5(i), linspace(lo, hi, 9), bt0.p3(i), bt0.p4(i), bt0.p3(i) - 0.1, bt0.p4(i) + 0.1];
        x = unique(x(isfinite(x)));
        for k = 1:numel(x)
            d = priordens(x(k), bt0.pshape(i), bt0.p6(i), bt0.p7(i), bt0.p3(i), bt0.p4(i));
            fprintf(f, '%s,%.17g,lpdf,"%s",%.17g\n', m, x(k), names{i}, d);
        end
        [x, dens] = draw_prior_density(i, bt0);
        for k = [1 50 100 150 200]
            fprintf(f, '%s,%d,curve_x,"%s",%.17g\n', m, k, names{i}, x(k));
            fprintf(f, '%s,%d,curve_f,"%s",%.17g\n', m, k, names{i}, dens(k));
        end
    end
    rng(20261224);
    n = 100000;
    X = NaN(np, n);
    prior_draw(bt0, 0, false);
    for k = 1:n, X(:, k) = prior_draw(); end
    for p = 0.05:0.05:0.45
        b = prior_bounds(bt0, p);
        for i = 1:np
            fprintf(f, '%s,%.17g,draws,"%s",%.17g\n', m, b.lb(i), names{i}, mean(X(i, :) <= b.lb(i)));
            fprintf(f, '%s,%.17g,draws,"%s",%.17g\n', m, b.ub(i), names{i}, mean(X(i, :) <= b.ub(i)));
        end
    end
    fclose(f);
    fprintf('TIMING: priors %.1f s\n', toc(t0));
end

%% errors
if isempty(part) || strcmp(part, 'errors')
    f = fopen(fullfile(outdir, 'fixtures_errors.csv'), 'w');
    fprintf(f, '# Inputs that MATLAB rejects (test/parity/prior_bounds/README.md): written by make_fixtures.m\n%s', header);
    fprintf(f, 'case,quantity,text\n');
    cases = read_cases('cases_errors.txt');
    for ic = 1:size(cases, 1)
        name = ['e_' cases{ic, 1}];
        write_mod(name, [{'@#include "pb_model.inc"', 'estimated_params;'}, cases{ic, 2}, {'end;', ...
            'estimation(datafile=''cc_data.csv'', mode_compute=0, mh_replic=0, nograph, plot_priors=0);'}]);
        clear_globals();
        global M_ options_ oo_ estim_params_ bayestopt_ %#ok<REDEFGL>
        [status, msg, out] = run_dynare(name);
        fprintf(f, '%s,status,"%s"\n', cases{ic, 1}, status);
        fprintf(f, '%s,message,"%s"\n', cases{ic, 1}, clean(msg));
        out = regexprep(out, '\x08', '');
        w = regexp(out, '\[Warning: (.*?)\]\s*?\n', 'tokens');
        for iw = 1:numel(w)
            fprintf(f, '%s,warning,"%s"\n', cases{ic, 1}, clean(w{iw}{1}));
        end
        fprintf('CASE %s: %s %s\n', cases{ic, 1}, status, clean(msg));
    end
    fclose(f);
    fprintf('TIMING: errors %.1f s\n', toc(t0));
end

%% models
if isempty(part) || strcmp(part, 'models')
    f = fopen(fullfile(outdir, 'fixtures_models.csv'), 'w');
    fprintf(f, '# Log prior and log posterior with generalized priors (test/parity/prior_bounds/README.md): written by make_fixtures.m\n%s', header);
    fprintf(f, 'model,point,quantity,name,value\n');
    models = {'pb_sw2007', 'usmodel_data.csv', NaN; 'pb_nkm', 'nkm_data.csv', 120};
    for im = 1:size(models, 1)
        m = models{im, 1};
        clear_globals();
        global M_ options_ oo_ estim_params_ bayestopt_ %#ok<REDEFGL>
        dynare(m, 'noclearall', 'nograph');
        [dataset_, dataset_info, xparam1, M0, options0, oo0, ep0, bt0, bounds] = estimation_init(models{im, 2}, models{im, 3});
        options0.riccati_tol = -1;
        write_priors(f, m, bt0, bounds, xparam1);
        np = numel(xparam1);
        names = bt0.name(:);
        points = {'initial', xparam1(:); 'moved', xparam1(:) + 0.1 * min(bt0.p2(:), 0.2) .* sin((1:np)'); 'moved2', xparam1(:) + 0.05 * min(bt0.p2(:), 0.2) .* cos((1:np)')};
        for ip = 1:size(points, 1)
            x = points{ip, 2};
            for i = 1:np
                fprintf(f, '%s,%s,param,"%s",%.17g\n', m, points{ip, 1}, names{i}, x(i));
                fprintf(f, '%s,%s,lpdf,"%s",%.17g\n', m, points{ip, 1}, names{i}, ...
                        priordens(x(i), bt0.pshape(i), bt0.p6(i), bt0.p7(i), bt0.p3(i), bt0.p4(i)));
            end
            lprior = priordens(x, bt0.pshape, bt0.p6, bt0.p7, bt0.p3, bt0.p4);
            [fval, info] = dsge_likelihood(x, dataset_, dataset_info, options0, M0, ep0, bt0, bounds, oo0.dr, ...
                                           oo0.steady_state, oo0.exo_steady_state, oo0.exo_det_steady_state);
            fprintf(f, '%s,%s,info,"",%.17g\n', m, points{ip, 1}, info(1));
            fprintf(f, '%s,%s,logprior,"",%.17g\n', m, points{ip, 1}, lprior);
            fprintf(f, '%s,%s,logpost,"",%.17g\n', m, points{ip, 1}, -fval);
            fprintf('POINT %s %s: info %d, log prior %.17g, log posterior %.17g\n', m, points{ip, 1}, info(1), lprior, -fval);
        end
    end
    fclose(f);
    fprintf('TIMING: models %.1f s\n', toc(t0));
end

%% mode
if isempty(part) || strcmp(part, 'mode')
    clear_globals();
    global M_ options_ oo_ estim_params_ bayestopt_ %#ok<REDEFGL>
    dynare('pb_sw2007', 'noclearall', 'nograph');
    [dataset_, dataset_info, x0, M0, options0, oo0, ep0, bt0, bounds] = estimation_init('usmodel_data.csv', NaN);
    options0.riccati_tol = -1;
    args = {dataset_, dataset_info, options0, M0, ep0, bt0, bounds, oo0.dr, oo0.steady_state, oo0.exo_steady_state, oo0.exo_det_steady_state};
    [xa, fa, ita, fca, efa] = run_newrat(x0, bounds, options0, bt0, args);
    fprintf('TIMING: full search %.1f s, fval %.10g\n', toc(t0), fa);
    [xc, fc, itc, fcc, efc] = run_newrat(xa, bounds, options0, bt0, args);
    fval = dsge_likelihood(xa, args{:});
    hh = reshape(hessian(@dsge_likelihood, xa, options0.gstep, args{:}), numel(xa), numel(xa));
    % dynare_estimation_1.m after the mode search
    hsd = sqrt(diag(hh));
    invhess = inv(hh ./ (hsd * hsd')) ./ (hsd * hsd');
    stdh = sqrt(diag(invhess));
    laplace = NaN;
    if ispd(invhess)
        laplace = .5 * numel(xa) * log(2*pi) + .5 * (log(det(invhess ./ (stdh * stdh'))) + 2 * sum(log(stdh))) - fval;
    end
    f = fopen(fullfile(outdir, 'fixtures_mode.csv'), 'w');
    fprintf(f, '# newrat on pb_sw2007.mod (test/parity/prior_bounds/README.md): written by make_fixtures.m\n%s', header);
    fprintf(f, 'run,quantity,index,value\n');
    rows = {'full', 'x', xa; 'full', 'fval', fa; 'full', 'iterations', ita; 'full', 'fcount', fca; 'full', 'exitflag', efa; ...
            'restart', 'x', xc; 'restart', 'fval', fc; 'restart', 'iterations', itc; 'restart', 'fcount', fcc; 'restart', 'exitflag', efc; ...
            'hessian', 'fval', fval; 'hessian', 'hh', hh(:); 'hessian', 'std', stdh; 'hessian', 'laplace', laplace};
    for r = 1:size(rows, 1)
        for k = 1:numel(rows{r, 3}), fprintf(f, '%s,%s,%d,%.17g\n', rows{r, 1}, rows{r, 2}, k, rows{r, 3}(k)); end
    end
    fclose(f);
    fprintf('TIMING: mode %.1f s\n', toc(t0));
end

%% local functions
function write_priors(f, m, bt0, bounds, xparam1)
b = {'prior', prior_bounds(bt0, 0); 'trunc1e-10', prior_bounds(bt0, 1e-10); 'trunc0.05', prior_bounds(bt0, 0.05); 'estimation', bounds};
for i = 1:numel(bt0.name)
    for q = {'pshape', 'p1', 'p2', 'p3', 'p4', 'p5', 'p6', 'p7'}
        fprintf(f, '%s,,%s,"%s",%.17g\n', m, q{1}, bt0.name{i}, bt0.(q{1})(i));
    end
    for k = 1:size(b, 1)
        fprintf(f, '%s,%s,lb,"%s",%.17g\n', m, b{k, 1}, bt0.name{i}, b{k, 2}.lb(i));
        fprintf(f, '%s,%s,ub,"%s",%.17g\n', m, b{k, 1}, bt0.name{i}, b{k, 2}.ub(i));
    end
    fprintf(f, '%s,,start,"%s",%.17g\n', m, bt0.name{i}, xparam1(i));
end
end

function [x, fval, it, fcount, exitflag] = run_newrat(x0, bounds, options_, bayestopt_, args)
% as dynare_minimize_objective.m (../newrat_sw2007/make_fixtures.m)
hess_info.gstep = options_.gstep;
hess_info.htol = options_.newrat.tolerance.f;
hess_info.htol_rel = options_.newrat.tolerance.gstep_rel;
hess_info.h1 = options_.gradient_epsilon * ones(numel(x0), 1);
hess_info.robust = options_.newrat.robust;
[x, ~, ~, fval, ~, ~, it, fcount, exitflag] = newrat(@dsge_likelihood, x0, [bounds.lb bounds.ub], 0, options_.newrat.tolerance.f, ...
    options_.newrat.maxiter, 0, 0, 0, hess_info, bayestopt_.p2, options_.gradient_epsilon, bayestopt_.name', args{:});
end

function [dataset_, dataset_info, xparam1, M0, options0, oo0, ep0, bt0, bounds] = estimation_init(datafile, nobs)
% dynare_estimation_init as the estimation command calls it
global M_ options_ oo_ estim_params_ bayestopt_
options_.datafile = datafile;
options_.first_obs = 1;
if ~isnan(nobs), options_.nobs = nobs; end
options_.mode_compute = 0;
options_.plot_priors = 0;
if isempty(oo_.steady_state), oo_.steady_state = zeros(M_.endo_nbr, 1); end
if isempty(oo_.exo_steady_state), oo_.exo_steady_state = zeros(M_.exo_nbr, 1); end
[dataset_, dataset_info, xparam1, ~, M0, options0, oo0, ep0, bt0, bounds] = ...
    dynare_estimation_init({}, M_.fname, [], M_, options_, oo_, estim_params_, bayestopt_);
options0 = select_qz_criterium_value(options0);
end

function cases = read_cases(file)
% {name, {lines}} of each '=== name | description' section
cases = cell(0, 2);
for l = regexp(fileread(file), '\r?\n', 'split')
    s = l{1};
    if startsWith(s, '===')
        n = strtrim(extractBefore(extractAfter(s, '==='), '|'));
        cases(end+1, :) = {n, {}}; %#ok<AGROW>
    elseif ~startsWith(s, '#') && ~isempty(strtrim(s))
        cases{end, 2}{end+1} = s;
    end
end
end

function [status, msg, out] = run_dynare(name)
status = 'ok';
msg = '';
out = '';
try
    out = evalc('try, dynare(name, ''noclearall'', ''nograph''); catch e, status = ''error''; msg = e.message; end');
catch e
    status = 'error';
    msg = e.message;
end
end

function clear_globals()
evalin('base', 'clear global M_ oo_ options_ estim_params_ bayestopt_ oo_recursive_ dataset_ dataset_info estimation_info');
end

function write_mod(name, lines)
fm = fopen([name '.mod'], 'w');
fprintf(fm, '%s\n', lines{:});
fclose(fm);
end

function s = clean(s)
% one line, no double quotes; the Julia test cleans its messages the same way
s = strtrim(regexprep(strrep(s, '"', ''''), '\s+', ' '));
end
