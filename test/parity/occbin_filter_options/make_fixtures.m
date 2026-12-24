% Fixtures of test/parity/occbin_filter_options (README.md): kalman_algo, lik_init, diffuse_filter and presample
% with the OccBin likelihoods and smoothers. Run it through run_matlab.sh. MATLAB Dynare 7.2 only; no expected value
% is typed in here. PART = a, b, c or empty (all).
%
% Data files (written first): occopt_rw_full.csv, occopt_rw_late.csv, occopt_rw_start.csv (NKM's data and a level
%   ylev with a random walk; gap (occopt_rw_gap.csv): nothing observed in periods 2 and 20; late: ylev unobserved in periods 1 and 2; start: only ylev observed in period 1, and a
%   few missing observations later).
% Part a (cases_commands.txt): the estimation command (mode_compute = 0, 20 observations): how it ends, message.
% Part b: the objectives of the estimation, dsge_likelihood (PKF) and occbin.IVF_posterior (IVF), for each setting of
%   the options at each point: info(1), info(4), the objective, whether it is the same number as with the default
%   options, and, at the named points, the terms of each period (DLIK, PKF only).
%   Settings with lik_init = 4 and 5 document what MATLAB does (Dynare.jl raises an error).
%   Row 'move' (noise): the movement of the objective when all parameters are perturbed by 1e-13 (relative), as
%   ../initial_estimation_checks/make_fixtures.m.
% Part c (cases_smoother.txt): the estimation command with the smoother: smoothed, updated and k-step ahead variables,
%   smoothed shocks, regimes, flags; and, per case, the largest difference with the case of its model and data that has
%   the default options.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
addpath(pwd);
outdir = getenv('OUT_DIR');
assert(~isempty(outdir), 'OUT_DIR is not set');
part = getenv('PART');
global M_ options_ oo_ estim_params_ bayestopt_
header = sprintf('# Dynare %s, MATLAB %s, %s, %s\n# Dynare files: %s\n', dynare_version(), version, computer, ...
                 char(datetime('today', 'Format', 'yyyy-MM-dd')), stock_status);

%% data files
Y = readmatrix('nkm_data.csv');
stream = RandStream('mt19937ar', 'Seed', 20261224);
ylev = round(0.02 + cumsum(0.005 * randn(stream, size(Y, 1), 1)), 6);
Yf = [Y, ylev];
write_data('occopt_rw_full.csv', Yf, outdir);
Yl = Yf; Yl(1:2, 4) = NaN;
write_data('occopt_rw_late.csv', Yl, outdir);
Ys = Yf; Ys(1, 1:3) = NaN; Ys(10:12, 1) = NaN; Ys(30, 2) = NaN; Ys(50, [3 4]) = NaN;
write_data('occopt_rw_start.csv', Ys, outdir);
Yg = Yf; Yg(2, :) = NaN; Yg(20, :) = NaN;
write_data('occopt_rw_gap.csv', Yg, outdir);

%% part a
if isempty(part) || contains(part, 'a')
    f = fopen(fullfile(outdir, 'fixtures_commands.csv'), 'w');
    fprintf(f, '# The estimation command with each option (README.md, part a): written by make_fixtures.m\n%s', header);
    fprintf(f, 'case,filter,quantity,text\n');
    cases = read_cases('cases_commands.txt');
    filters = {'pkf', 'likelihood_piecewise_kalman_filter'; 'ivf', 'likelihood_inversion_filter, smoother_inversion_filter'};
    for ic = 1:size(cases, 1)
        for is = 1:2
            name = sprintf('a_%s_%s', cases{ic, 1}, filters{is, 1});
            write_mod(name, {sprintf('@#include "%s"', cases{ic, 2}{1}), sprintf('occbin_setup(%s);', filters{is, 2}), ...
                sprintf('estimation(datafile=''%s'', nobs=20, mode_compute=0, mh_replic=0, nograph, plot_priors=0, %s);', cases{ic, 2}{2}, cases{ic, 2}{3})});
            clear_globals();
            global M_ options_ oo_ estim_params_ bayestopt_ %#ok<REDEFGL>
            [status, msg] = run_dynare(name);
            fprintf(f, '%s,%s,status,"%s"\n', cases{ic, 1}, filters{is, 1}, status);
            fprintf(f, '%s,%s,message,"%s"\n', cases{ic, 1}, filters{is, 1}, clean(msg));
            fprintf('CASE a %s %s: %s %s\n', cases{ic, 1}, filters{is, 1}, status, clean(msg));
        end
    end
    fclose(f);
end

%% part b
if isempty(part) || contains(part, 'b')
    f = fopen(fullfile(outdir, 'fixtures_likelihood.csv'), 'w');
    fprintf(f, '# The OccBin likelihoods with the options of the filter (README.md, part b): written by make_fixtures.m\n%s', header);
    fprintf(f, 'model,filter,data,setting,point,quantity,name,value\n');
    fd = fopen(fullfile(outdir, 'fixtures_dlik.csv'), 'w');
    fprintf(fd, '# The terms of each period after the presample, minus the log density (README.md, part b): written by make_fixtures.m\n%s', header);
    fprintf(fd, 'model,data,setting,point,k,value,move\n');
    % setting: name, kalman_algo, lik_init, diffuse_filter, presample
    nkm = {'default', 0, 1, 0, 0; 'algo1', 1, 1, 0, 0; 'algo3', 3, 1, 0, 0; 'lik2', 0, 2, 0, 0; 'lik3', 0, 3, 0, 0; ...
           'diffuse', 0, 1, 1, 0; 'presample4', 0, 1, 0, 4; 'presample50', 0, 1, 0, 50; 'lik2_presample4', 1, 2, 0, 4; ...
           'algo3_presample4', 3, 1, 0, 4; 'lik4', 0, 4, 0, 0; 'lik5', 0, 5, 0, 0};
    rw = {'default', 0, 1, 0, 0; 'lik2', 0, 2, 0, 0; 'lik3', 0, 3, 0, 0; 'algo3', 3, 1, 0, 0; 'diffuse', 0, 1, 1, 0; ...
          'presample2', 0, 3, 0, 2; 'presample4', 3, 3, 0, 4};
    % model, include file, extra lines, data files, settings, filters
    models = {'nkm', 'NKM_common.inc', {}, {'full', 'nkm_data.csv'; 'missing', 'nkm_data_missing_ivf.csv'}, nkm, {'pkf', 'ivf'}; ...
              'rw', 'nkm_rw.inc', {}, {'full', 'occopt_rw_full.csv'; 'late', 'occopt_rw_late.csv'; 'start', 'occopt_rw_start.csv'}, rw, {'pkf', 'ivf'}; ...
              'rwgap', 'nkm_rw.inc', {}, {'gap', 'occopt_rw_gap.csv'}, rw([2 3 6], :), {'pkf'}; ...
              'rwme', 'nkm_rw.inc', {'shocks;', 'var pi; stderr 0.001;', 'var ylev; stderr 0.002;', 'end;'}, ...
              {'full', 'occopt_rw_full.csv'; 'start', 'occopt_rw_start.csv'}, rw(2:3, :), {'pkf'}};
    setups = struct('pkf', 'likelihood_piecewise_kalman_filter', 'ivf', 'likelihood_inversion_filter');
    mfp = readtable('nkm_mode_file_point.csv', 'TextType', 'string');
    fm = readtable('fixtures_mode.csv', 'CommentStyle', '#', 'TextType', 'string');
    fm = fm(fm.point == "newrat_end" & fm.quantity == "param", :);
    scan = readtable('pkf_branch_scan.csv', 'CommentStyle', '#');
    draws = [2 5 13 16 24 46 51];
    for im = 1:size(models, 1)
        for is = 1:numel(models{im, 6})
            filter = models{im, 6}{is};
            name = sprintf('b_%s_%s', models{im, 1}, filter);
            write_mod(name, [{sprintf('@#include "%s"', models{im, 2})}, models{im, 3}, {sprintf('occbin_setup(%s);', setups.(filter))}]);
            clear_globals();
            global M_ options_ oo_ estim_params_ bayestopt_ %#ok<REDEFGL>
            dynare(name, 'noclearall', 'nograph');
            [~, ~, d0] = estimation_init(models{im, 4}{1, 2}, {'', 0, 3, 0, 0});
            names = d0.bt.name(:);
            assert(isequal(string(names), mfp.name) && isequal(string(names), fm.name), 'parameter order');
            points = {'prior_mean', d0.bt.p1; 'mode_file_point', mfp.value; 'matlab_mode', fm.value};
            for k = draws
                points(end+1, :) = {sprintf('draw_%d', k), cellfun(@(n) scan.(n)(scan.draw == k), names)}; %#ok<SAGROW>
            end
            x = points{1, 2}; x(strcmp(names, 'phipi')) = 0.5;
            points(end+1, :) = {'bk', x}; %#ok<SAGROW>
            if is == 1 && im == 1
                for ip = 1:size(points, 1)
                    for i = 1:numel(names)
                        fprintf(f, ',,,,%s,param,%s,%.17g\n', points{ip, 1}, names{i}, points{ip, 2}(i));
                    end
                end
            end
            for id = 1:size(models{im, 4}, 1)
                base = containers.Map();
                for ss = 1:size(models{im, 5}, 1)
                    s = models{im, 5}(ss, :);
                    if strcmp(models{im, 1}, 'nkm') && id == 2 && ~ismember(s{1}, {'default', 'lik2', 'lik3', 'presample4'}), continue, end
                    [ok, msg, d] = estimation_init(models{im, 4}{id, 2}, s);
                    pre = sprintf('%s,%s,%s,%s', models{im, 1}, filter, models{im, 4}{id, 1}, s{1});
                    if ~ok
                        fprintf(f, '%s,,init_error,"%s",NaN\n', pre, msg);
                        fprintf('POINT %s init: %s\n', pre, msg);
                        continue
                    end
                    t1 = tic;
                    for ip = 1:size(points, 1)
                        % the draws only for NKM with complete data, the first two for the other cases
                        if ip > 5 && ip <= 10 && ~(im == 1 && id == 1), continue, end
                        x = points{ip, 2};
                        try
                            [fval, info, dlik] = objective(filter, x, d);
                        catch e
                            fprintf(f, '%s,%s,error,"%s",NaN\n', pre, points{ip, 1}, clean(e.message));
                            fprintf('POINT %s %s: error %s\n', pre, points{ip, 1}, clean(e.message));
                            continue
                        end
                        i4 = 0;
                        if numel(info) >= 4, i4 = info(4); end
                        fprintf(f, '%s,%s,info1,,%.17g\n', pre, points{ip, 1}, info(1));
                        fprintf(f, '%s,%s,info4,,%.17g\n', pre, points{ip, 1}, i4);
                        fprintf(f, '%s,%s,fval,,%.17g\n', pre, points{ip, 1}, fval);
                        if ss == 1, base(points{ip, 1}) = [fval, info(1), i4]; end
                        same = NaN;
                        if isKey(base, points{ip, 1}), same = isequaln(base(points{ip, 1}), [fval, info(1), i4]); end
                        fprintf(f, '%s,%s,same_as_default,,%d\n', pre, points{ip, 1}, same);
                        if info(1) == 0
                            [move, dmove] = noise(filter, x, d);
                            fprintf(f, '%s,%s,move,,%.17g\n', pre, points{ip, 1}, move);
                        end
                        if ip <= 3 && info(1) == 0 && strcmp(filter, 'pkf') && ~ismember(s{1}, {'algo1', 'algo3', 'diffuse', 'lik4', 'lik5'})
                            for k = 1:numel(dlik)
                                fprintf(fd, '%s,%s,%s,%s,%d,%.17g,%.17g\n', models{im, 1}, models{im, 4}{id, 1}, s{1}, points{ip, 1}, k, dlik(k), dmove(k));
                            end
                        end
                        fprintf('POINT %s %s: info %d, info(4) %.17g, fval %.17g, same %d\n', pre, points{ip, 1}, info(1), i4, fval, same);
                    end
                    fprintf('TIMING: %s %.1f s\n', pre, toc(t1));
                end
            end
        end
    end
    fclose(f);
    fclose(fd);
end

%% part c
if isempty(part) || contains(part, 'c')
    f = fopen(fullfile(outdir, 'fixtures_smoother.csv'), 'w');
    fprintf(f, '# The smoother of the estimation command (README.md, part c), in levels: written by make_fixtures.m\n%s', header);
    vars = {'c', 'y', 'inom', 'inomnot', 'lam', 's', 'k', 'q', 'zrw', 'ylev', 'epsg', 'epsi', 'epss', 'epsrw'};
    fprintf(f, 'case,quantity,step,period,%s\n', strjoin(vars, ','));
    fr = fopen(fullfile(outdir, 'fixtures_smoother_regimes.csv'), 'w');
    fprintf(fr, '# The regimes of the smoother of the estimation command (README.md, part c): written by make_fixtures.m\n%s', header);
    fprintf(fr, 'case,quantity,period,regime,start\n');
    fi = fopen(fullfile(outdir, 'fixtures_smoother_status.csv'), 'w');
    fprintf(fi, '# How each run of part c ends (README.md): written by make_fixtures.m\n%s', header);
    fprintf(fi, 'case,quantity,text,value\n');
    cases = read_cases('cases_smoother.txt');
    bases = containers.Map();
    for ic = 1:size(cases, 1)
        name = ['c_' cases{ic, 1}];
        write_mod(name, cases{ic, 2}(2:end));
        clear_globals();
        global M_ options_ oo_ estim_params_ bayestopt_ %#ok<REDEFGL>
        t1 = tic;
        [status, msg] = run_dynare(name);
        fprintf(fi, '%s,status,"%s",NaN\n', cases{ic, 1}, status);
        fprintf(fi, '%s,message,"%s",NaN\n', cases{ic, 1}, clean(msg));
        fprintf('CASE c %s: %s %s (%.1f s)\n', cases{ic, 1}, status, clean(msg), toc(t1));
        if ~strcmp(status, 'ok') || ~isfield(oo_, 'SmoothedVariables'), continue, end
        for q = {'error_flag', 'warning_flag'}
            if isfield(oo_.occbin.smoother, q{1})
                fprintf(fi, '%s,%s,,%d\n', cases{ic, 1}, q{1}, oo_.occbin.smoother.(q{1})(1));
            end
        end
        Wv = [];
        T = numel(oo_.SmoothedVariables.y);
        V = nan(T, numel(vars), 2);
        for i = 1:numel(vars)
            if isfield(oo_.SmoothedVariables, vars{i})
                V(:, i, 1) = oo_.SmoothedVariables.(vars{i})(:);
                if isfield(oo_, 'UpdatedVariables'), V(:, i, 2) = oo_.UpdatedVariables.(vars{i})(:); end
            elseif isfield(oo_.SmoothedShocks, vars{i})
                V(:, i, 1) = oo_.SmoothedShocks.(vars{i})(:);
            end
        end
        write_block(f, cases{ic, 1}, 'smoothed', 0, V(:, :, 1));
        all_values = V(:, :, 1);
        if ~all(isnan(V(:, :, 2)), 'all')
            write_block(f, cases{ic, 1}, 'updated', 0, V(:, :, 2));
            all_values = [all_values; V(:, :, 2)]; %#ok<AGROW>
        end
        if isfield(oo_, 'FilteredVariablesKStepAhead')
            F = oo_.FilteredVariablesKStepAhead;    % steps x variables (declaration order) x periods
            for j = 1:size(F, 1)
                W = nan(size(F, 3), numel(vars));
                for i = 1:numel(vars)
                    iv = find(strcmp(M_.endo_names, vars{i}));
                    if ~isempty(iv), W(:, i) = squeeze(F(j, iv, :)); end
                end
                write_block(f, cases{ic, 1}, 'filtered', options_.filter_step_ahead(j), W);
                all_values = [all_values; W]; %#ok<AGROW>
            end
        end
        if isfield(oo_, 'Smoother') && isfield(oo_.Smoother, 'State_uncertainty') && ~isempty(oo_.Smoother.State_uncertainty)
            U = oo_.Smoother.State_uncertainty;     % variables (declaration order) x variables x periods
            W = nan(size(U, 3), numel(vars));
            for i = 1:numel(vars)
                iv = find(strcmp(M_.endo_names, vars{i}));
                if ~isempty(iv), W(:, i) = squeeze(U(iv, iv, :)); end
            end
            write_block(f, cases{ic, 1}, 'variance', 0, W);
            if options_.lik_init == 2, Wv = W; end
        end
        for q = {'regime_history', 'realtime_regime_history'}
            if isfield(oo_.occbin.smoother, q{1})
                r = oo_.occbin.smoother.(q{1});
                for t = 1:numel(r)
                    fprintf(fr, '%s,%s,%d,%s,%s\n', cases{ic, 1}, q{1}, t, sprintf('%d ', r(t).regime), sprintf('%d ', r(t).regimestart));
                end
            end
        end
        ref = strtrim(cases{ic, 2}{1});
        bases(cases{ic, 1}) = all_values;
        if isKey(bases, ref) && isequal(size(bases(ref)), size(all_values))
            gap = max(abs(bases(ref) - all_values), [], 'all');
            fprintf(fi, '%s,difference_with_%s,,%.17g\n', cases{ic, 1}, ref, gap);
            fprintf('DIFF %s with %s: %.3g\n', cases{ic, 1}, ref, gap);
        end
        if ~isempty(Wv)
            % the variances with an initial variance of 10: how far they move in 4 runs with all parameters perturbed by
            % 1e-13 (relative), as in noise() (last: these runs replace M_, options_ and oo_)
            write_block(f, cases{ic, 1}, 'variance_move', 0, variance_noise(name, cases{ic, 2}(2:end), Wv, vars));
        end
    end
    fclose(f);
    fclose(fr);
    fclose(fi);
end
fprintf('make_fixtures: done\n');

function [fval, info, dlik] = objective(filter, x, d)
a = {x, d.dataset_, d.dataset_info, d.o, d.M, d.ep, d.bt, d.bounds, d.oo.dr, d.oo.steady_state, d.oo.exo_steady_state, d.oo.exo_det_steady_state};
if strcmp(filter, 'pkf')
    [fval, info, ~, dlik] = dsge_likelihood(a{:});
    if ~isempty(dlik), dlik = dlik(2:end); end         % without the prior
else
    [fval, info] = occbin.IVF_posterior(a{:});
    dlik = [];
end
end

function [move, dmove] = noise(filter, x, d)
% the largest movement of the objective in 4 runs with every parameter p (M_.params and x) replaced by
% p*(1 + 1e-13*s), s = +-1, as ../initial_estimation_checks/make_fixtures.m; dmove: the same for each term of dlik
[base, ~, dbase] = objective(filter, x, d);
stream = RandStream('mt19937ar', 'Seed', 20261222);
np = numel(d.M.params);
S = 2 * (rand(stream, np + numel(x), 4) > 0.5) - 1;
perturb = @(v, s) (v ~= 0) .* v .* (1 + 1e-13 * s) + (v == 0) .* (1e-13 * s);
delta = NaN(1, 4);
ddelta = NaN(numel(dbase), 4);
for r = 1:4
    dp = d;
    dp.M.params = perturb(d.M.params, S(1:np, r));
    [fval, info, dlik] = objective(filter, perturb(x, S(np+1:end, r)), dp);
    if info(1) == 0
        delta(r) = fval - base;
        if ~isempty(dbase), ddelta(:, r) = dlik(:) - dbase(:); end
    end
end
move = max(abs(delta), [], 'includenan');
dmove = max(abs(ddelta), [], 2, 'includenan');
end

function [ok, msg, d] = estimation_init(datafile, s)
% dynare_estimation_init as the estimation command calls it, with the options of the setting s
global M_ options_ oo_ estim_params_ bayestopt_
o = options_;
o.datafile = datafile;
o.first_obs = 1;
o.nobs = 120;
o.mode_compute = 0;
o.plot_priors = 0;
o.kalman_algo = s{2};
o.lik_init = s{3};
o.diffuse_filter = s{4};
o.presample = s{5};
if isempty(oo_.steady_state), oo_.steady_state = zeros(M_.endo_nbr, 1); end
if isempty(oo_.exo_steady_state), oo_.exo_steady_state = zeros(M_.exo_nbr, 1); end
ok = true; msg = ''; d = struct();
try
    [d.dataset_, d.dataset_info, ~, ~, d.M, d.o, d.oo, d.ep, d.bt, d.bounds] = ...
        dynare_estimation_init({}, M_.fname, [], M_, o, oo_, estim_params_, bayestopt_);
catch e
    ok = false; msg = clean(e.message);
end
end

function M = variance_noise(name, lines, W, vars)
% the case again with M_.params and the mode file perturbed: the largest |variance - W|
global M_ oo_ bayestopt_
names0 = M_.endo_names;
stream = RandStream('mt19937ar', 'Seed', 20261222);
mode = load('NKM_mh_mode_saved.mat');
np = numel(M_.params);
S = 2 * (rand(stream, np + numel(mode.xparam1), 4) > 0.5) - 1;
M = zeros(size(W));
for r = 1:4
    m = mode;
    m.xparam1 = mode.xparam1(:) .* (1 + 1e-13 * S(np+1:end, r));
    save('occopt_perturbed_mode.mat', '-struct', 'm');
    signs = S(1:np, r); %#ok<NASGU>
    save('occopt_signs.mat', 'signs');
    pname = sprintf('%s_move%d', name, r);
    plines = strrep(lines, 'NKM_mh_mode_saved', 'occopt_perturbed_mode');
    write_mod(pname, [plines(1:end-1), {'occopt_s = load(''occopt_signs.mat'');', ...
        'M_.params = M_.params .* (1 + 1e-13 * occopt_s.signs);'}, plines(end)]);
    clear_globals();
    global M_ oo_ bayestopt_ %#ok<REDEFGL>
    [status, msg] = run_dynare(pname);
    assert(strcmp(status, 'ok'), 'variance_noise: %s', msg);
    U = oo_.Smoother.State_uncertainty;
    for i = 1:numel(vars)
        iv = find(strcmp(names0, vars{i}));
        if ~isempty(iv), M(:, i) = max(M(:, i), abs(squeeze(U(iv, iv, :)) - W(:, i)), 'includenan'); else, M(:, i) = NaN; end
    end
end
end

function write_block(f, cname, quantity, step, V)
for t = 1:size(V, 1)
    c = arrayfun(@(v) sprintf('%.17g', v), V(t, :), 'UniformOutput', false);
    c(isnan(V(t, :))) = {''};
    fprintf(f, '%s,%s,%d,%d,%s\n', cname, quantity, step, t, strjoin(c, ','));
end
end

function write_data(name, Y, outdir)
fd = fopen(name, 'w');
fprintf(fd, 'yg,inom,pi,ylev\n');
for t = 1:size(Y, 1)
    fprintf(fd, '%.17g,%.17g,%.17g,%.17g\n', Y(t, :));
end
fclose(fd);
if ~strcmp(pwd, outdir), copyfile(name, fullfile(outdir, name)); end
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

function [status, msg] = run_dynare(name)
status = 'ok';
msg = '';
try
    evalc('try, dynare(name, ''noclearall'', ''nograph''); catch e, status = ''error''; msg = e.message; end');
catch e
    status = 'error';
    msg = e.message;
end
end

function clear_globals()
evalin('base', 'clear global M_ oo_ options_ estim_params_ bayestopt_ oo_recursive_ dataset_ dataset_info estimation_info');
% occbin.solver keeps the matrices of the last model in persistent variables: after a model of another size in the same
% MATLAB session, it stops with 'Unable to perform assignment because the indices on the left side ...'
clear functions; %#ok<CLFUNC>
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
