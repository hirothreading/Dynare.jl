% Fixtures of test/parity/occbin_filter_options (README.md, "Leftovers"): what make_fixtures.m of this folder leaves
% out. Run it through run_matlab_leftovers.sh. MATLAB Dynare 7.2 only; no expected value is typed in here.
% PART = cases, codes or empty (both); CASES: a regular expression, only the cases whose name matches (exploration).
%
% Part cases (cases_leftovers.txt): complete .mod files, calib_smoother with diffuse_filter and kalman_algo, the forecast
%   option of estimation with the diffuse filter, and failed realtime passes of the OccBin smoother with diffuse
%   periods: how each ends, the options left in options_, the smoothed, updated and k-step ahead variables, the
%   regimes and flags, and oo_.forecast.
% Part codes: info(1), info(2), info(4) and the objective of dsge_likelihood (OccBin and linear) and
%   occbin.IVF_posterior where the Blanchard-Kahn or the rank condition fails.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
addpath(pwd);
outdir = getenv('OUT_DIR');
assert(~isempty(outdir), 'OUT_DIR is not set');
part = getenv('PART');
filter_cases = getenv('CASES');
global M_ options_ oo_ estim_params_ bayestopt_
header = sprintf('# Dynare %s, MATLAB %s, %s, %s\n# Dynare files: %s\n', dynare_version(), version, computer, ...
                 char(datetime('today', 'Format', 'yyyy-MM-dd')), stock_status);

%% the runs
if isempty(part) || strcmp(part, 'cases')
    f = open_fixture(outdir, 'fixtures_leftovers.csv', 'The smoother of each run, in levels', header);
    vars = {'c', 'y', 'inom', 'inomnot', 'lam', 's', 'k', 'q', 'zrw', 'ylev', 'epsg', 'epsi', 'epss', 'epsrw'};
    fprintf(f, 'case,quantity,step,period,%s\n', strjoin(vars, ','));
    fr = open_fixture(outdir, 'fixtures_leftovers_regimes.csv', 'The regimes of the smoother of each run', header);
    fprintf(fr, 'case,quantity,period,regime,start\n');
    fi = open_fixture(outdir, 'fixtures_leftovers_status.csv', 'How each run ends', header);
    fprintf(fi, 'case,quantity,text,value\n');
    ff = open_fixture(outdir, 'fixtures_leftovers_forecast.csv', 'oo_.forecast of each run', header);
    fprintf(ff, 'case,field,variable,h,value\n');
    cases = read_cases('cases_leftovers.txt');
    for ic = 1:size(cases, 1)
        name = cases{ic, 1};
        if ~isempty(filter_cases) && isempty(regexp(name, filter_cases, 'once')), continue, end
        write_mod(['l_' name], cases{ic, 2});
        clear_globals();
        global M_ options_ oo_ estim_params_ bayestopt_ %#ok<REDEFGL>
        t1 = tic;
        [status, msg] = run_dynare(['l_' name]);
        fprintf(fi, '%s,status,"%s",NaN\n', name, status);
        fprintf(fi, '%s,message,"%s",NaN\n', name, clean(msg));
        fprintf('CASE %s: %s %s (%.1f s)\n', name, status, clean(msg), toc(t1));
        for q = {'lik_init', 'kalman_algo', 'diffuse_filter', 'qz_criterium'}
            v = options_.(q{1});
            if isempty(v), v = NaN; end
            fprintf(fi, '%s,options_%s,,%.17g\n', name, q{1}, v);
        end
        if isfield(oo_, 'occbin') && isfield(oo_.occbin, 'smoother')
            for q = {'error_flag', 'warning_flag'}
                if isfield(oo_.occbin.smoother, q{1}) && ~isempty(oo_.occbin.smoother.(q{1}))
                    fprintf(fi, '%s,%s,,%d\n', name, q{1}, oo_.occbin.smoother.(q{1})(1));
                    fprintf('FLAG %s %s %d\n', name, q{1}, oo_.occbin.smoother.(q{1})(1));
                end
            end
            for q = {'regime_history', 'realtime_regime_history'}
                if isfield(oo_.occbin.smoother, q{1})
                    r = oo_.occbin.smoother.(q{1});
                    for t = 1:numel(r)
                        fprintf(fr, '%s,%s,%d,%s,%s\n', name, q{1}, t, sprintf('%d ', r(t).regime), sprintf('%d ', r(t).regimestart));
                    end
                    fprintf('REGIMES %s %s: %d periods, %d not at the reference regime\n', name, q{1}, numel(r), ...
                            sum(arrayfun(@(x) any(x.regime), r)));
                end
            end
        end
        if strcmp(status, 'ok') && isfield(oo_, 'forecast') && ~isempty(oo_.forecast)
            for fd = fieldnames(oo_.forecast)'
                S = oo_.forecast.(fd{1});
                if ~isstruct(S), continue, end
                for v = fieldnames(S)'
                    for h = 1:numel(S.(v{1})), fprintf(ff, '%s,%s,%s,%d,%.17g\n', name, fd{1}, v{1}, h, S.(v{1})(h)); end
                end
            end
        end
        if ~strcmp(status, 'ok') || ~isfield(oo_, 'SmoothedVariables') || isempty(oo_.SmoothedVariables), continue, end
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
        write_block(f, name, 'smoothed', 0, V(:, :, 1));
        if ~all(isnan(V(:, :, 2)), 'all'), write_block(f, name, 'updated', 0, V(:, :, 2)); end
        if isfield(oo_, 'FilteredVariablesKStepAhead')
            K = oo_.FilteredVariablesKStepAhead;    % steps x variables (declaration order) x periods
            for j = 1:size(K, 1)
                W = nan(size(K, 3), numel(vars));
                for i = 1:numel(vars)
                    iv = find(strcmp(M_.endo_names, vars{i}));
                    if ~isempty(iv), W(:, i) = squeeze(K(j, iv, :)); end
                end
                write_block(f, name, 'filtered', options_.filter_step_ahead(j), W);
            end
        end
    end
    fclose(f); fclose(fr); fclose(fi); fclose(ff);
end

%% the error codes
if isempty(part) || strcmp(part, 'codes')
    f = open_fixture(outdir, 'fixtures_leftovers_codes.csv', 'Error codes of the objectives', header);
    fprintf(f, 'model,filter,lik_init,point,quantity,name,value\n');
    % model, include file, filters
    models = {'rw', 'nkm_rw.inc', {'pkf', 'ivf'}; 'rwlin', 'nkm_rw_linear.inc', {'linear'}; ...
              'forward', 'unit_forward.inc', {'linear'}};
    setups = struct('pkf', 'occbin_setup(likelihood_piecewise_kalman_filter);', 'ivf', 'occbin_setup(likelihood_inversion_filter);', 'linear', '');
    mfp = readtable('nkm_mode_file_point.csv', 'TextType', 'string');
    scan = readtable('pkf_branch_scan.csv', 'CommentStyle', '#');
    for im = 1:size(models, 1)
        for is = 1:numel(models{im, 3})
            filter = models{im, 3}{is};
            name = sprintf('l_codes_%s_%s', models{im, 1}, filter);
            write_mod(name, {sprintf('@#include "%s"', models{im, 2}), setups.(filter)});
            clear_globals();
            global M_ options_ oo_ estim_params_ bayestopt_ %#ok<REDEFGL>
            dynare(name, 'noclearall', 'nograph');
            d0 = estimation_init('occopt_rw_full.csv', 3);
            names = d0.bt.name(:);
            points = {'prior_mean', d0.bt.p1};
            if im < 3
                % phipi below 1: one explosive eigenvalue is missing, and the unit root makes up for it with lik_init = 1
                assert(isequal(string(names), mfp.name), 'parameter order');
                points(end+1, :) = {'mode_file_point', mfp.value}; %#ok<SAGROW>
                for p = [0.2 0.5 0.9]
                    x = mfp.value; x(strcmp(names, 'phipi')) = p;
                    points(end+1, :) = {sprintf('mode_file_point_phipi%g', p), x}; %#ok<SAGROW>
                end
                for k = [2 5 13 16 24]
                    x = cellfun(@(n) scan.(n)(scan.draw == k), names); x(strcmp(names, 'phipi')) = 0.5;
                    points(end+1, :) = {sprintf('draw_%d_phipi0.5', k), x}; %#ok<SAGROW>
                end
            end
            for ip = 1:size(points, 1)
                for i = 1:numel(names)
                    if is == 1, fprintf(f, '%s,,,%s,param,%s,%.17g\n', models{im, 1}, points{ip, 1}, names{i}, points{ip, 2}(i)); end
                end
            end
            for lik_init = [1 3]
                d = estimation_init('occopt_rw_full.csv', lik_init);
                for ip = 1:size(points, 1)
                    [fval, info] = objective(filter, points{ip, 2}, d);
                    info = [info(:); zeros(4 - numel(info), 1)];
                    pre = sprintf('%s,%s,%d,%s', models{im, 1}, filter, lik_init, points{ip, 1});
                    fprintf(f, '%s,info1,,%.17g\n%s,info2,,%.17g\n%s,info4,,%.17g\n%s,fval,,%.17g\n', pre, info(1), pre, info(2), pre, info(4), pre, fval);
                    fprintf('POINT %s: info %d, info(2) %.17g, info(4) %.17g, fval %.17g\n', pre, info(1), info(2), info(4), fval);
                end
            end
        end
    end
    fclose(f);
end
fprintf('make_fixtures_leftovers: done\n');

function f = open_fixture(outdir, name, title, header)
f = fopen(fullfile(outdir, name), 'w');
fprintf(f, '# %s (README.md, "Leftovers"): written by make_fixtures_leftovers.m\n%s', title, header);
end

function [fval, info] = objective(filter, x, d)
a = {x, d.dataset_, d.dataset_info, d.o, d.M, d.ep, d.bt, d.bounds, d.oo.dr, d.oo.steady_state, d.oo.exo_steady_state, d.oo.exo_det_steady_state};
if strcmp(filter, 'ivf')
    [fval, info] = occbin.IVF_posterior(a{:});
else
    [fval, info] = dsge_likelihood(a{:});
end
end

function d = estimation_init(datafile, lik_init)
% dynare_estimation_init as the estimation command calls it
global M_ options_ oo_ estim_params_ bayestopt_
o = options_;
o.datafile = datafile;
o.first_obs = 1;
o.nobs = 120;
o.mode_compute = 0;
o.plot_priors = 0;
o.lik_init = lik_init;
if isempty(oo_.steady_state), oo_.steady_state = zeros(M_.endo_nbr, 1); end
if isempty(oo_.exo_steady_state), oo_.exo_steady_state = zeros(M_.exo_nbr, 1); end
[d.dataset_, d.dataset_info, ~, ~, d.M, d.o, d.oo, d.ep, d.bt, d.bounds] = ...
    dynare_estimation_init({}, M_.fname, [], M_, o, oo_, estim_params_, bayestopt_);
end

function write_block(f, cname, quantity, step, V)
for t = 1:size(V, 1)
    c = arrayfun(@(v) sprintf('%.17g', v), V(t, :), 'UniformOutput', false);
    c(isnan(V(t, :))) = {''};
    fprintf(f, '%s,%s,%d,%d,%s\n', cname, quantity, step, t, strjoin(c, ','));
end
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
% occbin.solver keeps the matrices of the last model in persistent variables (make_fixtures.m)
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
