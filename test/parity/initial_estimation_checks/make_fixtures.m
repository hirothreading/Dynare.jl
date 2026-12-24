% MATLAB Dynare 7.2 reference fixtures for initial_estimation_checks.m and for the likelihood at an
% indefinite covariance matrix of the shocks or of the measurement errors that no check rejects.
% README.md describes the cases. Run it through run_matlab.sh. Uses MATLAB Dynare 7.2 routines only; no
% expected value is typed in here.
%
% Part a (cases_checks.txt): each .mod file is run; whether it ends or stops, MATLAB's message, every
%   warning (its text, one line each) and the lines that the checks print.
% Part b (cases_indefinite.txt, the small model ../covariance_checks/cc_model.inc): for each case and data
%   file, dsge_likelihood at the initial values with several settings (kalman_algo, riccati_tol,
%   use_univariate_filters_if_singularity_is_detected, presample): info(1), info(4), the objective; and the
%   estimation command (mode_compute = 0): whether it stops, and its message.
% Part c (cases_occbin.txt, NKM): the same with the OccBin likelihoods (dsge_likelihood's piecewise Kalman
%   filter, occbin.IVF_posterior), without and with missing observations; where the objective is finite, its
%   movement when the parameters are nudged by 1e-13 (../measured_noise.jl).
% Part d (kalman_algo 0, 2 and 4 with the inversion filter, NKM): occbin.IVF_posterior at the initial values and at
%   a point where the Blanchard-Kahn conditions fail, and the smoother of the estimation command, that of the
%   inversion filter and the piecewise Kalman smoother (oo_.SmoothedVariables, oo_.SmoothedShocks, 20 observations).
% Part e (cases_diffuse.txt, ../covariance_checks/cc_diffuse.inc, data ../covariance_checks/ccs_diffuse*.csv): as
%   part b with the diffuse filter (diffuse_filter: kalman_filter_d.m, missing_observations_kalman_filter_d.m,
%   univariate_kalman_filter_d.m, then the filters of part b).
%
% Output (OUT_DIR): fixtures_kalman_algo.csv (kalman_algo,smoother,quantity,name,period,value), iec_data_*.csv, iec_nkm_missing.csv (data files made from ../covariance_checks/cc_data.csv, ccs_diffuse.csv
% and ../occbin_nkm/nkm_data.csv by blanking observations), fixtures_checks.csv (case,quantity,text),
% fixtures_indefinite.csv, fixtures_occbin.csv and fixtures_diffuse.csv (case,data,setting,quantity,value,text). %.17g.
% Runs stock Dynare 7.2 (../_common/use_stock_dynare72.m).
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
addpath(pwd);
outdir = getenv('OUT_DIR');
assert(~isempty(outdir), 'OUT_DIR is not set');
part = getenv('PART');   % 'a', 'b', 'c', 'd', 'e' or empty (all)
global M_ options_ oo_ estim_params_ bayestopt_
header = sprintf('# Dynare %s, MATLAB %s, %s, %s\n# Dynare files: %s\n', dynare_version(), version, computer, ...
                 char(datetime('today', 'Format', 'yyyy-MM-dd')), stock_status);
t0 = tic;

%% data files
Y = readmatrix('cc_data.csv');
Yf = Y; Yf(2:end, 3) = NaN;                                  % k observed in the first period only
write_data('iec_data_first.csv', 'y,c,k', Yf, outdir);
Ym = Y; Ym(3, 1) = NaN; Ym(10:12, 2) = NaN; Ym(20, :) = NaN; Ym(31, [1 3]) = NaN; Ym(60, 3) = NaN;   % none after 60
write_data('iec_data_missing.csv', 'y,c,k', Ym, outdir);
Yp = Y; Yp(5:end, 1) = NaN;                                  % y observed in the first four periods only
write_data('iec_data_early.csv', 'y,c,k', Yp, outdir);
Yn = readmatrix('nkm_data.csv');
Yn([4 15], 1) = NaN; Yn(30, 3) = NaN; Yn(50, [1 2]) = NaN;
write_data('iec_nkm_missing.csv', 'yg,inom,pi', Yn, outdir);
Yd = readmatrix('ccs_diffuse.csv');
Yd(1:2, 3:4) = NaN; Yd(3, 1:2) = NaN;                        % the random walks first observed in period 3, alone
write_data('iec_data_diffuse_start.csv', 'y,c,z,x', Yd, outdir);
Yd(4:end, 1) = NaN;                                          % and y in the first two periods only
write_data('iec_data_diffuse_early.csv', 'y,c,z,x', Yd, outdir);

%% part a
if isempty(part) || strcmp(part, 'a')
    f = fopen(fullfile(outdir, 'fixtures_checks.csv'), 'w');
    fprintf(f, '# initial_estimation_checks.m (test/parity/initial_estimation_checks/README.md): written by make_fixtures.m\n');
    fprintf(f, '%s', header);
    fprintf(f, 'case,quantity,text\n');
    cases = read_cases('cases_checks.txt');
    for ic = 1:size(cases, 1)
        name = ['a_' cases{ic, 1}];
        write_mod(name, cases{ic, 2});
        clear_globals();
        global M_ options_ oo_ estim_params_ bayestopt_ %#ok<REDEFGL>
        [status, msg, out] = run_dynare(name);
        fprintf(f, '%s,status,"%s"\n', cases{ic, 1}, status);
        fprintf(f, '%s,message,"%s"\n', cases{ic, 1}, clean(msg));
        % the warnings ('[Warning: ...]' between backspaces, wrapped over several lines), then the
        % lines the checks print
        out = regexprep(out, '\x08', '');
        w = regexp(out, '\[Warning: (.*?)\]\s*?\n', 'tokens');
        for iw = 1:numel(w)
            fprintf(f, '%s,warning,"%s"\n', cases{ic, 1}, clean(w{iw}{1}));
        end
        lines = regexp(out, '\r?\n', 'split');
        for il = 1:numel(lines)
            l = clean(lines{il});
            if startsWith(l, 'ESTIMATION_CHECKS:') || startsWith(l, 'initial_estimation_checks::') || ...
                    startsWith(l, 'The conditional_variance_decomposition-option') || ...
                    startsWith(l, 'Error in computing likelihood') || startsWith(l, 'The prior density evaluated')
                fprintf(f, '%s,printed,"%s"\n', cases{ic, 1}, l);
            end
        end
        fprintf('CASE a %s: %s %s\n', cases{ic, 1}, status, clean(msg));
    end
    fclose(f);
end

%% part b
if isempty(part) || strcmp(part, 'b')
    f = fopen(fullfile(outdir, 'fixtures_indefinite.csv'), 'w');
    fprintf(f, '# The likelihood at an indefinite Sigma_e or H (test/parity/initial_estimation_checks/README.md): written by make_fixtures.m\n');
    fprintf(f, '%s', header);
    fprintf(f, 'case,data,setting,quantity,value,text\n');
    cases = read_cases('cases_indefinite.txt');
    datasets = {'full', 'cc_data.csv'; 'missing', 'iec_data_missing.csv'; 'early', 'iec_data_early.csv'};
    % name, kalman_algo, riccati_tol, use_univariate_filters_if_singularity_is_detected, presample
    settings = {'full_filter', 0, -1, true, 0; 'default', 0, 1e-6, true, 0; 'nouni', 0, 1e-6, false, 0; ...
                'univariate', 2, 1e-6, true, 0; 'presample4', 0, 1e-6, true, 4};
    for ic = 1:size(cases, 1)
        for id = 1:size(datasets, 1)
            name = sprintf('b_%s_%s', cases{ic, 1}, datasets{id, 1});
            write_mod(name, [{'@#include "cc_model.inc"'}, cases{ic, 2}]);
            clear_globals();
            global M_ options_ oo_ estim_params_ bayestopt_ %#ok<REDEFGL>
            dynare(name, 'noclearall', 'nograph');
            [dataset_, dataset_info, xparam1, ~, M0, options0, oo0, ep0, bt0, bounds] = estimation_init(datasets{id, 2}, NaN);
            for is = 1:size(settings, 1)
                o = options0;
                o.kalman_algo = settings{is, 2};
                o.riccati_tol = settings{is, 3};
                o.use_univariate_filters_if_singularity_is_detected = settings{is, 4};
                o.presample = settings{is, 5};
                evaluate(f, @dsge_likelihood, cases{ic, 1}, datasets{id, 1}, settings{is, 1}, xparam1, dataset_, dataset_info, o, M0, ep0, bt0, bounds, oo0);
            end
            name = sprintf('b_%s_%s_est', cases{ic, 1}, datasets{id, 1});
            command = sprintf('estimation(datafile=''%s'', mode_compute=0, mh_replic=0, nograph, plot_priors=0);', datasets{id, 2});
            write_mod(name, [{'@#include "cc_model.inc"'}, cases{ic, 2}, {command}]);
            clear_globals();
            global M_ options_ oo_ estim_params_ bayestopt_ %#ok<REDEFGL>
            [status, msg] = run_dynare(name);
            fprintf(f, '%s,%s,estimation,status,NaN,"%s"\n', cases{ic, 1}, datasets{id, 1}, status);
            fprintf(f, '%s,%s,estimation,message,NaN,"%s"\n', cases{ic, 1}, datasets{id, 1}, clean(msg));
            fprintf('CASE b %s %s estimation: %s %s\n', cases{ic, 1}, datasets{id, 1}, status, clean(msg));
        end
    end
    fclose(f);
end

%% part c
if isempty(part) || strcmp(part, 'c')
    f = fopen(fullfile(outdir, 'fixtures_occbin.csv'), 'w');
    fprintf(f, '# The OccBin likelihoods at an indefinite Sigma_e (test/parity/initial_estimation_checks/README.md): written by make_fixtures.m\n');
    fprintf(f, '%s', header);
    fprintf(f, 'case,data,setting,quantity,value,text\n');
    cases = read_cases('cases_occbin.txt');
    datasets = {'full', 'nkm_data.csv'; 'missing', 'iec_nkm_missing.csv'};
    % the piecewise Kalman filter on 10 observations: on more, its regime searches with a negative variance
    % take minutes per evaluation
    filters = {'pkf', 'likelihood_piecewise_kalman_filter', @dsge_likelihood, 10; ...
               'ivf', 'likelihood_inversion_filter', @occbin.IVF_posterior, 120};
    for ic = 1:size(cases, 1)
        for is = 1:size(filters, 1)
            for id = 1:size(datasets, 1)
                name = sprintf('c_%s_%s_%s', cases{ic, 1}, filters{is, 1}, datasets{id, 1});
                lines = [{'@#include "NKM_common.inc"'}, cases{ic, 2}, {sprintf('occbin_setup(%s);', filters{is, 2})}];
                write_mod(name, lines);
                clear_globals();
                global M_ options_ oo_ estim_params_ bayestopt_ %#ok<REDEFGL>
                dynare(name, 'noclearall', 'nograph');
                [dataset_, dataset_info, xparam1, ~, M0, options0, oo0, ep0, bt0, bounds] = estimation_init(datasets{id, 2}, filters{is, 4});
                t1 = tic;
                evaluate(f, filters{is, 3}, cases{ic, 1}, datasets{id, 1}, filters{is, 1}, xparam1, dataset_, dataset_info, options0, M0, ep0, bt0, bounds, oo0);
                noise(f, filters{is, 3}, cases{ic, 1}, datasets{id, 1}, filters{is, 1}, xparam1, dataset_, dataset_info, options0, M0, ep0, bt0, bounds, oo0);
                fprintf('TIMING: %s %.1f s\n', name, toc(t1));
                name = [name '_est']; %#ok<AGROW>
                command = sprintf('estimation(datafile=''%s'', nobs=%d, mode_compute=0, mh_replic=0, nograph, plot_priors=0);', datasets{id, 2}, filters{is, 4});
                write_mod(name, [lines, {command}]);
                clear_globals();
                global M_ options_ oo_ estim_params_ bayestopt_ %#ok<REDEFGL>
                [status, msg] = run_dynare(name);
                fprintf(f, '%s,%s,%s_estimation,command,NaN,"%s"\n', cases{ic, 1}, datasets{id, 1}, filters{is, 1}, command);
                fprintf(f, '%s,%s,%s_estimation,status,NaN,"%s"\n', cases{ic, 1}, datasets{id, 1}, filters{is, 1}, status);
                fprintf(f, '%s,%s,%s_estimation,message,NaN,"%s"\n', cases{ic, 1}, datasets{id, 1}, filters{is, 1}, clean(msg));
                fprintf('CASE c %s %s %s estimation: %s %s\n', cases{ic, 1}, datasets{id, 1}, filters{is, 1}, status, clean(msg));
            end
        end
    end
    fclose(f);
end

%% part d
if isempty(part) || strcmp(part, 'd')
    f = fopen(fullfile(outdir, 'fixtures_kalman_algo.csv'), 'w');
    fprintf(f, '# kalman_algo with the inversion filter (test/parity/initial_estimation_checks/README.md): written by make_fixtures.m\n');
    fprintf(f, '%s', header);
    fprintf(f, 'kalman_algo,smoother,quantity,name,period,value\n');
    smoothers = {'ivf', 'smoother_inversion_filter'; 'pkf', 'smoother_piecewise_kalman_filter'};
    for ka = [0 2 4]
        for is = 1:2
            name = sprintf('d_%d_%s', ka, smoothers{is, 1});
            lines = {'@#include "NKM_common.inc"', sprintf('occbin_setup(likelihood_inversion_filter, %s);', smoothers{is, 2})};
            if is == 1
                write_mod(name, lines);
                clear_globals();
                global M_ options_ oo_ estim_params_ bayestopt_ %#ok<REDEFGL>
                dynare(name, 'noclearall', 'nograph');
                options_.kalman_algo = ka;
                [dataset_, dataset_info, xparam1, ~, M0, options0, oo0, ep0, bt0, bounds] = estimation_init('nkm_data.csv', 20);
                x_bk = xparam1;
                x_bk(strcmp(bt0.name, 'phipi')) = 0.5;
                points = {'initial', xparam1; 'bk', x_bk};
                for ip = 1:2
                    x = points{ip, 2};
                    [fval, info] = occbin.IVF_posterior(x, dataset_, dataset_info, options0, M0, ep0, bt0, bounds, oo0.dr, ...
                        oo0.steady_state, oo0.exo_steady_state, oo0.exo_det_steady_state);
                    i4 = 0;
                    if numel(info) >= 4, i4 = info(4); end
                    for i = 1:numel(x), fprintf(f, '%d,,param_%s,"%s",0,%.17g\n', ka, points{ip, 1}, bt0.name{i}, x(i)); end
                    fprintf(f, '%d,,info1_%s,"",0,%.17g\n', ka, points{ip, 1}, info(1));
                    fprintf(f, '%d,,info4_%s,"",0,%.17g\n', ka, points{ip, 1}, i4);
                    fprintf(f, '%d,,fval_%s,"",0,%.17g\n', ka, points{ip, 1}, fval);
                    fprintf('POINT kalman_algo %d %s: info %d, info(4) %.17g, fval %.17g\n', ka, points{ip, 1}, info(1), i4, fval);
                end
            end
            name = [name '_est']; %#ok<AGROW>
            write_mod(name, [lines, {sprintf('estimation(datafile=''nkm_data.csv'', nobs=20, mode_compute=0, mh_replic=0, nograph, plot_priors=0, smoother, consider_all_endogenous, kalman_algo=%d);', ka)}]);
            clear_globals();
            global M_ options_ oo_ estim_params_ bayestopt_ %#ok<REDEFGL>
            [status, msg] = run_dynare(name);
            fprintf('CASE d %d %s: %s %s\n', ka, smoothers{is, 1}, status, clean(msg));
            for q = {'SmoothedVariables', 'SmoothedShocks'}
                v = fieldnames(oo_.(q{1}));
                for iv = 1:numel(v)
                    y = oo_.(q{1}).(v{iv});
                    if ~isnumeric(y), continue, end
                    for t = 1:numel(y), fprintf(f, '%d,%s,%s,"%s",%d,%.17g\n', ka, smoothers{is, 1}, q{1}, v{iv}, t, y(t)); end
                end
            end
        end
    end
    fclose(f);
end

%% part e
if isempty(part) || strcmp(part, 'e')
    f = fopen(fullfile(outdir, 'fixtures_diffuse.csv'), 'w');
    fprintf(f, '# The likelihood of the diffuse filter at an indefinite Sigma_e or H (test/parity/initial_estimation_checks/README.md): written by make_fixtures.m\n');
    fprintf(f, '%s', header);
    fprintf(f, 'case,data,setting,quantity,value,text\n');
    cases = read_cases('cases_diffuse.txt');
    datasets = {'full', 'ccs_diffuse.csv'; 'missing', 'ccs_diffuse_missing.csv'; 'start', 'iec_data_diffuse_start.csv'; ...
                'early', 'iec_data_diffuse_early.csv'};
    % name, kalman_algo, riccati_tol, use_univariate_filters_if_singularity_is_detected, presample
    settings = {'full_filter', 3, -1, true, 0; 'default', 3, 1e-6, true, 0; 'nouni', 3, 1e-6, false, 0; ...
                'univariate', 4, 1e-6, true, 0; 'presample1', 3, 1e-6, true, 1; 'presample4', 3, 1e-6, true, 4};
    for ic = 1:size(cases, 1)
        for id = 1:size(datasets, 1)
            name = sprintf('e_%s_%s', cases{ic, 1}, datasets{id, 1});
            write_mod(name, [{'@#include "cc_diffuse.inc"'}, cases{ic, 2}]);
            clear_globals();
            global M_ options_ oo_ estim_params_ bayestopt_ %#ok<REDEFGL>
            dynare(name, 'noclearall', 'nograph');
            options_.diffuse_filter = true;
            [dataset_, dataset_info, xparam1, ~, M0, options0, oo0, ep0, bt0, bounds] = estimation_init(datasets{id, 2}, NaN);
            assert(options0.lik_init == 3);
            for is = 1:size(settings, 1)
                o = options0;
                o.kalman_algo = settings{is, 2};
                o.riccati_tol = settings{is, 3};
                o.use_univariate_filters_if_singularity_is_detected = settings{is, 4};
                o.presample = settings{is, 5};
                evaluate(f, @dsge_likelihood, cases{ic, 1}, datasets{id, 1}, settings{is, 1}, xparam1, dataset_, dataset_info, o, M0, ep0, bt0, bounds, oo0);
            end
            name = sprintf('e_%s_%s_est', cases{ic, 1}, datasets{id, 1});
            command = sprintf('estimation(datafile=''%s'', diffuse_filter, mode_compute=0, mh_replic=0, nograph, plot_priors=0);', datasets{id, 2});
            write_mod(name, [{'@#include "cc_diffuse.inc"'}, cases{ic, 2}, {command}]);
            clear_globals();
            global M_ options_ oo_ estim_params_ bayestopt_ %#ok<REDEFGL>
            [status, msg] = run_dynare(name);
            fprintf(f, '%s,%s,estimation,command,NaN,"%s"\n', cases{ic, 1}, datasets{id, 1}, command);
            fprintf(f, '%s,%s,estimation,status,NaN,"%s"\n', cases{ic, 1}, datasets{id, 1}, status);
            fprintf(f, '%s,%s,estimation,message,NaN,"%s"\n', cases{ic, 1}, datasets{id, 1}, clean(msg));
            fprintf('CASE e %s %s estimation: %s %s\n', cases{ic, 1}, datasets{id, 1}, status, clean(msg));
        end
    end
    fclose(f);
end
fprintf('TIMING: total %.1f s\n', toc(t0));

function evaluate(f, objective, cname, dname, sname, x, dataset_, dataset_info, o, M0, ep0, bt0, bounds, oo0)
try
    [fval, info] = objective(x, dataset_, dataset_info, o, M0, ep0, bt0, bounds, oo0.dr, oo0.steady_state, ...
                             oo0.exo_steady_state, oo0.exo_det_steady_state);
    i4 = 0;
    if numel(info) >= 4, i4 = info(4); end
    for i = 1:numel(x)
        fprintf(f, '%s,%s,%s,param,%.17g,"%s"\n', cname, dname, sname, x(i), bt0.name{i});
    end
    fprintf(f, '%s,%s,%s,info1,%.17g,""\n', cname, dname, sname, info(1));
    fprintf(f, '%s,%s,%s,info4,%.17g,""\n', cname, dname, sname, i4);
    fprintf(f, '%s,%s,%s,fval,%.17g,""\n', cname, dname, sname, fval);
    fprintf('POINT %s %s %s: info %d, info(4) %g, fval %.17g\n', cname, dname, sname, info(1), i4, fval);
catch e
    fprintf(f, '%s,%s,%s,error,NaN,"%s"\n', cname, dname, sname, clean(e.message));
    fprintf('POINT %s %s %s: error %s\n', cname, dname, sname, clean(e.message));
end
end

function noise(f, objective, cname, dname, sname, x, dataset_, dataset_info, o, M0, ep0, bt0, bounds, oo0)
% row 'move': how far a finite objective moves when every parameter p (M_.params and x) is replaced by
% p*(1 + 1e-13*s), s = +-1: the maximum over 4 runs, for the criterion of ../measured_noise.jl. The signs
% and the construction are those of ../local_fixes/make_trap_noise.m. NaN where a perturbed run fails.
call = @(x, M) objective(x, dataset_, dataset_info, o, M, ep0, bt0, bounds, oo0.dr, oo0.steady_state, ...
                         oo0.exo_steady_state, oo0.exo_det_steady_state);
[base, info] = call(x, M0);
if info(1) ~= 0, return, end
stream = RandStream('mt19937ar', 'Seed', 20261222);
np = numel(M0.params);
S = 2 * (rand(stream, np + numel(x), 4) > 0.5) - 1;
perturb = @(v, s) (v ~= 0) .* v .* (1 + 1e-13 * s) + (v == 0) .* (1e-13 * s);
delta = NaN(1, 4);
for r = 1:4
    Mp = M0;
    Mp.params = perturb(M0.params, S(1:np, r));
    [fval, info] = call(perturb(x, S(np+1:end, r)), Mp);
    if info(1) == 0, delta(r) = fval - base; end
end
fprintf(f, '%s,%s,%s,move_base,%.17g,""\n', cname, dname, sname, base);
fprintf(f, '%s,%s,%s,move,%.17g,""\n', cname, dname, sname, max(abs(delta), [], 'includenan'));
fprintf('NOISE %s %s %s: base %.17g, move %.3g\n', cname, dname, sname, base, max(abs(delta), [], 'includenan'));
end

function write_data(name, head, Y, outdir)
fd = fopen(name, 'w');
fprintf(fd, '%s\n', head);
fmt = [strjoin(repmat({'%.17g'}, 1, size(Y, 2)), ',') '\n'];
for t = 1:size(Y, 1)
    fprintf(fd, fmt, Y(t, :));
end
fclose(fd);
copyfile(name, fullfile(outdir, name));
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

function [dataset_, dataset_info, xparam1, hh, M0, options0, oo0, ep0, bt0, bounds] = estimation_init(datafile, nobs)
% dynare_estimation_init as the estimation command calls it (../covariance_checks/make_fixtures.m)
global M_ options_ oo_ estim_params_ bayestopt_
options_.datafile = datafile;
options_.first_obs = 1;
if ~isnan(nobs), options_.nobs = nobs; end
options_.mode_compute = 0;
if isempty(oo_.steady_state), oo_.steady_state = zeros(M_.endo_nbr, 1); end
if isempty(oo_.exo_steady_state), oo_.exo_steady_state = zeros(M_.exo_nbr, 1); end
[dataset_, dataset_info, xparam1, hh, M0, options0, oo0, ep0, bt0, bounds] = ...
    dynare_estimation_init({}, M_.fname, [], M_, options_, oo_, estim_params_, bayestopt_);
options0 = select_qz_criterium_value(options0);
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
