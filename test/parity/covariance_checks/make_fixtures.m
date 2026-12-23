% MATLAB Dynare 7.2 reference fixtures for the checks of the covariance matrices of the shocks (Sigma_e)
% and of the measurement errors (H): check_model.m with check_consistency_covariances.m (stoch_simul), and
% check_bounds_and_definiteness_estimation.m (the objectives of the estimation: dsge_likelihood.m and
% +occbin/IVF_posterior.m). README.md describes the cases. Run it through run_matlab.sh. Uses MATLAB Dynare
% 7.2 routines only; no expected value is typed in here.
%
% Part a (calibrated cases, the small model cc_model.inc):
%   - cc_data.csv: 200 periods simulated from cc_model.inc with cc_data_shocks.inc (stoch_simul, periods =
%     300, drop = 100), the data of the estimation commands below;
%   - each case cc_<case>.inc with each command (stoch_simul, estimation with mode_compute = 0, calib_smoother,
%     perfect foresight): whether the run ends or stops, MATLAB's message, the last warning, and for
%     stoch_simul the theoretical variances oo_.var;
%   - each case at the initial values of its estimated_params block: dynare_estimation_init, then
%     dsge_likelihood (riccati_tol = -1): info(1), info(4) (0 where info is shorter), the objective;
%   - cc_current.mod (a variable that never appears in the current period): stoch_simul, the warning.
% Part b (estimated correlations): Smets and Wouters (2007) and NKM variants (sw_*.mod, nkm_*.mod):
%   dynare_estimation_init, then the objective of the estimation (dsge_likelihood with riccati_tol = -1, its
%   OccBin piecewise Kalman filter for nkm_*_pkf, occbin.IVF_posterior for nkm_corr_ivf) at several points:
%   info(1), info(4) (0 where info is shorter), the objective, the log prior.
%
% Output (OUT_DIR): cc_data.csv, fixtures_calibrated.csv (case,command,quantity,name,name2,value,text),
% fixtures_points.csv (variant,point,quantity,name,value). %.17g.
% Runs stock Dynare 7.2 (../_common/use_stock_dynare72.m: the .orig-72 copies of the locally patched files
% of the install, PORTING_STATUS.md, "Local patches in the Dynare 7.2 installs"); the status text goes
% into the header of each fixture.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
addpath(pwd);
outdir = getenv('OUT_DIR');
assert(~isempty(outdir), 'OUT_DIR is not set');
global M_ options_ oo_ estim_params_ bayestopt_
t_total = tic;
header = sprintf('# Dynare %s, MATLAB %s, %s, %s\n# Dynare files: %s\n', dynare_version(), version, computer, ...
                 char(datetime('today', 'Format', 'yyyy-MM-dd')), stock_status);

part = getenv('PART');   % 'a', 'b' or empty (both)
if ~strcmp(part, 'b')
%% part a: the data
write_mod('cc_data', {'@#include "cc_model.inc"', '@#include "cc_data_shocks.inc"', ...
                      'stoch_simul(order=1, periods=300, drop=100, irf=0, nograph, noprint);'});
clear_globals();
global M_ options_ oo_ estim_params_ bayestopt_ %#ok<REDEFGL>
dynare('cc_data', 'noclearall', 'nograph');
Y = oo_.endo_simul(:, end-199:end)';
fd = fopen(fullfile(outdir, 'cc_data.csv'), 'w');
fprintf(fd, 'y,c,k\n');
fprintf(fd, '%.17g,%.17g,%.17g\n', Y');
fclose(fd);
copyfile(fullfile(outdir, 'cc_data.csv'), fullfile(pwd, 'cc_data.csv'));

%% part a: the calibrated cases
f = fopen(fullfile(outdir, 'fixtures_calibrated.csv'), 'w');
fprintf(f, '# Covariance checks, calibrated cases (test/parity/covariance_checks/README.md): written by make_fixtures.m\n');
fprintf(f, '%s', header);
fprintf(f, 'case,command,quantity,name,name2,value,text\n');
cases = {'cc_ok', 'cc_negvar', 'cc_cov', 'cc_me_negvar', 'cc_me_cov', 'cc_ow', 'cc_ow_me', 'cc_indef', ...
         'cc_indef_me', 'cc_est_corr', 'cc_est_corr_me'};
commands = {'stoch_simul', 'stoch_simul(order=1, irf=0, nograph, noprint);';
            'estimation', 'estimation(datafile=''cc_data.csv'', mode_compute=0, mh_replic=0, nograph, plot_priors=0);';
            'calib_smoother', 'calib_smoother(datafile=''cc_data.csv'');';
            'perfect_foresight', 'perfect_foresight_setup(periods=10); perfect_foresight_solver;'};
for ic = 1:numel(cases)
    cname = cases{ic};
    % the objective at the initial values of estimated_params
    name = sprintf('%s_init', cname);
    write_mod(name, {'@#include "cc_model.inc"', sprintf('@#include "%s.inc"', cname)});
    clear_globals();
    global M_ options_ oo_ estim_params_ bayestopt_ %#ok<REDEFGL>
    dynare(name, 'noclearall', 'nograph');
    try
        [dataset_, dataset_info, xparam1, ~, M0, options0, oo0, ep0, bt0, bounds] = estimation_init('cc_data.csv', NaN);
        options0.riccati_tol = -1;
        [fval, info] = dsge_likelihood(xparam1, dataset_, dataset_info, options0, M0, ep0, bt0, bounds, ...
                                       oo0.dr, oo0.steady_state, oo0.exo_steady_state, oo0.exo_det_steady_state);
        crow(f, cname, 'objective', 'status', '', '', NaN, 'ok');
        for i = 1:numel(xparam1)
            crow(f, cname, 'objective', 'param', bt0.name{i}, '', xparam1(i), '');
        end
        crow(f, cname, 'objective', 'info1', '', '', info(1), '');
        crow(f, cname, 'objective', 'info4', '', '', info4(info), '');
        crow(f, cname, 'objective', 'fval', '', '', fval, '');
        fprintf('OBJECTIVE %s: info %d, info4(info) %.17g, fval %.17g\n', cname, info(1), info4(info), fval);
    catch e
        crow(f, cname, 'objective', 'status', '', '', NaN, 'error');
        crow(f, cname, 'objective', 'message', '', '', NaN, clean(e.message));
        fprintf('OBJECTIVE %s: error %s\n', cname, getReport(e, 'extended', 'hyperlinks', 'off'));
    end
    for k = 1:size(commands, 1)
        name = sprintf('%s_%s', cname, commands{k, 1});
        write_mod(name, {'@#include "cc_model.inc"', sprintf('@#include "%s.inc"', cname), commands{k, 2}});
        clear_globals();
        global M_ options_ oo_ estim_params_ bayestopt_ %#ok<REDEFGL>
        [status, msg, warn] = run_dynare(name);
        crow(f, cname, commands{k, 1}, 'command', '', '', NaN, commands{k, 2});
        crow(f, cname, commands{k, 1}, 'status', '', '', NaN, status);
        crow(f, cname, commands{k, 1}, 'message', '', '', NaN, msg);
        crow(f, cname, commands{k, 1}, 'warning', '', '', NaN, warn);
        if strcmp(commands{k, 1}, 'stoch_simul') && strcmp(status, 'ok') && isfield(oo_, 'var') && ~isempty(oo_.var)
            for i = 1:M_.orig_endo_nbr
                for j = 1:M_.orig_endo_nbr
                    crow(f, cname, commands{k, 1}, 'var', M_.endo_names{i}, M_.endo_names{j}, oo_.var(i, j), '');
                end
            end
        end
        fprintf('CASE %s %s: %s %s\n', cname, commands{k, 1}, status, msg);
    end
end
% a variable that never appears in the current period
clear_globals();
global M_ options_ oo_ estim_params_ bayestopt_ %#ok<REDEFGL>
[status, msg, warn] = run_dynare('cc_current');
crow(f, 'cc_current', 'stoch_simul', 'status', '', '', NaN, status);
crow(f, 'cc_current', 'stoch_simul', 'message', '', '', NaN, msg);
crow(f, 'cc_current', 'stoch_simul', 'warning', '', '', NaN, warn);
fprintf('CASE cc_current: %s %s | warning %s\n', status, msg, warn);
fclose(f);
end

if ~strcmp(part, 'a')
%% part b: the objective at points with estimated correlations
f = fopen(fullfile(outdir, 'fixtures_points.csv'), 'w');
fprintf(f, '# Covariance checks, the objective of the estimation (test/parity/covariance_checks/README.md): written by make_fixtures.m\n');
fprintf(f, '%s', header);
fprintf(f, 'variant,point,quantity,name,value\n');
% variant, datafile, nobs (NaN: all), objective ('dsge' or 'ivf'), points: {name, group, values}; group:
% 'corrx' (the estimated correlations of the shocks), 'corrn' (of the measurement errors), 'stderr:<shock>',
% several groups in one point separated in a cell
mild = [0.5 0.5 0.3];
indef = [0.9 0.9 -0.9];
outside = [0.995 0.9 -0.9];   % the first above its upper bound (0.99)
variants = {
    'sw_corr', 'usmodel_data.csv', NaN, 'dsge', {'mild', {'corrx', mild}; 'indefinite', {'corrx', indef}; 'outside', {'corrx', outside}};
    'sw_me', 'usmodel_data.csv', NaN, 'dsge', {'mild', {'corrn', mild}; 'indefinite', {'corrn', indef}; 'outside', {'corrn', outside}};
    'sw_both', 'usmodel_data.csv', NaN, 'dsge', {'shocks_indefinite', {'corrx', indef}; 'me_indefinite', {'corrn', indef}; ...
                                                  'both_indefinite', {'corrx', indef, 'corrn', indef}};
    'sw_zero', 'usmodel_data.csv', NaN, 'dsge', {'corr_08', {'corrx', 0.8}; 'corr_m08', {'corrx', -0.8}};
    'sw_calcov', 'usmodel_data.csv', NaN, 'dsge', {'small_sd', {'stderr:ea', 0.05, 'stderr:ew', 0.05}; ...
                                                    'small_sd_corr', {'stderr:ea', 0.05, 'stderr:ew', 0.05, 'corrx', 0.5}};
    'nkm_corr_pkf', 'nkm_data.csv', 120, 'dsge', {'mild', {'corrx', [0.3 0.2 -0.1]}; 'indefinite', {'corrx', indef}; 'outside', {'corrx', outside}};
    'nkm_corr_ivf', 'nkm_data.csv', 120, 'ivf', {'mild', {'corrx', [0.3 0.2 -0.1]}; 'indefinite', {'corrx', indef}; 'outside', {'corrx', outside}};
    'nkm_me_pkf', 'nkm_data.csv', 120, 'dsge', {'mild', {'corrn', [0.3 0.2 -0.1]}; 'indefinite', {'corrn', indef}}};
for iv = 1:size(variants, 1)
    vname = variants{iv, 1};
    t0 = tic;
    clear_globals();
    global M_ options_ oo_ estim_params_ bayestopt_ %#ok<REDEFGL>
    dynare(vname, 'noclearall', 'nograph');
    [dataset_, dataset_info, xparam1, ~, M0, options0, oo0, ep0, bt0, bounds] = estimation_init(variants{iv, 2}, variants{iv, 3});
    options0.riccati_tol = -1;
    names = bt0.name(:);
    np = numel(names);
    pts = [{'prior_mean', {}; 'initial', {}}; variants{iv, 5}];
    for ip = 1:size(pts, 1)
        pname = pts{ip, 1};
        if strcmp(pname, 'prior_mean')
            x = bt0.p1(:);
        else
            x = xparam1(:);
        end
        spec = pts{ip, 2};
        for s = 1:2:numel(spec)
            g = spec{s};
            v = spec{s+1};
            if strcmp(g, 'corrx')
                pos = ep0.nvx + ep0.nvn + (1:ep0.ncx);
            elseif strcmp(g, 'corrn')
                pos = ep0.nvx + ep0.nvn + ep0.ncx + (1:ep0.ncn);
            else
                shock = g(numel('stderr:')+1:end);
                pos = find(ep0.var_exo(:, 1) == find(strcmp(M_.exo_names, shock)));
            end
            assert(numel(pos) == numel(v), '%s %s: %d values for %d parameters', vname, pname, numel(v), numel(pos));
            x(pos) = v(:);
        end
        for i = 1:np
            prow(f, vname, pname, 'param', names{i}, x(i));
        end
        if strcmp(variants{iv, 4}, 'ivf')
            [fval, info] = occbin.IVF_posterior(x, dataset_, dataset_info, options0, M0, ep0, bt0, bounds, ...
                                                oo0.dr, oo0.steady_state, oo0.exo_steady_state, oo0.exo_det_steady_state);
        else
            [fval, info] = dsge_likelihood(x, dataset_, dataset_info, options0, M0, ep0, bt0, bounds, ...
                                           oo0.dr, oo0.steady_state, oo0.exo_steady_state, oo0.exo_det_steady_state);
        end
        lprior = priordens(x, bt0.pshape, bt0.p6, bt0.p7, bt0.p3, bt0.p4);
        prow(f, vname, pname, 'info1', '', info(1));
        prow(f, vname, pname, 'info4', '', info4(info));
        prow(f, vname, pname, 'fval', '', fval);
        prow(f, vname, pname, 'logprior', '', lprior);
        fprintf('POINT %s %s: info %d, info4(info) %.17g, fval %.17g\n', vname, pname, info(1), info4(info), fval);
    end
    fprintf('TIMING: %s %.1f s\n', vname, toc(t0));
end
fclose(f);
end
fprintf('TIMING: total %.1f s\n', toc(t_total));

function [dataset_, dataset_info, xparam1, hh, M0, options0, oo0, ep0, bt0, bounds] = estimation_init(datafile, nobs)
% dynare_estimation_init as the estimation command calls it (../priors_shocks/make_fixtures.m)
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

function v = info4(info)
% info(4), the penalty (dsge_likelihood returns a shorter info where it has none: 0)
if numel(info) >= 4
    v = info(4);
else
    v = 0;
end
end

function [status, msg, warn] = run_dynare(name)
lastwarn('');
try
    dynare(name, 'noclearall', 'nograph');
    status = 'ok';
    msg = '';
catch e
    status = 'error';
    msg = clean(e.message);
end
warn = clean(lastwarn());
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
% one line, no double quotes (the CSV text field); the Julia test cleans its messages the same way
s = strtrim(regexprep(strrep(s, '"', ''''), '\s+', ' '));
end

function crow(f, c, command, quantity, name, name2, value, text)
fprintf(f, '%s,%s,%s,"%s","%s",%.17g,"%s"\n', c, command, quantity, name, name2, value, clean(text));
end

function prow(f, variant, point, quantity, name, value)
fprintf(f, '%s,%s,%s,"%s",%.17g\n', variant, point, quantity, name, value);
end
