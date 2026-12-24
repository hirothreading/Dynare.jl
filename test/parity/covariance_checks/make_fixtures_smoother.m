% MATLAB Dynare 7.2 reference fixtures for the Kalman smoother where the forecast error variance F is not
% positive definite (matlab/kalman/DsgeSmoother.m, missing_DiffuseKalmanSmootherH1_Z.m,
% missing_DiffuseKalmanSmootherH3_Z.m). README.md describes the cases (cases_smoother.txt: one .mod file per
% case). Run it through run_matlab_smoother.sh. Uses MATLAB Dynare 7.2 routines only; no expected value is typed
% in here.
%
% Input: cc_data.csv (written by make_fixtures.m). Output (OUT_DIR): ccs_data_missing.csv, ccs_data_early.csv
% (cc_data.csv with observations blanked), ccs_diffuse.csv (60 periods simulated from cc_diffuse.inc, stoch_simul),
% ccs_diffuse_missing.csv (observations blanked: z and x first observed in period 3, without y and c), and
%   fixtures_smoother_info.csv  case,quantity,text : status (ok or error), message, univariate (1 if MATLAB
%                               says that it switches to the univariate smoother), error_flag (OccBin:
%                               oo_.occbin.smoother.error_flag), results (1: oo_.SmoothedVariables exists)
%   fixtures_smoother.csv       ragged rows, no header: case,object,variable,values (%.17g; one value per period
%                               unless stated)
%   fixtures_smoother_occbin_info.csv, fixtures_smoother_occbin.csv: the same for the OccBin smoother
%                               (cases_smoother_occbin.txt, NKM: matlab/+occbin/DSGE_smoother.m)
% PART = linear or occbin runs one of the two sets.
% Runs stock Dynare 7.2 (../_common/use_stock_dynare72.m).
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
addpath(pwd);
outdir = getenv('OUT_DIR');
assert(~isempty(outdir), 'OUT_DIR is not set');
global M_ options_ oo_ estim_params_ bayestopt_
t0 = tic;

%% data files
Y = readmatrix('cc_data.csv');
Ym = Y; Ym(3, 1) = NaN; Ym(10:12, 2) = NaN; Ym(20, :) = NaN; Ym(31, [1 3]) = NaN; Ym(60, 3) = NaN;
write_data('ccs_data_missing.csv', 'y,c,k', Ym, outdir);
Ye = Y; Ye(5:end, 1) = NaN;
write_data('ccs_data_early.csv', 'y,c,k', Ye, outdir);
write_mod('ccs_simul', {'@#include "cc_diffuse.inc"', 'varobs y c z x;', 'shocks;', 'var e; stderr 0.1;', 'var u; stderr 0.1;', ...
                        'var v; stderr 0.1;', 'var w; stderr 0.1;', 'end;', 'stoch_simul(order=1, periods=60, drop=0, irf=0, nograph, noprint);'});
fx('clear');
global M_ options_ oo_ estim_params_ bayestopt_ %#ok<REDEFGL>
dynare('ccs_simul', 'noclearall', 'nograph');
X = oo_.endo_simul(:, end-59:end)';
write_data('ccs_diffuse.csv', 'y,c,z,x', X, outdir);
Xm = X; Xm(1:2, 3:4) = NaN; Xm(3, 1:2) = NaN; Xm(15, 1) = NaN; Xm(16, :) = NaN; Xm(30, 2:3) = NaN;
write_data('ccs_diffuse_missing.csv', 'y,c,z,x', Xm, outdir);

%% the cases
sets = {'cases_smoother.txt', 'fixtures_smoother'; 'cases_smoother_occbin.txt', 'fixtures_smoother_occbin'};
if strcmp(getenv('PART'), 'linear'), sets = sets(1, :); elseif strcmp(getenv('PART'), 'occbin'), sets = sets(2, :); end
for iset = 1:size(sets, 1)
fi = fopen(fullfile(outdir, [sets{iset, 2} '_info.csv']), 'w');
fv = fopen(fullfile(outdir, [sets{iset, 2} '.csv']), 'w');
fx('header', fi, 'The smoother with a forecast error variance that is not positive definite (README.md): case,quantity,text.', 'make_fixtures_smoother.m', stock_status);
fx('header', fv, 'The smoother with a forecast error variance that is not positive definite (README.md), ragged rows without header: case,object,variable,values.', 'make_fixtures_smoother.m', stock_status);
fprintf(fi, 'case,quantity,text\n');
cases = read_cases(sets{iset, 1});
if ~isempty(getenv('ONLY')), cases = cases(ismember(cases(:, 1), strsplit(getenv('ONLY'), ',')), :); end
for ic = 1:size(cases, 1)
    c = cases{ic, 1};
    name = ['s_' c];
    write_mod(name, cases{ic, 2});
    fx('clear');
    global M_ options_ oo_ estim_params_ bayestopt_ %#ok<REDEFGL>
    status = 'ok'; msg = ''; t1 = tic;
    out = evalc('try, dynare(name, ''noclearall'', ''nograph''); catch e, status = ''error''; msg = e.message; end');
    fprintf(fi, '%s,status,"%s"\n%s,message,"%s"\n', c, status, c, clean(msg));
    fprintf(fi, '%s,univariate,"%d"\n', c, contains(out, 'Switching to univariate filter'));
    fprintf('CASE %s: %s %s (univariate %d)\n', c, status, clean(msg), contains(out, 'Switching to univariate filter'));
    fprintf('TIMING: %s %.1f s\n', c, toc(t1));
    if isfield(oo_, 'occbin') && isfield(oo_.occbin, 'smoother') && isfield(oo_.occbin.smoother, 'error_flag')
        fprintf(fi, '%s,error_flag,"%s"\n', c, strtrim(sprintf('%d ', oo_.occbin.smoother.error_flag)));
        fprintf('CASE %s: error_flag %s\n', c, strtrim(sprintf('%d ', oo_.occbin.smoother.error_flag)));
    end
    fprintf(fi, '%s,results,"%d"\n', c, isfield(oo_, 'SmoothedVariables'));
    if ~strcmp(status, 'ok') || ~isfield(oo_, 'SmoothedVariables'), continue, end
    endo = cellstr(M_.endo_names);
    for o = {'SmoothedVariables', 'UpdatedVariables', 'FilteredVariables', 'SmoothedShocks', 'SmoothedMeasurementErrors'}
        if ~isfield(oo_, o{1}), continue, end
        s = oo_.(o{1}); f = fieldnames(s);
        for i = 1:numel(f)
            row(fv, c, o{1}, f{i}, s.(f{i}));
        end
    end
    if isfield(oo_.Smoother, 'Init_State_Vector')
        row(fv, c, 'Smoother.Init_State_Vector', 'all', oo_.Smoother.Init_State_Vector);
    end
    if isfield(oo_, 'occbin') && isfield(oo_.occbin, 'smoother') && isfield(oo_.occbin.smoother, 'regime_history')
        for h = {'regime_history', 'realtime_regime_history'}
            if ~isfield(oo_.occbin.smoother, h{1}), continue, end
            rh = oo_.occbin.smoother.(h{1});
            row(fv, c, ['occbin.' h{1}], 'first_regime_then_last_start', [arrayfun(@(t) rh(t).regime(1), 1:numel(rh)), ...
                                                                         arrayfun(@(t) rh(t).regimestart(end), 1:numel(rh))]);
        end
    end
    if isfield(oo_, 'FilteredVariablesKStepAhead')
        K = oo_.FilteredVariablesKStepAhead;
        for i = 1:numel(endo), row(fv, c, 'FilteredVariablesKStepAhead.step3', endo{i}, K(3, i, :)); end
    end
    if isfield(oo_.Smoother, 'State_uncertainty')
        U = oo_.Smoother.State_uncertainty;
        for i = 1:numel(endo), for j = i:numel(endo), row(fv, c, 'Smoother.State_uncertainty', [endo{i} ':' endo{j}], U(i, j, :)); end, end
    end
    if options_.filter_covariance
        U = oo_.Smoother.Variance;
        for i = 1:numel(endo), for j = i:numel(endo), row(fv, c, 'Smoother.Variance', [endo{i} ':' endo{j}], U(i, j, :)); end, end
        U = oo_.FilteredVariablesKStepAheadVariances;
        for i = 1:numel(endo), for j = i:numel(endo), row(fv, c, 'FilteredVariablesKStepAheadVariances.step3', [endo{i} ':' endo{j}], U(3, i, j, :)); end, end
    end
    if options_.filter_decomposition
        U = oo_.FilteredVariablesShockDecomposition;
        for i = 1:numel(endo), for j = 1:M_.exo_nbr, row(fv, c, 'FilteredVariablesShockDecomposition.step2', [endo{i} ':' M_.exo_names{j}], U(2, i, j, :)); end, end
    end
end
fclose(fi); fclose(fv);
end
fprintf('TIMING: total %.1f s\n', toc(t0));

function row(f, c, object, name, v)
fx('row', f, sprintf('%s,%s,%s', c, object, name), v);
if ~isreal(v), fprintf('COMPLEX %s %s %s: largest imaginary part %g\n', c, object, name, max(abs(imag(v(:))))); end
end

function write_data(name, head, Y, outdir)
fd = fopen(name, 'w');
fprintf(fd, '%s\n', head);
fmt = [strjoin(repmat({'%.17g'}, 1, size(Y, 2)), ',') '\n'];
for t = 1:size(Y, 1), fprintf(fd, fmt, Y(t, :)); end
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

function write_mod(name, lines)
fm = fopen([name '.mod'], 'w');
fprintf(fm, '%s\n', lines{:});
fclose(fm);
end

function s = clean(s)
% one line, no double quotes; the Julia test cleans its messages the same way
s = strtrim(regexprep(strrep(s, '"', ''''), '\s+', ' '));
end
