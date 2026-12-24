% MATLAB Dynare 7.2 reference fixtures for the diffuse Kalman smoother in diffuse periods where no nonstationary
% variable is observed (Finf = 0) and with a unit root that is not observed (matlab/kalman/DsgeSmoother.m,
% missing_DiffuseKalmanSmootherH1_Z.m, missing_DiffuseKalmanSmootherH3_Z.m). README.md, "The diffuse smoother", and
% cases_smoother_diffuse.txt describe the cases. Each runs twice: <case> with the default kalman_algo (3, the
% multivariate smoother H1_Z, or the univariate one after code 420 or 421) and <case>_ka4 with kalman_algo = 4 (the
% univariate smoother H3_Z). Run it through run_matlab_smoother_diffuse.sh. Uses MATLAB Dynare 7.2 routines only;
% no expected value is typed in here.
%
% Input: ccs_diffuse.csv, ccs_diffuse_missing.csv (written by make_fixtures_smoother.m). Output (OUT_DIR):
% ccsd_gaps.csv (ccs_diffuse.csv with observations blanked), ccsd_sum.csv (y, c, s = z + x), and
%   fixtures_smoother_diffuse_info.csv  case,quantity,text : status, message, univariate (1 if MATLAB says that it
%                                       switches to the univariate smoother), logpost (estimation: the log posterior
%                                       kernel at the initial value rho, dsge_likelihood)
%   fixtures_smoother_diffuse.csv       ragged rows, no header: case,object,variable,values (%.17g; one per period)
% options_.smoothed_state_uncertainty is set before the smoother (calib_smoother has no such option), for the
% variances of the smoothed variables; it changes no other result.
% Runs stock Dynare 7.2 (../_common/use_stock_dynare72.m).
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
addpath(pwd);
outdir = getenv('OUT_DIR');
assert(~isempty(outdir), 'OUT_DIR is not set');
global M_ options_ oo_ estim_params_ bayestopt_
t0 = tic;

%% data files
X = readmatrix('ccs_diffuse.csv');
Xg = X; Xg(1, :) = NaN; Xg(2, 3:4) = NaN; Xg(3, [1 2 4]) = NaN; Xg(4, 3:4) = NaN; Xg(5, 1:3) = NaN; Xg(20, 2) = NaN; Xg(25, :) = NaN;
write_data('ccsd_gaps.csv', 'y,c,z,x', Xg, outdir);
write_data('ccsd_sum.csv', 'y,c,s', [X(:, 1:2), X(:, 3) + X(:, 4)], outdir);

fi = fopen(fullfile(outdir, 'fixtures_smoother_diffuse_info.csv'), 'w');
fv = fopen(fullfile(outdir, 'fixtures_smoother_diffuse.csv'), 'w');
fx('header', fi, 'The diffuse smoother with Finf = 0 or an unobserved unit root (README.md): case,quantity,text.', 'make_fixtures_smoother_diffuse.m', stock_status);
fx('header', fv, 'The diffuse smoother with Finf = 0 or an unobserved unit root (README.md), ragged rows without header: case,object,variable,values.', 'make_fixtures_smoother_diffuse.m', stock_status);
fprintf(fi, 'case,quantity,text\n');
cases = read_cases('cases_smoother_diffuse.txt');
if ~isempty(getenv('ONLY')), cases = cases(ismember(cases(:, 1), strsplit(getenv('ONLY'), ',')), :); end
for ic = 1:size(cases, 1)
for ka = [3 4]
    c = cases{ic, 1};
    lines = cases{ic, 2};
    if ka == 4
        c = [c '_ka4'];
        lines = strrep(lines, 'diffuse_filter)', 'diffuse_filter, kalman_algo=4)');
    end
    assert(contains(lines{end}, 'diffuse_filter'));
    % (with kalman_algo = 4 and correlated measurement errors store_smoother_results.m stops: DsgeSmoother.m doesn't
    % take the measurement errors out of state_uncertainty0)
    uncertainty = ~(ka == 4 && any(startsWith(lines, 'corr ')));
    if uncertainty, lines = [lines(1:end-1), {'options_.smoothed_state_uncertainty = true;'}, lines(end)]; end
    name = ['s_' c];
    write_mod(name, lines);
    fx('clear');
    global M_ options_ oo_ estim_params_ bayestopt_ %#ok<REDEFGL>
    status = 'ok'; msg = ''; t1 = tic;
    out = evalc('try, dynare(name, ''noclearall'', ''nograph''); catch e, status = ''error''; msg = e.message; end');
    univariate = contains(out, 'Switching to univariate filter');
    fprintf(fi, '%s,status,"%s"\n%s,message,"%s"\n%s,univariate,"%d"\n', c, status, c, clean(msg), c, univariate);
    fprintf('CASE %s: %s %s (univariate %d)\n', c, status, clean(msg), univariate);
    fprintf('TIMING: %s %.1f s\n', c, toc(t1));
    if ~strcmp(status, 'ok'), continue, end
    if ~isempty(estim_params_)
        % the objective of the estimation command at the initial values
        [dataset_, dataset_info, xparam1, ~, M0, options0, oo0, ep0, bt0, bounds] = ...
            dynare_estimation_init({}, M_.fname, [], M_, options_, oo_, estim_params_, bayestopt_);
        options0 = select_qz_criterium_value(options0);
        [fval, info] = dsge_likelihood(xparam1, dataset_, dataset_info, options0, M0, ep0, bt0, bounds, ...
                                       oo0.dr, oo0.steady_state, oo0.exo_steady_state, oo0.exo_det_steady_state);
        assert(info(1) == 0);
        fprintf(fi, '%s,rho,"%.17g"\n%s,logpost,"%.17g"\n', c, xparam1, c, -fval);
    end
    endo = cellstr(M_.endo_names);
    for o = {'SmoothedVariables', 'UpdatedVariables', 'FilteredVariables', 'SmoothedShocks', 'SmoothedMeasurementErrors'}
        if ~isfield(oo_, o{1}), continue, end
        s = oo_.(o{1}); f = fieldnames(s);
        for i = 1:numel(f)
            row(fv, c, o{1}, f{i}, s.(f{i}));
        end
    end
    row(fv, c, 'Smoother.Init_State_Vector', 'all', oo_.Smoother.Init_State_Vector);
    if uncertainty, U = oo_.Smoother.State_uncertainty; for i = 1:numel(endo), for j = i:numel(endo), row(fv, c, 'Smoother.State_uncertainty', [endo{i} ':' endo{j}], U(i, j, :)); end, end, end
    if isfield(oo_, 'FilteredVariablesKStepAhead') && size(oo_.FilteredVariablesKStepAhead, 1) >= 3
        K = oo_.FilteredVariablesKStepAhead;
        for i = 1:numel(endo), row(fv, c, 'FilteredVariablesKStepAhead.step3', endo{i}, K(3, i, :)); end
    end
end
end
fclose(fi); fclose(fv);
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
