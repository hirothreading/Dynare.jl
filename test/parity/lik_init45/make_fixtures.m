% Fixtures of test/parity/lik_init45 (README.md): lik_init = 4 and 5 in the likelihood, the OccBin likelihoods and the
% smoothers. Run it through run_matlab.sh. Stock MATLAB Dynare 7.2 (../_common/use_stock_dynare72.m); no expected value is
% typed in here. PART = a, b, c or empty (all).
%
% kalman_steady_state: the mex file of the macOS arm64 package of Dynare 7.2 can't be loaded (symbol sb02od_ of SLICOT not
% found). This script records whether it loads (row mex,loads) and its error. Two kinds of runs with lik_init = 4:
%   'lik4', cases 'mex': Dynare as installed;
%   'lik4s', cases 'substitute': NOT Dynare's own solver. A file kalman_steady_state.m in the current folder takes the
%     place of the mex file: it iterates the variance recursion of the Kalman filter to its fixed point (write_substitute
%     below). Everything else (T, R, Q, the filters, the smoothers) is stock Dynare.
%
% Output (OUT_DIR): fixtures_info.csv   part,case,quantity,text ; fixtures_values.csv   ragged rows, no header:
%   part,case,object,values (%.17g). Quantities and objects: README.md.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
addpath(pwd);
outdir = getenv('OUT_DIR');
assert(~isempty(outdir), 'OUT_DIR is not set');
part = getenv('PART');
global M_ options_ oo_ estim_params_ bayestopt_
fi = fopen(fullfile(outdir, 'fixtures_info.csv'), 'w');
fv = fopen(fullfile(outdir, 'fixtures_values.csv'), 'w');
fx('header', fi, 'lik_init = 4 and 5 (README.md): part,case,quantity,text.', 'make_fixtures.m', stock_status);
fx('header', fv, 'lik_init = 4 and 5 (README.md), ragged rows without header: part,case,object,values.', 'make_fixtures.m', stock_status);
fprintf(fi, 'part,case,quantity,text\n');
loads = 1; msg = '';
try
    P_ = kalman_steady_state(0.5, 1, 1); %#ok<NASGU>   (the mex file wants one output argument)
catch e
    loads = 0; msg = clean(e.message);
end
fprintf(fi, 'mex,mex,loads,"%d"\nmex,mex,message,"%s"\n', loads, msg);
fprintf('CASE mex: loads %d %s\n', loads, msg);

% setting: kalman_algo, lik_init, presample, use_univariate_filters_if_singularity_is_detected, substitute
S = struct('default', {{0, 1, 0, 1, 0}}, 'lik4', {{0, 4, 0, 1, 0}}, 'lik4_ka2', {{2, 4, 0, 1, 0}}, 'lik4_nouni', {{0, 4, 0, 0, 0}}, ...
           'lik4s', {{0, 4, 0, 1, 1}}, 'lik4s_ka2', {{2, 4, 0, 1, 1}}, 'lik4s_pre4', {{0, 4, 4, 1, 1}}, 'lik5', {{0, 5, 0, 1, 0}}, ...
           'lik5_ka2', {{2, 5, 0, 1, 0}}, 'lik5_pre4', {{0, 5, 4, 1, 0}}, 'lik5_nouni', {{0, 5, 0, 0, 0}});

%% part a: the linear likelihood
if isempty(part) || contains(part, 'a')
    cases = read_cases('cases_likelihood.txt');
    for ic = 1:size(cases, 1)
        [name, datafile, first_obs, settings] = deal(cases{ic, 1}{:});
        substitute(false);
        write_mod(['a_' name], cases{ic, 2});
        clear_globals();
        global M_ options_ oo_ estim_params_ bayestopt_ %#ok<REDEFGL>
        evalc('dynare([''a_'' name], ''noclearall'', ''nograph'')');
        [~, ~, d] = estimation_init(datafile, str2double(first_obs), S.lik5);
        points = linear_points(d.bt);
        write_points(fi, fv, 'a', name, d.bt, points);
        for s = strsplit(settings, ' ')
            evaluate(fi, fv, 'a', name, s{1}, S.(s{1}), datafile, str2double(first_obs), 'linear', points);
        end
    end
end

%% part b: the OccBin likelihoods (lik4 and lik5 on NKM: fixtures of ../occbin_filter_options)
if isempty(part) || contains(part, 'b')
    setups = struct('pkf', 'likelihood_piecewise_kalman_filter', 'ivf', 'likelihood_inversion_filter');
    me = {'shocks;', 'var pi; stderr 0.001;', 'var ylev; stderr 0.002;', 'end;'};
    models = {'nkm', 'NKM_common.inc', {}, {'nkm_data.csv', 'nkm_data_missing_ivf.csv'}, {'lik4s'}, {'pkf', 'ivf'}; ...
              'nkmmissing', 'NKM_common.inc', {}, {'nkm_data_missing_ivf.csv'}, {'lik5', 'lik4'}, {'pkf'}; ...
              'rw', 'nkm_rw.inc', {}, {'occopt_rw_full.csv', 'occopt_rw_late.csv', 'occopt_rw_start.csv'}, {'lik4', 'lik4s', 'lik5'}, {'pkf', 'ivf'}; ...
              'rwme', 'nkm_rw.inc', me, {'occopt_rw_full.csv'}, {'lik4', 'lik4s', 'lik5', 'lik5_pre4'}, {'pkf'}};
    mfp = readtable('nkm_mode_file_point.csv', 'TextType', 'string');
    fm = readtable('fixtures_mode.csv', 'CommentStyle', '#', 'TextType', 'string');
    fm = fm(fm.point == "newrat_end" & fm.quantity == "param", :);
    scan = readtable('pkf_branch_scan.csv', 'CommentStyle', '#');
    for im = 1:size(models, 1)
        for filter = models{im, 6}
            name = sprintf('%s_%s', models{im, 1}, filter{1});
            substitute(false);
            write_mod(['b_' name], [{sprintf('@#include "%s"', models{im, 2})}, models{im, 3}, {sprintf('occbin_setup(%s);', setups.(filter{1}))}]);
            clear_globals();
            global M_ options_ oo_ estim_params_ bayestopt_ %#ok<REDEFGL>
            evalc('dynare([''b_'' name], ''noclearall'', ''nograph'')');
            [~, ~, d] = estimation_init(models{im, 4}{1}, 1, S.lik5);
            names = d.bt.name(:);
            assert(isequal(string(names), mfp.name) && isequal(string(names), fm.name), 'parameter order');
            points = {'prior_mean', d.bt.p1; 'mode_file_point', mfp.value; 'matlab_mode', fm.value};
            for k = [2 5]
                points(end+1, :) = {sprintf('draw_%d', k), cellfun(@(n) scan.(n)(scan.draw == k), names)}; %#ok<SAGROW>
            end
            x = points{1, 2}; x(strcmp(names, 'phipi')) = 0.5;
            points(end+1, :) = {'bk', x}; %#ok<SAGROW>
            write_points(fi, fv, 'b', name, d.bt, points);
            for data = models{im, 4}
                for s = models{im, 5}
                    evaluate(fi, fv, 'b', name, s{1}, S.(s{1}), data{1}, 1, filter{1}, points);
                end
            end
        end
    end
end

%% part c: the smoothers
if isempty(part) || contains(part, 'c')
    cases = read_cases('cases_smoother.txt');
    if ~isempty(getenv('ONLY')), cases = cases(ismember(cellfun(@(c) c{1}, cases(:, 1), 'UniformOutput', false), strsplit(getenv('ONLY'), ',')), :); end
    swvars = {'y', 'c', 'inve', 'kp', 'pinf', 'r', 'w', 'lab', 'a', 'b', 'g', 'dy', 'labobs'};
    for ic = 1:size(cases, 1)
        [name, kind] = deal(cases{ic, 1}{:});
        write_mod(['c_' name], cases{ic, 2});
        clear_globals();
        substitute(strcmp(kind, 'substitute'));
        global M_ options_ oo_ estim_params_ bayestopt_ %#ok<REDEFGL>
        status = 'ok'; msg = '';
        out = evalc('try, dynare([''c_'' name], ''noclearall'', ''nograph''); catch e, status = ''error''; msg = e.message; end');
        fprintf(fi, 'c,%s,kind,"%s"\nc,%s,status,"%s"\nc,%s,message,"%s"\nc,%s,switched_to_1,"%d"\n', name, kind, name, status, name, clean(msg), ...
                name, contains(out, 'so I switch to lik_init=1'));
        fprintf('CASE c %s: %s %s\n', name, status, clean(msg));
        if ~strcmp(status, 'ok'), continue, end
        for o = {'SmoothedVariables', 'UpdatedVariables', 'SmoothedShocks', 'SmoothedMeasurementErrors'}
            if ~isfield(oo_, o{1}), continue, end
            f = fieldnames(oo_.(o{1}));
            if startsWith(name, 'sw') && ~strcmp(o{1}, 'SmoothedShocks'), f = intersect(f, swvars); end
            for i = 1:numel(f), fx('row', fv, sprintf('c,%s,%s:%s', name, o{1}, f{i}), oo_.(o{1}).(f{i})); end
        end
        if isfield(oo_, 'Smoother') && isfield(oo_.Smoother, 'State_uncertainty') && ~isempty(oo_.Smoother.State_uncertainty)
            U = oo_.Smoother.State_uncertainty;
            for i = 1:M_.endo_nbr, fx('row', fv, sprintf('c,%s,variance:%s', name, M_.endo_names{i}), U(i, i, :)); end
        end
        if isfield(oo_, 'FilteredVariablesKStepAhead') && ~startsWith(name, 'sw')
            F = oo_.FilteredVariablesKStepAhead; k = size(F, 1);
            for i = 1:M_.endo_nbr, fx('row', fv, sprintf('c,%s,filtered%d:%s', name, options_.filter_step_ahead(k), M_.endo_names{i}), F(k, i, :)); end
        end
        if options_.occbin.smoother.status && isfield(oo_.occbin.smoother, 'regime_history')
            r = oo_.occbin.smoother.regime_history;
            if isfield(r, 'regime')
                fprintf(fi, 'c,%s,regimes,"%s"\n', name, strjoin(arrayfun(@(q) sprintf('%s/%s', strtrim(sprintf('%d ', q.regime)), strtrim(sprintf('%d ', q.regimestart))), r(:)', 'UniformOutput', false), ';'));
            end
        end
        if startsWith(name, 'rw') && contains(name, '_pkf_5')
            % the variances of the smoother with an initial variance of 10: how far they move in 4 runs with all parameters
            % perturbed (last: these runs replace M_, options_ and oo_)
            W = variance_noise(name, cases{ic, 2}, U);
            names = cellstr(M_.endo_names);
            for i = 1:numel(names), fx('row', fv, sprintf('c,%s,variance_move:%s', name, names{i}), W(i, :)); end
        end
    end
    substitute(false);
end
fclose(fi); fclose(fv);
fprintf('make_fixtures: done\n');

function points = linear_points(bt)
% prior mean, two points drawn (recorded seed) around it, or around the saved mode for Smets and Wouters (2007), and that
% mode; for the trend model also gamma = 0.5
stream = RandStream('mt19937ar', 'Seed', 20261224);
sd = bt.p2; sd(~isfinite(sd)) = 0.3 * abs(bt.p1(~isfinite(sd)));
points = {'prior_mean', bt.p1};
centre = bt.p1; width = 0.5;
if numel(bt.name) == 36
    m = load('usmodel_mode.mat');
    centre = m.xparam1(:); width = 0.1;
    points(end+1, :) = {'mode', centre};
end
for k = 1:2
    x = centre + width * sd .* (2 * rand(stream, numel(sd), 1) - 1);
    points(end+1, :) = {sprintf('draw_%d', k), x}; %#ok<AGROW>
end
if any(strcmp(bt.name, 'gamma'))
    x = bt.p1; x(strcmp(bt.name, 'gamma')) = 0.5;
    points(end+1, :) = {'gamma_half', x};
end
end

function write_points(fi, fv, part, name, bt, points)
fprintf(fi, '%s,%s,parameters,"%s"\n', part, name, strjoin(bt.name(:)', ';'));
for ip = 1:size(points, 1), fx('row', fv, sprintf('%s,%s,point:%s', part, name, points{ip, 1}), points{ip, 2}); end
end

function evaluate(fi, fv, part, name, sname, s, datafile, first_obs, filter, points)
% the objective at each point: info(1), info(4), fval, the terms of each period (DLIK) and, at the prior mean, Pstar
substitute(s{5});
[ok, msg, d] = estimation_init(datafile, first_obs, s);
[~, data] = fileparts(datafile);
assert(ok, 'estimation_init %s %s: %s', name, sname, msg);
for ip = 1:size(points, 1)
    tag = sprintf('%s/%s/%s', sname, data, points{ip, 1});
    a = {points{ip, 2}, d.dataset_, d.dataset_info, d.o, d.M, d.ep, d.bt, d.bounds, d.oo.dr, d.oo.steady_state, d.oo.exo_steady_state, d.oo.exo_det_steady_state};
    dlik = []; info = 0; fval = NaN; msg = '';
    if strcmp(filter, 'ivf')
        out = evalc('try, [fval, info] = occbin.IVF_posterior(a{:}); catch e, msg = clean(e.message); end');
    else
        out = evalc('try, [fval, info, ~, dlik] = dsge_likelihood(a{:}); catch e, msg = clean(e.message); end');
    end
    switched = contains(out, 'so I switch to lik_init=1');
    assert(~(s{5} && switched), 'the substitute of the Riccati solver failed: %s', out);
    fprintf('POINT %s %s %s: info %d fval %.17g %s\n', part, name, tag, info(1), fval, msg);
    if ~isempty(msg)
        fprintf(fi, '%s,%s,error:%s,"%s"\n', part, name, tag, msg);
        continue
    end
    info4 = 0; if numel(info) >= 4, info4 = info(4); end
    fprintf(fi, '%s,%s,switched_to_1:%s,"%d"\n', part, name, tag, switched);
    fx('row', fv, sprintf('%s,%s,objective:%s', part, name, tag), [info(1), info4, fval]);
    if zero_variance(part, name, sname)
        [flips, lo, hi] = nan_noise(a);
        fx('row', fv, sprintf('%s,%s,nan_noise:%s', part, name, tag), [flips, lo, hi]);
        fprintf('NOISE %s %s: info 45 changes in %d of 4 perturbed runs, values from %.17g to %.17g\n', name, tag, flips, lo, hi);
    end
    if strcmp(part, 'a') && startsWith(sname, 'lik4') && ~s{5} && info(1) == 0
        % Dynare's solver: in how many of the 4 perturbed runs it switches to lik_init = 1 when the base run doesn't, or the reverse
        [flips, lo, hi] = switch_noise(a, switched);
        fx('row', fv, sprintf('%s,%s,switch_noise:%s', part, name, tag), [flips, lo, hi]);
        fprintf('NOISE %s %s: the switch to lik_init = 1 (base run: %d) changes in %d of 4 perturbed runs, values from %.17g to %.17g\n', ...
                name, tag, switched, flips, lo, hi);
    end
    % the piecewise filter from the solution of the Riccati equation (Dynare's solver or the substitute): MATLAB's movement
    if strcmp(part, 'b') && ismember(sname, {'lik4', 'lik4s'}) && ~strcmp(filter, 'ivf') && info(1) == 0
        [move, dmove] = noise(a, fval, dlik(2:end));
        fx('row', fv, sprintf('%s,%s,move:%s', part, name, tag), move);
        fx('row', fv, sprintf('%s,%s,dlik_move:%s', part, name, tag), dmove);
    end
    if info(1) == 0 && ~isempty(dlik), fx('row', fv, sprintf('%s,%s,dlik:%s', part, name, tag), dlik(2:end)); end
    if ip == 1 && s{2} >= 4 && ~strcmp(filter, 'ivf') && info(1) == 0 && ismember(sname, {'lik4', 'lik4s', 'lik5'})
        [P, states, check] = initial_variance(points{1, 2}, d, filter, fval);
        fprintf(fi, '%s,%s,states:%s,"%s"\n%s,%s,filter_check:%s,"%.3g"\n', part, name, tag, strjoin(states, ';'), part, name, tag, check);
        for i = 1:numel(states), fx('row', fv, sprintf('%s,%s,Pstar:%s:%s', part, name, tag, states{i}), P(i, :)); end
        fprintf('PSTAR %s %s %s: size %d, objective from it differs by %.3g\n', part, name, tag, size(P, 1), check);
        assert(isnan(check) || check <= 1e-12 * max(1, abs(fval)), 'the variance is not the one dsge_likelihood uses');
    end
end
end

function v = zero_variance(part, name, sname)
% the evaluations where an observed variable has a variance of zero in period 1, up to rounding: a unit root that gets no variance
% (lik4 without a solver, lik5 where the bug bites) and no measurement errors. The univariate filter that MATLAB then runs
% skips the observation, or returns NaN (info 45) if rounding makes the variance negative
v = strcmp(part, 'a') && ((ismember(name, {'u_zyc', 'u_zyc_missing', 'tr2'}) && startsWith(sname, 'lik4') && ~startsWith(sname, 'lik4s')) || ...
    (strcmp(name, 'u_yzc') && ~startsWith(sname, 'lik4s'))) && ~endsWith(sname, 'nouni');
end

function [flips, lo, hi] = nan_noise(a)
% 4 runs with every parameter p replaced by p*(1 + 1e-13*s), s = +-1 (../measured_noise.jl): in how many the result is of the
% other kind (info 45 or a value) than in the base run, and the smallest and the largest of the values
[~, info0] = quiet(a);
stream = RandStream('mt19937ar', 'Seed', 20261222);
np = numel(a{5}.params);
S = 2 * (rand(stream, np + numel(a{1}), 4) > 0.5) - 1;
perturb = @(v, s) (v ~= 0) .* v .* (1 + 1e-13 * s) + (v == 0) .* (1e-13 * s);
flips = 0; lo = NaN; hi = NaN;
for r = 1:4
    b = a;
    b{5}.params = perturb(a{5}.params, S(1:np, r));
    b{1} = perturb(a{1}, S(np+1:end, r));
    [f, info] = quiet(b);
    flips = flips + (info(1) ~= info0(1));
    if info(1) == 0, lo = min(lo, f); hi = max(hi, f); end
end
end

function [flips, lo, hi] = switch_noise(a, switched)
% the same 4 perturbed runs: in how many dsge_likelihood switches to lik_init = 1 (kalman_steady_state fails) when the base run
% does not, or the reverse, and the smallest and the largest of the values
stream = RandStream('mt19937ar', 'Seed', 20261222);
np = numel(a{5}.params);
S = 2 * (rand(stream, np + numel(a{1}), 4) > 0.5) - 1;
perturb = @(v, s) (v ~= 0) .* v .* (1 + 1e-13 * s) + (v == 0) .* (1e-13 * s);
flips = 0; lo = NaN; hi = NaN;
for r = 1:4
    b = a;
    b{5}.params = perturb(a{5}.params, S(1:np, r));
    b{1} = perturb(a{1}, S(np+1:end, r)); %#ok<NASGU>
    f = NaN; info = 0;
    out = evalc('[f, info] = dsge_likelihood(b{:});');
    flips = flips + (contains(out, 'so I switch to lik_init=1') ~= switched);
    if info(1) == 0, lo = min(lo, f); hi = max(hi, f); end
end
end

function [move, dmove] = noise(a, fval, dlik)
% how far the objective and the terms of the periods move in the same 4 runs (../measured_noise.jl)
stream = RandStream('mt19937ar', 'Seed', 20261222);
np = numel(a{5}.params);
S = 2 * (rand(stream, np + numel(a{1}), 4) > 0.5) - 1;
perturb = @(v, s) (v ~= 0) .* v .* (1 + 1e-13 * s) + (v == 0) .* (1e-13 * s);
move = 0; dmove = zeros(numel(dlik), 1);
for r = 1:4
    b = a;
    b{5}.params = perturb(a{5}.params, S(1:np, r));
    b{1} = perturb(a{1}, S(np+1:end, r));
    [f, info, d] = quiet(b);
    if info(1) ~= 0, move = NaN; dmove(:) = NaN; return, end
    move = max(move, abs(f - fval));
    dmove = max(dmove, abs(d(2:end) - dlik));
end
end

function [fval, info, dlik] = quiet(a) %#ok<STOUT,INUSD>
evalc('[fval, info, ~, dlik] = dsge_likelihood(a{:});');
end

function [Pstar, states, check] = initial_variance(x, d, filter, fval)
% Pstar as the lines of stock dsge_likelihood.m (section 3) compute it, at x; check: with complete data and the linear
% multivariate filter, the difference between the objective of dsge_likelihood and the one kalman_filter gives from it
options_ = d.o;
M = set_all_parameters(x, d.ep, d.M);
[T, R, SteadyState, info, dr] = dynare_resolve(M, options_, d.oo.dr, d.oo.steady_state, d.oo.exo_steady_state, d.oo.exo_det_steady_state, 'restrict');
assert(info(1) == 0);
Q = M.Sigma_e; H = M.H;
Z = d.bt.mf1; mm = length(T);
states = M.endo_names(dr.order_var(dr.restrict_var_list))';
if options_.lik_init == 4
    try
        if isequal(H, 0)
            Pstar = kalman_steady_state(transpose(T), R*Q*transpose(R), transpose(build_selection_matrix(Z, mm, length(Z))));
        else
            Pstar = kalman_steady_state(transpose(T), R*Q*transpose(R), transpose(build_selection_matrix(Z, mm, length(Z))), H);
        end
    catch
        options_.lik_init = 1;
        Pstar = lyapunov_solver(T, R, Q, options_);
    end
else
    [eigenvect, eigenv] = eig(T);
    eigenv = diag(eigenv);
    nstable = length(find(abs(abs(eigenv)-1) > 1e-7));
    V = eigenvect(:, abs(abs(eigenv)-1) < 1e-7);
    stable = find(sum(abs(V), 2) < 1e-5);
    nunit = length(eigenv) - nstable;
    Pstar = options_.Harvey_scale_factor*eye(nunit);
    Pstar(stable, stable) = lyapunov_solver(T(stable, stable), R(stable, :), Q, options_);
end
check = NaN;
if strcmp(filter, 'linear') && ~d.dataset_info.missing.state && options_.kalman_algo == 0
    pp = length(Z); smpl = d.dataset_.nobs;
    trend = SteadyState(d.bt.mfys) * ones(1, smpl);
    if d.bt.with_trend, trend = trend + compute_trend_coefficients(M, options_, pp, smpl); end
    if isequal(H, 0), H = zeros(pp); end
    LIK = kalman_filter(transpose(d.dataset_.data) - trend, 1, smpl, zeros(mm, 1), Pstar, options_.kalman_tol, options_.riccati_tol, ...
                        options_.rescale_prediction_error_covariance, options_.presample, T, Q, R, H, Z, mm, pp, length(Q), 0, 0, ...
                        options_.varobs, options_.debug, false, [], [], [], [], [], '');
    if isfinite(LIK)
        check = abs(LIK - priordens(x, d.bt.pshape, d.bt.p6, d.bt.p7, d.bt.p3, d.bt.p4) - fval);
    end
end
end

function W = variance_noise(name, lines, U)
% the case again with M_.params and the mode file replaced by p*(1 + 1e-13*s), s = +-1 (4 runs, as ../occbin_filter_options):
% the largest |variance - U| of each variable and period
global M_ oo_
stream = RandStream('mt19937ar', 'Seed', 20261222);
mode = load('NKM_mh_mode_saved.mat');
np = numel(M_.params); n = size(U, 1);
S = 2 * (rand(stream, np + numel(mode.xparam1), 4) > 0.5) - 1;
W = zeros(n, size(U, 3));
for r = 1:4
    m = mode;
    m.xparam1 = mode.xparam1(:) .* (1 + 1e-13 * S(np+1:end, r));
    save('l45_perturbed_mode.mat', '-struct', 'm');
    signs = S(1:np, r); %#ok<NASGU>
    save('l45_signs.mat', 'signs');
    pname = sprintf('c_%s_move%d', name, r);
    plines = strrep(lines, 'NKM_mh_mode_saved', 'l45_perturbed_mode');
    write_mod(pname, [plines(1:end-1), {'l45_s = load(''l45_signs.mat'');', 'M_.params = M_.params .* (1 + 1e-13 * l45_s.signs);'}, plines(end)]);
    clear_globals();
    global M_ oo_ %#ok<REDEFGL>
    evalc('dynare(pname, ''noclearall'', ''nograph'')');
    V = oo_.Smoother.State_uncertainty;
    for i = 1:n, W(i, :) = max(W(i, :), abs(squeeze(V(i, i, :) - U(i, i, :)))', 'includenan'); end
end
end

function [ok, msg, d] = estimation_init(datafile, first_obs, s)
% dynare_estimation_init as the estimation command calls it, with the options of the setting s
global M_ options_ oo_ estim_params_ bayestopt_
o = options_;
o.datafile = datafile;
o.first_obs = first_obs;
if options_.occbin.likelihood.status, o.nobs = 120; end
o.mode_compute = 0;
o.plot_priors = 0;
o.kalman_algo = s{1};
o.lik_init = s{2};
o.presample = s{3};
o.use_univariate_filters_if_singularity_is_detected = s{4};
if isempty(oo_.steady_state), oo_.steady_state = zeros(M_.endo_nbr, 1); end
if isempty(oo_.exo_steady_state), oo_.exo_steady_state = zeros(M_.exo_nbr, 1); end
ok = true; msg = ''; d = struct();
try
    [d.dataset_, d.dataset_info, ~, ~, d.M, d.o, d.oo, d.ep, d.bt, d.bounds] = ...
        dynare_estimation_init({}, M_.fname, [], M_, o, oo_, estim_params_, bayestopt_);
    d.o = select_qz_criterium_value(d.o);
catch e
    ok = false; msg = clean(e.message);
end
end

function substitute(on)
% puts the substitute of the mex file kalman_steady_state in the current folder, or takes it away
f = fullfile(pwd, 'kalman_steady_state.m');
if on == (exist(f, 'file') == 2), return, end
if on
    fid = fopen(f, 'w');
    fprintf(fid, '%s\n', 'function P = kalman_steady_state(Tt, QQ, Zt, H)', ...
        '% NOT Dynare''s solver (its mex file does not load): the fixed point of the variance recursion of the Kalman filter,', ...
        '% iterated from QQ until the changes stop getting smaller (rounding), which must be below 1e-10 (relative); otherwise', ...
        '% an error.', ...
        'T = Tt''; Z = Zt''; if nargin < 4, H = zeros(size(Z, 1)); end', ...
        'P = QQ; best = Inf; still = 0;', ...
        'for i = 1:200000', ...
        '    PZ = P*Z''; P1 = T*(P - PZ*((Z*PZ + H)\PZ''))*T'' + QQ; P1 = (P1 + P1'')/2;', ...
        '    d = max(abs(P1(:) - P(:)))/max(abs(P1(:))); P = P1;', ...
        '    if d < best, best = d; still = 0; else, still = still + 1; end', ...
        '    if still >= 200 && d <= 1e-10, return, end', ...
        'end', ...
        'error(''substitute of kalman_steady_state: the recursion does not settle'');', 'end');
    fclose(fid);
else
    delete(f);
end
rehash; clear kalman_steady_state
if on, assert(strcmp(which('kalman_steady_state'), f), 'the substitute is not the file MATLAB calls'); end
if ~on, assert(contains(which('kalman_steady_state'), 'mex'), 'the mex file is not the file MATLAB calls'); end
end

function cases = read_cases(file)
% {{name, fields of the header}, {lines}} of each '=== name | field | ...' section
cases = cell(0, 2);
for l = regexp(fileread(file), '\r?\n', 'split')
    s = l{1};
    if startsWith(s, '===')
        cases(end+1, :) = {strtrim(strsplit(extractAfter(s, '==='), '|')), {}}; %#ok<AGROW>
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

function clear_globals()
% (clear functions: occbin.solver keeps the matrices of the last model in persistent variables)
evalin('base', 'clear global M_ oo_ options_ estim_params_ bayestopt_ oo_recursive_ dataset_ dataset_info estimation_info');
clear functions; %#ok<CLFUNC>
end

function s = clean(s)
% one line, no double quotes, no folder names
s = strtrim(regexprep(strrep(s, '"', ''''), '\s+', ' '));
s = regexprep(s, '/[^'' ,:]*/', '');
end
