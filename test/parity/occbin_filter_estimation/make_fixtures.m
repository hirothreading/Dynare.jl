% Fixtures of test/parity/occbin_filter_estimation (README.md): the estimation command from start to end with an occasionally
% binding constraint and the options presample, lik_init = 2 and diffuse_filter. Run it through run_matlab.sh. MATLAB
% Dynare 7.2 only; no expected value is typed in here. CASE = the names of the cases to run, separated by blanks (empty: all).
%
% For each case, <case>.csv (text: options, names, scalars, the regimes, and the index of the arrays) and <case>.f64
% (the arrays: float64, little endian, column-major; index lines 'array,<name>,<offset>,<rows>,<columns>', the offset in
% numbers), and <case>_mode.mat, MATLAB's own mode file of the search:
% 1. search: estimation(mode_compute = 5, optim = ('MaxIter', 2), smoother). Every evaluation of newrat (point, value,
%    info(1), info(4), the vector DLIK) is recorded by a copy of penalty_objective_function.m with added lines, and the
%    arguments of the objective are kept for the evaluations below.
% 2. Hessian, posterior variance and Laplace approximation that the command computed at the end of the search; the same,
%    by the lines of dynare_estimation_1.m, at other fixed points (the prior mean, the mode-file point of NKM.mod, MATLAB's
%    mode of ../occbin_nkm, prior draws of ../occbin_nkm/pkf_branch_scan.csv); newrat's outer product of gradients
%    (mr_hessian.m) at the same points.
% 3. mcmc: estimation(mode_compute = 0, mode_file, mh_replic = 300, mh_nblocks = 2, mcmc_jumping_covariance = prior_variance);
%    random numbers, proposals, their log posterior, chains; the smoother that the command runs at the posterior mean.
% 4. the smoother's results in oo_ after 1 and after 3.
% MATLAB's movement when every parameter p is replaced by p*(1 + 1e-13*s), s = +-1, over 4 runs (../measured_noise.jl): in
% every case for the value and the terms at every point of 1, and for the outer product, the Hessian and the Laplace
% approximation at every point of 2; with lik_init = 2 also for the log posterior at the proposals of 3 and the smoothers.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
addpath(pwd);
outdir = getenv('OUT_DIR');
assert(~isempty(outdir), 'OUT_DIR is not set');
dynare_root = fileparts(which('dynare'));
make_copy(fullfile(dynare_root, 'optimization', 'penalty_objective_function.m'), ...
          sprintf('if info(1)\n    fval = base_penalty + info(4);\nend'), ...
          sprintf(['if info(1)\n    fval = base_penalty + info(4);\nend\n' ...
                   'global OFE_TRACE OFE_DLIK OFE_ARGS\n' ...
                   'i4_ = 0; if numel(info) >= 4, i4_ = info(4); end\n' ...
                   'OFE_TRACE(end+1, :) = [x(:)'' fval info(1) i4_];\n' ...
                   'OFE_DLIK{end+1} = arg1(:)'';\n' ...
                   'if isempty(OFE_ARGS), OFE_ARGS = [{fcn}, varargin]; end\n']));
make_copy(fullfile(dynare_root, 'distributions', 'rand_multivariate_normal.m'), ...
          'draw = Mean + randn(1,n) * Sigma_upper_chol;', ...
          sprintf(['global OFE_NORMALS\nz_ = randn(1,n);\nOFE_NORMALS(end+1, :) = z_;\n' ...
                   'draw = Mean + z_ * Sigma_upper_chol;']));
make_copy(fullfile(dynare_root, 'estimation', 'posterior_sampler_iteration.m'), ...
          sprintf('    r = logpost-last_posterior;\n    if (logpost > -inf) && (log(rand) < r)'), ...
          sprintf(['    r = logpost-last_posterior;\n    global OFE_ITER OFE_SARGS\n    u_ = NaN;\n' ...
                   '    if (logpost > -inf), u_ = rand; end\n    OFE_ITER(end+1, :) = [par(:)'' logpost u_];\n' ...
                   '    if isempty(OFE_SARGS), OFE_SARGS = [{objective_function}, varargin]; end\n' ...
                   '    if (logpost > -inf) && (log(u_) < r)']));
clear functions
rehash
for c = {'penalty_objective_function', 'rand_multivariate_normal', 'posterior_sampler_iteration'}
    assert(startsWith(which(c{1}), pwd), 'the copy of %s is not used', c{1});
end
header = sprintf('# Dynare %s, MATLAB %s, %s, %s\n# Dynare files: %s\n', dynare_version(), version, computer, ...
                 char(datetime('today', 'Format', 'yyyy-MM-dd')), stock_status);

pkf = 'likelihood_piecewise_kalman_filter';
ivf = 'likelihood_inversion_filter, smoother_inversion_filter';
% name, include file, data, occbin_setup, options of the estimation command, movement of every step measured, MCMC
cases = {'pkf_presample4', 'NKM_common.inc', 'nkm_data.csv', pkf, 'presample=4', false, true; ...
         'pkf_lik2', 'NKM_common.inc', 'nkm_data.csv', pkf, 'lik_init=2', true, true; ...
         'ivf_presample4', 'NKM_common.inc', 'nkm_data.csv', ivf, 'presample=4', false, false; ...
         'rw_diffuse', 'nkm_rw.inc', 'occopt_rw_full.csv', pkf, 'diffuse_filter', false, false};
wanted = strsplit(strtrim(getenv('CASE')));
if ~isempty(wanted{1})
    assert(all(ismember(wanted, cases(:, 1))), 'unknown CASE');
    cases = cases(ismember(cases(:, 1), wanted), :);
end
for ic = 1:size(cases, 1)
    run_case(cases(ic, :), outdir, header);
end
fprintf('make_fixtures: done\n');

function run_case(c, outdir, header)
[name, inc, data, setup, opts, with_noise, with_mcmc] = c{:};
t0 = tic;
common = sprintf('datafile=''%s'', nobs=120, first_obs=1, nograph, plot_priors=0, consider_all_endogenous, %s', data, opts);
F = struct('text', {{}}, 'index', {{}}, 'data', []);

%% 1. the estimation command with a mode search
clear_globals();
global M_ options_ oo_ estim_params_ bayestopt_ OFE_TRACE OFE_DLIK OFE_ARGS OFE_NORMALS OFE_ITER OFE_SARGS %#ok<GVMIS>
OFE_TRACE = []; OFE_DLIK = {}; OFE_ARGS = {}; OFE_NORMALS = []; OFE_ITER = []; OFE_SARGS = {};
sname = [name '_search'];
command = sprintf('estimation(%s, mode_compute=5, optim=(''MaxIter'', 2), mh_replic=0, smoother);', common);
write_mod(sname, {sprintf('@#include "%s"', inc), sprintf('occbin_setup(%s);', setup), command});
dynare(sname, 'noclearall', 'nograph');
fprintf('TIMING: %s search %.1f s, %d evaluations\n', name, toc(t0), size(OFE_TRACE, 1));
args = OFE_ARGS;
o = args{4};
names = bayestopt_.name(:);
n = numel(names);
F = text(F, 'include', inc); F = text(F, 'data', data); F = text(F, 'setup', setup); F = text(F, 'options', opts);
F = text(F, 'objective', func2str(args{1}));
% the options as the objective received them
for q = {'presample', 'lik_init', 'kalman_algo', 'diffuse_filter', 'qz_criterium', 'nobs'}
    F = text(F, ['option ' q{1}], sprintf('%.17g', double(o.(q{1}))));
end
F = text(F, 'parameters', strjoin(names', ';'));
mode = load(fullfile(M_.dname, 'Output', [M_.fname '_mode.mat']));
copyfile(fullfile(M_.dname, 'Output', [M_.fname '_mode.mat']), fullfile(outdir, [name '_mode.mat']));
info = oo_.posterior.optimization.optimization_info;
F = num(F, 'iterations', info.iterations); F = num(F, 'fcount', info.funcCount); F = num(F, 'exitflag', info.exitflag);
F = num(F, 'fval', mode.fval);
F = num(F, 'laplace', oo_.MarginalDensity.LaplaceApproximation);
F = array(F, 'x', mode.xparam1(:));
F = array(F, 'bounds', [args{8}.lb(:) args{8}.ub(:)]);
F = array(F, 'trace', OFE_TRACE);
% DLIK: [-log prior; the terms of the periods], NaN where the objective fails or gives none
nd = max(cellfun(@numel, OFE_DLIK));
D = NaN(numel(OFE_DLIK), nd);
for k = 1:numel(OFE_DLIK)
    if ~isempty(OFE_DLIK{k}), D(k, :) = OFE_DLIK{k}; end
end
if nd > 0, F = array(F, 'dlik', D); end
F = array(F, 'hh', mode.hh);
F = array(F, 'variance', real(oo_.posterior.optimization.Variance));
F = store_smoother(F, 'search', oo_, M_);
F = text(F, 'smoother periods', sprintf('%d', numel(oo_.SmoothedVariables.y)));
Mend = M_; %#ok<NASGU>
trace = OFE_TRACE;
t1 = tic;
[move, dmove] = trace_noise(args, trace(:, 1:n), trace(:, n+1), trace(:, n+2), D);
F = array(F, 'trace_move', move);
if nd > 0, F = array(F, 'dlik_move', dmove); end
if with_noise
    F = array(F, 'smoother_search_move', smoother_noise(name, inc, setup, common, mode, oo_, M_));
end
fprintf('TIMING: %s movement of the search %.1f s\n', name, toc(t1));

%% 2. Hessian, variance, Laplace approximation, outer product at fixed points
t1 = tic;
points = {'end', mode.xparam1(:); 'prior_mean', bayestopt_prior_mean(args)};
mfp = readtable('nkm_mode_file_point.csv', 'TextType', 'string');
fm = readtable('fixtures_mode.csv', 'CommentStyle', '#', 'TextType', 'string');
fm = fm(fm.point == "newrat_end" & fm.quantity == "param", :);
assert(isequal(string(names), mfp.name) && isequal(string(names), fm.name), 'parameter order');
points(end+1, :) = {'mode_file_point', mfp.value};
points(end+1, :) = {'matlab_mode', fm.value};
scan = readtable('pkf_branch_scan.csv', 'CommentStyle', '#');
for k = [28 74]                                      % 28 and 74: positive definite Hessians (README.md)
    points(end+1, :) = {sprintf('draw_%d', k), cellfun(@(s) scan.(s)(scan.draw == k), names)}; %#ok<AGROW>
end
if with_noise                                            % five times the work: fewer points
    points = points(ismember(points(:, 1), {'end', 'prior_mean', 'draw_28'}), :);
end
F = text(F, 'points', strjoin(points(:, 1)', ';'));
for ip = 1:size(points, 1)
    p = points{ip, 1};
    x = points{ip, 2};
    r = fixed_point(args, x, true);
    if ip == 1
        assert(isequaln(r.hh, mode.hh) && isequal(r.fval, mode.fval), 'the Hessian at the end of the search does not repeat');
        assert(isequaln(r.laplace, oo_.MarginalDensity.LaplaceApproximation), 'the Laplace approximation does not repeat');
    end
    F = put_point(F, ['point ' p], x, r, '');
    fprintf('POINT %s %s: fval %.12g, positive definite %d, Laplace %.12g\n', name, p, r.fval, r.is_pd, r.laplace);
    % the movement of everything, at every point
    all_moves = true;
    m = struct('fval', 0, 'laplace', 0, 'hh', zeros(n), 'opg', zeros(n), 'gg', zeros(n, 1), 'is_pd', r.is_pd);
    for k = 1:4
        q = fixed_point(perturbed(args, k), perturb_x(args, x, k), all_moves);
        for s = {'fval', 'laplace', 'hh', 'opg', 'gg'}
            m.(s{1}) = max(m.(s{1}), abs(q.(s{1}) - r.(s{1})), 'includenan');
        end
    end
    F = put_point(F, ['point ' p], x, m, '_move');
end
fprintf('TIMING: %s Hessians %.1f s\n', name, toc(t1));

%% 3. the MCMC, from MATLAB's mode of ../occbin_nkm, with the covariance of the prior
if with_mcmc
    t1 = tic;
    xparam1 = fm.value; hh = eye(n); parameter_names = names; %#ok<NASGU>
    save([name '_start.mat'], 'xparam1', 'hh', 'parameter_names');
    replic = 300; jscale = 0.05;
    clear_globals();
    global M_ options_ oo_ estim_params_ bayestopt_ %#ok<REDEFGL,GVMIS>
    mname = [name '_mcmc'];
    write_mod(mname, {sprintf('@#include "%s"', inc), sprintf('occbin_setup(%s);', setup), ...
        'verbatim;', 'options_.parallel_info.use_pct.estimation.sampler = false;', 'end;', ...
        sprintf(['estimation(%s, mode_compute=0, mode_file=''%s_start'', mh_replic=%d, mh_nblocks=2, mh_jscale=%g, ' ...
                 'mcmc_jumping_covariance=prior_variance, nodiagnostic);'], common, name, replic, jscale)});
    OFE_NORMALS = []; OFE_ITER = []; OFE_SARGS = {};
    dynare(mname, 'noclearall', 'nograph');
    fprintf('TIMING: %s MCMC %.1f s\n', name, toc(t1));
    assert(size(OFE_ITER, 1) == 2 * replic);
    so = options_.posterior_sampler_options.current_options;
    F = num(F, 'mcmc replic', replic); F = num(F, 'mcmc jscale', jscale);
    F = num(F, 'mcmc init_scale_factor', options_.mh_init_scale_factor);
    F = num(F, 'mcmc drop', options_.mh_drop);
    so2 = OFE_SARGS{4};
    F = num(F, 'mcmc presample', so2.presample); F = num(F, 'mcmc lik_init', so2.lik_init);
    F = num(F, 'mcmc harmonic mean', oo_.MarginalDensity.ModifiedHarmonicMean);
    F = array(F, 'mcmc_start', xparam1);
    F = array(F, 'mcmc_invhess', so.invhess);
    F = array(F, 'mcmc_normals', OFE_NORMALS);
    F = array(F, 'mcmc_proposals', OFE_ITER);
    F = array(F, 'mcmc_mean', oo_.posterior.metropolis.mean(:));
    F = array(F, 'mcmc_variance', oo_.posterior.metropolis.Variance);
    for b = 1:2
        s = load(fullfile(M_.dname, 'metropolis', sprintf('%s_mh1_blck%d.mat', M_.fname, b)), 'x2', 'logpo2');
        F = array(F, sprintf('mcmc_draws%d', b), s.x2);
        F = array(F, sprintf('mcmc_logpost%d', b), s.logpo2(:));
    end
    % the point of the smoother (dynare_estimation_1.m; metropolis.mean, computed otherwise, differs in the last digits)
    xsmoother = get_posterior_parameters('mean', M_, estim_params_, oo_, options_);
    xsmoother = xsmoother(:);
    F = array(F, 'mcmc_smoother_point', xsmoother);
    F = store_smoother(F, 'mcmc', oo_, M_);
    fprintf('MCMC %s: %d proposals, %d without a value, harmonic mean %.10g\n', name, 2 * replic, sum(isinf(OFE_ITER(:, n+1))), ...
            oo_.MarginalDensity.ModifiedHarmonicMean);
    if with_noise
        t1 = tic;
        info1 = double(isinf(OFE_ITER(:, n+1)));
        F = array(F, 'mcmc_move', trace_noise(OFE_SARGS, OFE_ITER(:, 1:n), -OFE_ITER(:, n+1), info1, []));
        s = struct('xparam1', xsmoother, 'hh', eye(n), 'parameter_names', {names});
        F = array(F, 'smoother_mcmc_move', smoother_noise(name, inc, setup, common, s, oo_, M_));
        fprintf('TIMING: %s movement of the MCMC %.1f s\n', name, toc(t1));
    end
end
write_fixture(F, name, outdir, header, toc(t0));
fprintf('TIMING: %s total %.1f s\n', name, toc(t0));
end

function x = bayestopt_prior_mean(args)
x = args{7}.p1(:);
end

function [fval, info1, dlik] = evaluate(args, x)
[fval, info, ~, dlik] = args{1}(x(:), args{2:end});
info1 = info(1);
end

function r = fixed_point(args, x, with_hessian)
% what dynare_estimation_1.m computes after the mode search (hessian.m with options_.gstep, the posterior variance, the
% Laplace approximation) and the outer product of gradients of newrat (mr_hessian.m with the arguments of newrat's first call)
global OFE_TRACE OFE_DLIK
keep = {OFE_TRACE, OFE_DLIK};
o = args{4};
n = numel(x);
r.fval = evaluate(args, x);
r.hh = NaN(n);
if with_hessian, r.hh = reshape(hessian(args{1}, x, o.gstep, args{2:end}), n, n); end
hsd = sqrt(diag(r.hh));
invhess = inv(r.hh./(hsd*hsd'))./(hsd*hsd');
stdh = sqrt(diag(invhess));
r.is_pd = with_hessian && ispd(invhess);
if r.is_pd
    log_det_invhess = log(det(invhess./(stdh*stdh')))+2*sum(log(stdh));
    r.laplace = .5*n*log(2*pi) + .5*log_det_invhess - r.fval;
else
    r.laplace = NaN;
end
h = struct('gstep', o.gstep, 'htol', o.newrat.tolerance.f, 'htol_rel', o.newrat.tolerance.gstep_rel, ...
           'h1', o.gradient_epsilon * ones(n, 1), 'robust', o.newrat.robust);
b = args{8};
[~, r.gg, ~, ~, opg] = mr_hessian(x, args{1}, r.fval, 0, max(1e-7, h.htol), h, [b.lb b.ub], args{7}.p2, 0, args{2:end});
if isempty(opg), opg = NaN(n); end
r.opg = opg;
OFE_TRACE = keep{1};
OFE_DLIK = keep{2};
end

function F = put_point(F, p, x, r, suffix)
if isempty(suffix)
    F = array(F, [p ' x'], x);
    F = num(F, [p ' is_pd'], r.is_pd);
end
F = num(F, [p ' fval' suffix], r.fval);
F = num(F, [p ' laplace' suffix], r.laplace);
F = array(F, [p ' hh' suffix], r.hh);
F = array(F, [p ' opg' suffix], r.opg);
F = array(F, [p ' gg' suffix], r.gg);
end

function S = signs(args, n)
% as ../occbin_filter_options/make_fixtures.m
stream = RandStream('mt19937ar', 'Seed', 20261222);
S = 2 * (rand(stream, numel(args{5}.params) + n, 4) > 0.5) - 1;
end

function v = perturb(v, s)
v = (v ~= 0) .* v .* (1 + 1e-13 * s) + (v == 0) .* (1e-13 * s);
end

function a = perturbed(args, k)
S = signs(args, numel(args{7}.p1));
a = args;
a{5}.params = perturb(args{5}.params, S(1:numel(args{5}.params), k));
end

function x = perturb_x(args, x, k)
S = signs(args, numel(x));
x = perturb(x(:), S(numel(args{5}.params)+1:end, k));
end

function [move, dmove] = trace_noise(args, X, values, info1, D)
% the movement of the objective, and of its terms, at the rows of X where it has a value; the base run must give the
% recorded value bit for bit
move = NaN(size(X, 1), 1);
dmove = NaN(size(D));
runs = arrayfun(@(k) perturbed(args, k), 1:4, 'UniformOutput', false);
for i = 1:size(X, 1)
    if info1(i) ~= 0, continue, end
    x = X(i, :)';
    fval = evaluate(args, x);
    assert(fval == values(i), 'evaluation %d does not repeat: %.17g, recorded %.17g', i, fval, values(i));
    delta = NaN(1, 4);
    dd = NaN(4, size(D, 2));
    for k = 1:4
        [fk, ik, dlik] = evaluate(runs{k}, perturb_x(args, x, k));
        if ik == 0
            delta(k) = fk - fval;
            if numel(D) > 0, dd(k, :) = dlik(:)' - D(i, :); end
        end
    end
    move(i) = max(abs(delta), [], 'includenan');
    if numel(D) > 0, dmove(i, :) = max(abs(dd), [], 1, 'includenan'); end
end
end

function W = smoother_values(oo, names)
% smoothed and updated variables (declaration order), then smoothed shocks; periods x series
W = [];
for q = {'SmoothedVariables', 'UpdatedVariables', 'SmoothedShocks'}
    for v = names.(q{1})
        W(:, end+1) = oo.(q{1}).(v{1})(:); %#ok<AGROW>
    end
end
end

function names = smoother_names(oo, M)
present = @(s, all_names) all_names(isfield(s, all_names))';
names.SmoothedVariables = present(oo.SmoothedVariables, M.endo_names);
names.UpdatedVariables = present(oo.UpdatedVariables, M.endo_names);
names.SmoothedShocks = present(oo.SmoothedShocks, M.exo_names);
end

function F = store_smoother(F, step, oo, M)
names = smoother_names(oo, M);
F = text(F, ['smoother ' step ' smoothed'], strjoin(names.SmoothedVariables, ';'));
F = text(F, ['smoother ' step ' updated'], strjoin(names.UpdatedVariables, ';'));
F = text(F, ['smoother ' step ' shocks'], strjoin(names.SmoothedShocks, ';'));
F = array(F, ['smoother_' step], smoother_values(oo, names));
s = oo.occbin.smoother;
for q = {'error_flag', 'warning_flag'}
    if isfield(s, q{1}), F = num(F, ['smoother ' step ' ' q{1}], s.(q{1})(1)); end
end
r = s.regime_history;
for t = 1:numel(r)
    F = text(F, sprintf('regime %s %d', step, t), sprintf('%s|%s', strtrim(sprintf('%d ', r(t).regime)), strtrim(sprintf('%d ', r(t).regimestart))));
end
end

function W = smoother_noise(name, inc, setup, common, mode, oo, M)
% the largest movement of the smoother's results in 4 runs of the command from a perturbed mode file with perturbed M_.params
names = smoother_names(oo, M);
base = smoother_values(oo, names);
np = numel(M.params);
stream = RandStream('mt19937ar', 'Seed', 20261222);
S = 2 * (rand(stream, np + numel(mode.xparam1), 4) > 0.5) - 1;
W = zeros(size(base));
for k = 0:4                                              % 0: not perturbed, must repeat the results
    m = mode;
    pname = sprintf('%s_move%d', name, k);
    s = zeros(size(S, 1), 1);
    if k > 0, s = S(:, k); end
    m.xparam1 = perturb(mode.xparam1(:), s(np+1:end));
    save([pname '_start.mat'], '-struct', 'm');
    ofe_signs = s(1:np); %#ok<NASGU>
    save([pname '_signs.mat'], 'ofe_signs');
    write_mod(pname, {sprintf('@#include "%s"', inc), sprintf('occbin_setup(%s);', setup), ...
        'verbatim;', sprintf('ofe_s = load(''%s_signs.mat'');', pname), 'M_.params = M_.params .* (1 + 1e-13 * ofe_s.ofe_signs);', 'end;', ...
        sprintf('estimation(%s, mode_compute=0, mode_file=''%s_start'', mh_replic=0, smoother);', common, pname)});
    r = other_run(pname);
    V = smoother_values(r, names);
    if k == 0
        fprintf('NOISE %s: smoother repeated from a mode file, largest difference %.3g\n', name, max(abs(V - base), [], 'all'));
        assert(isequal(V, base), 'the smoother does not repeat');
    else
        W = max(W, abs(V - base), 'includenan');
    end
end
end

function r = other_run(pname)
% a run of dynare that leaves the results of the run before as they were
global M_ options_ oo_ estim_params_ bayestopt_
keep = {M_, options_, oo_, estim_params_, bayestopt_};
clear_globals();
global M_ options_ oo_ estim_params_ bayestopt_ %#ok<REDEFGL>
evalc('dynare(pname, ''noclearall'', ''nograph'');');
r = oo_;
[M_, options_, oo_, estim_params_, bayestopt_] = keep{:};
end

function F = text(F, name, s)
F.text{end+1} = sprintf('text,%s,"%s"', name, strrep(s, '"', ''''));
end

function F = num(F, name, v)
F.text{end+1} = sprintf('number,%s,%.17g', name, v);
end

function F = array(F, name, A)
F.index{end+1} = sprintf('array,%s,%d;%d;%d', name, numel(F.data), size(A, 1), size(A, 2));
F.data = [F.data; double(A(:))];
end

function write_fixture(F, name, outdir, header, seconds)
f = fopen(fullfile(outdir, [name '.csv']), 'w');
fprintf(f, '# The estimation command with OccBin and an option of the filter (README.md), case %s: written by make_fixtures.m (%.0f s)\n%s', ...
        name, seconds, header);
fprintf(f, 'kind,name,value\n');
fprintf(f, '%s\n', F.text{:}, F.index{:});
fclose(f);
f = fopen(fullfile(outdir, [name '.f64']), 'w', 'ieee-le');
fwrite(f, F.data, 'double');
fclose(f);
end

function make_copy(original, anchor, replacement)
src = fileread(original);
assert(numel(strfind(src, anchor)) == 1, 'anchor not found in %s', original);
[~, name, ext] = fileparts(original);
fid = fopen([name ext], 'w');
fwrite(fid, strrep(src, anchor, replacement));
fclose(fid);
end

function clear_globals()
evalin('base', 'clear global M_ oo_ options_ estim_params_ bayestopt_ oo_recursive_ dataset_ dataset_info estimation_info');
% occbin.solver keeps the matrices of the last model in persistent variables (../occbin_filter_options/make_fixtures.m)
clear functions; %#ok<CLFUNC>
end

function write_mod(name, lines)
fm = fopen([name '.mod'], 'w');
fprintf(fm, '%s\n', lines{:});
fclose(fm);
end
