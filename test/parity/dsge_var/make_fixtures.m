% Fixtures of the DSGE-VAR parity test (README.md). Run it through run_matlab.sh. Uses MATLAB Dynare 7.2 routines only; no expected value is typed in here.
%
% Five Dynare routines are replaced by copies in the (temporary) current folder that do the same and record it: optimization/penalty_objective_function.m
% (each evaluation of the objective by csminwel and newrat), distributions/rand_multivariate_normal.m (each standard normal vector of the MCMC),
% estimation/posterior_sampler_iteration.m (the log posterior kernel of each proposal and the uniform of its acceptance test), and
% distributions/rand_inverse_wishart.m and rand_matrix_normal.m (the standard normal numbers of the posterior IRFs of the VAR).
%
% Files, for each case of cases.txt (ONLY=case1,case2 for some):
% - fixtures_<case>.csv: starting values, bounds, sample moments, the end of the mode search, Hessian, standard deviations, Laplace approximation, the
%   DSGE-VAR at the mode (oo_.dsge_var), smoothed variables, results of the MCMC, posterior IRFs;
% - points_<case>.csv: dsge_var_likelihood at fixed points and weights (value, error code, penalty, log prior, the VAR);
% - trace_<case>.csv: the evaluations of csminwel and newrat, in order (the cases rabanal_*);
% - normals_<case>.csv, iterations_<case>.csv, chains_<case>.csv: the MCMC; irf_normals_<case>.csv: the posterior IRFs of the VAR.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
outdir = getenv('OUT_DIR');
only = strsplit(getenv('ONLY'), ',');
root = fileparts(which('dynare'));
record_routines(root);
clear functions
rehash
for f = {'penalty_objective_function', 'rand_multivariate_normal', 'posterior_sampler_iteration', 'rand_inverse_wishart', 'rand_matrix_normal'}
    assert(startsWith(which(f{1}), pwd), 'the copy of %s is not used', f{1});
end
global TRACE MCMC_RECORD MCMC_NORMALS MCMC_ITER IRF_NORMALS
lines = splitlines(strtrim(fileread('cases.txt')));
for l = lines(~startsWith(lines, '#'))'
    p = strtrim(strsplit(l{1}, '|'));
    [name, source, command] = deal(p{:});
    if ~isempty(only{1}) && ~ismember(name, only), continue; end
    src = fileread(source);
    k = regexp(src, '(?<=\n)estimation\(', 'once');
    assert(~isempty(k), 'no estimation command in %s', source);
    % the parallel sampler of MATLAB is switched off, so that the copies see every draw
    fid = fopen([name '.mod'], 'w');
    fprintf(fid, '%s\nverbatim;\noptions_.parallel_info.use_pct.estimation.sampler = false;\nend;\n%s\n', src(1:k-1), command);
    fclose(fid);
    fx('clear');
    TRACE = []; MCMC_NORMALS = []; MCMC_ITER = []; IRF_NORMALS = []; MCMC_RECORD = true;
    dynare(name, 'noclearall', 'nograph');
    MCMC_RECORD = false;
    write_case(name, outdir, stock_status);
    fprintf('make_fixtures: case %s written\n', name);
end
fprintf('make_fixtures: done\n');

%% local functions
function write_case(name, outdir, stock_status)
global M_ oo_ options_ estim_params_ bayestopt_ dataset_ dataset_info TRACE MCMC_NORMALS
[x0, ~, ~, lb, ub] = set_prior(estim_params_, M_, options_);
names = bayestopt_.name;
B = prior_bounds(bayestopt_, options_.prior_trunc);   % the lines of dynare_estimation_init.m
B.lb = max(B.lb, lb);
B.ub = min(B.ub, ub);
trace = TRACE;
fid = open_csv(outdir, ['fixtures_' name '.csv'], ['DSGE-VAR, case ' name], stock_status);
fprintf(fid, 'quantity,index,name,value\n');
put(fid, 'x0', x0, names);
put(fid, 'lb', B.lb, names);
put(fid, 'ub', B.ub, names);
put(fid, 'nobs', dataset_.nobs);
put(fid, 'lags', options_.dsge_varlag);
put(fid, 'mYY', dataset_info.mYY);
put(fid, 'mYX', dataset_info.mYX);
put(fid, 'mXX', dataset_info.mXX);
xend = x0;
if ~isequal(options_.mode_compute, 0)
    m = load(fullfile(name, 'Output', [name '_mode.mat']));
    xend = m.xparam1;
    put(fid, 'mode', m.xparam1, names);
    put(fid, 'fval', m.fval);
    put(fid, 'hessian', m.hh);
    put(fid, 'covariance', oo_.posterior.optimization.Variance);
    put(fid, 'std', sqrt(diag(oo_.posterior.optimization.Variance)), names);
    put(fid, 'laplace', oo_.MarginalDensity.LaplaceApproximation);
    v = oo_.dsge_var.posterior_mode;
    for q = {'PHI_tilde', 'SIGMA_u_tilde', 'iXX'}, put(fid, q{1}, v.(q{1})); end
    for q = {'PHI_star', 'SIGMA_u_star', 'iGXX_star', 'ArtificialSampleSize', 'DF'}, put(fid, q{1}, v.prior.(q{1})); end
end
if strcmp(name, 'sw_calibrated')
    for k = 1:M_.exo_nbr, put(fid, ['smoothed_' M_.exo_names{k}], oo_.SmoothedShocks.(M_.exo_names{k})); end
    for v = {'y', 'rrf', 'dy'}, put(fid, ['smoothed_' v{1}], oo_.SmoothedVariables.(v{1})); end
end
if options_.mh_replic > 0, write_mcmc(fid, name, outdir, stock_status, MCMC_NORMALS); end
if options_.bayesian_irf, write_irf(fid, name, outdir, stock_status); end
fclose(fid);
if startsWith(name, 'rabanal') && ~isempty(trace)
    fid = open_csv(outdir, ['trace_' name '.csv'], ['the evaluations of the objective by csminwel or newrat, in order, case ' name], stock_status);
    fprintf(fid, '%s,fval,info1,info4\n', strjoin(names', ','));
    fprintf(fid, [strjoin(repmat({'%.17g'}, 1, numel(names) + 3), ',') '\n'], trace');
    fclose(fid);
end
write_points(name, outdir, stock_status, x0, xend, B, names);
end

function write_points(name, outdir, stock_status, x0, xend, B, names)
points = fixed_points(x0, xend, B, names);
fid = open_csv(outdir, ['points_' name '.csv'], ['dsge_var_likelihood at fixed points, case ' name], stock_status);
fprintf(fid, 'point,quantity,index,value\n');
for k = 1:size(points, 1)
    r = evaluate_point(points(k, :), B, k <= 3 || isinf(points{k, 3}));
    for q = 1:size(r, 1)
        v = r{q, 2};
        for i = 1:numel(v), fprintf(fid, '%s,%s,%d,%.17g\n', points{k, 1}, r{q, 1}, i, v(i)); end
    end
end
fclose(fid);
end

function write_mcmc(fid, name, outdir, stock_status, normals)
global M_ oo_ options_ bayestopt_ MCMC_ITER
names = bayestopt_.name;
npar = numel(names);
put(fid, 'jscale', bayestopt_.jscale, names);
put(fid, 'mhm', oo_.MarginalDensity.ModifiedHarmonicMean);
put(fid, 'metropolis_mean', oo_.posterior.metropolis.mean, names);
put(fid, 'metropolis_Variance', oo_.posterior.metropolis.Variance);
fz = open_csv(outdir, ['normals_' name '.csv'], ['the standard normal vectors of rand_multivariate_normal, in order, case ' name], stock_status);
fprintf(fz, '%s\n', strjoin(arrayfun(@(k) sprintf('z%d', k), 1:npar, 'UniformOutput', false), ','));
fprintf(fz, [strjoin(repmat({'%.17g'}, 1, npar), ',') '\n'], normals');
fclose(fz);
fz = open_csv(outdir, ['iterations_' name '.csv'], ['each proposal, chain after chain: log posterior kernel and uniform (NaN: none drawn), case ' name], stock_status);
fprintf(fz, 'logpost,u\n');
fprintf(fz, '%.17g,%.17g\n', MCMC_ITER');
fclose(fz);
fz = open_csv(outdir, ['chains_' name '.csv'], ['the draws (x2, logpo2 of the mh files), case ' name], stock_status);
fprintf(fz, 'block,%s,logpost\n', strjoin(names', ','));
for k = 1:options_.mh_nblck
    s = load(fullfile(name, 'metropolis', sprintf('%s_mh1_blck%d.mat', M_.fname, k)));
    fprintf(fz, ['%d,' strjoin(repmat({'%.17g'}, 1, npar + 1), ',') '\n'], [k*ones(size(s.x2, 1), 1) s.x2 s.logpo2]');
end
fclose(fz);
end

function write_irf(fid, name, outdir, stock_status)
global M_ oo_ options_ IRF_NORMALS
s = load(fullfile(name, 'metropolis', sprintf('%s_param_irf1.mat', M_.fname)));
put(fid, 'irf_draws', s.stock);        % draws x parameters
for model = {'dsge', 'bvardsge'}
    for q = {'Mean', 'Median', 'Var', 'HPDinf', 'HPDsup', 'deciles'}
        % the responses of the variables to the first shock, to the second, ...
        v = [];
        for i = 1:M_.exo_nbr
            for j = 1:numel(options_.varobs)
                v = [v; reshape(oo_.PosteriorIRF.(model{1}).(q{1}).([options_.varobs{j} '_' M_.exo_names{i}]), [], 1)]; %#ok<AGROW>
            end
        end
        put(fid, sprintf('irf_%s_%s', model{1}, q{1}), v);
    end
end
fz = open_csv(outdir, ['irf_normals_' name '.csv'], ['the standard normal numbers of rand_inverse_wishart and rand_matrix_normal, in order, case ' name], stock_status);
fprintf(fz, 'z\n');
fprintf(fz, '%.17g\n', IRF_NORMALS);
fclose(fz);
end

function put(fid, quantity, v, names)
v = full(v(:));
for k = 1:numel(v)
    n = '';
    if nargin > 3, n = names{k}; end
    fprintf(fid, '%s,%d,%s,%.17g\n', quantity, k, n, v(k));
end
end

function fid = open_csv(outdir, file, what, stock_status)
fid = fopen(fullfile(outdir, file), 'w');
fx('header', fid, what, 'make_fixtures.m', stock_status);
end

function record_routines(root)
make_copy(fullfile(root, 'optimization', 'penalty_objective_function.m'), sprintf('if info(1)\n    fval = base_penalty + info(4);\nend'), ...
          sprintf(['if info(1)\n    fval = base_penalty + info(4);\nend\n' ...
                   'global TRACE; info4_ = 0; if info(1), info4_ = info(4); end\n' ...
                   'TRACE(end+1, :) = [x(:)'' fval info(1) info4_];\n']));
make_copy(fullfile(root, 'distributions', 'rand_multivariate_normal.m'), 'draw = Mean + randn(1,n) * Sigma_upper_chol;', ...
          sprintf(['global MCMC_RECORD MCMC_NORMALS\nz_ = randn(1,n);\n' ...
                   'if isequal(MCMC_RECORD, true), MCMC_NORMALS(end+1, :) = z_; end\ndraw = Mean + z_ * Sigma_upper_chol;']));
make_copy(fullfile(root, 'estimation', 'posterior_sampler_iteration.m'), ...
          sprintf('    r = logpost-last_posterior;\n    if (logpost > -inf) && (log(rand) < r)'), ...
          sprintf(['    r = logpost-last_posterior;\n    global MCMC_RECORD MCMC_ITER\n    u_ = NaN;\n    if (logpost > -inf), u_ = rand; end\n' ...
                   '    if isequal(MCMC_RECORD, true), MCMC_ITER(end+1, :) = [logpost u_]; end\n    if (logpost > -inf) && (log(u_) < r)']));
make_copy(fullfile(root, 'distributions', 'rand_inverse_wishart.m'), 'X = randn(v, m) * H_inv_upper_chol;', ...
          sprintf('global IRF_NORMALS\nz_ = randn(v, m);\nIRF_NORMALS = [IRF_NORMALS; z_(:)];\nX = z_ * H_inv_upper_chol;'));
make_copy(fullfile(root, 'distributions', 'rand_matrix_normal.m'), 'B1 = randn(n * p, 1);', ...
          sprintf('global IRF_NORMALS\nB1 = randn(n * p, 1);\nIRF_NORMALS = [IRF_NORMALS; B1];'));
end

function make_copy(original, anchor, replacement)
src = fileread(original);
assert(isscalar(strfind(src, anchor)), 'anchor not found once in %s', original);
[~, name] = fileparts(original);
fid = fopen([name '.m'], 'w');
fwrite(fid, strrep(src, anchor, replacement));
fclose(fid);
end
