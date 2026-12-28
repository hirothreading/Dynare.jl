% Fixtures of the IRF-matching parity test (README.md). Run it through run_matlab.sh. Uses MATLAB Dynare 7.2 routines only; no expected value is
% typed in here.
%
% Three Dynare routines are replaced by copies in the (temporary) current folder that do the same and record it: optimization/penalty_objective_function.m
% (each evaluation of the objective by newrat and csminwel), distributions/rand_multivariate_normal.m (each standard normal vector) and
% estimation/posterior_sampler_iteration.m (the log posterior kernel of each proposal and the uniform of its acceptance test).
%
% Files, for each case (the name of its .mod file; ONLY=case1,case2 for some):
% - fixtures_<case>.csv: starting values, bounds, matched IRFs, weighting matrix, the end of the mode search, Hessian, standard deviations, Laplace
%   approximation, the distance and the model's IRFs at the end, results of the MCMC;
% - points_<case>.csv: the objective at fixed points (value, error code, penalty, distance, matched IRFs);
% - trace_<case>.csv: the evaluations of newrat and csminwel, in order;
% - normals_<case>.csv, iterations_<case>.csv, chains_<case>.csv: the MCMC; normals_rbc_order2.csv: the shocks of the IRFs at order 2.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
outdir = getenv('OUT_DIR');
only = strsplit(getenv('ONLY'), ',');
dynare_config();
root = fileparts(which('dynare'));
record_optimizer(root);
record_mcmc(root);
clear functions
rehash
for f = {'penalty_objective_function', 'rand_multivariate_normal', 'posterior_sampler_iteration'}
    assert(startsWith(which(f{1}), pwd), 'the copy of %s is not used', f{1});
end
% the parallel sampler of MATLAB switched off in rbc_mcmc, so that the copies see every draw
txt = fileread('rbc_mcmc.mod');
assert(isscalar(strfind(txt, 'method_of_moments(')));
fid = fopen('rbc_mcmc.mod', 'w');
fwrite(fid, strrep(txt, 'method_of_moments(', sprintf('verbatim;\noptions_.parallel_info.use_pct.estimation.sampler = false;\nend;\nmethod_of_moments(')));
fclose(fid);
cases = {'rbc_ml', 'rbc_bayes', 'sw_irf', 'nkm_irf', 'rbc_order2', 'rbc_calib', 'rbc_mcmc'};
global TRACE MCMC_RECORD MCMC_NORMALS MCMC_ITER
for c = cases
    if ~isempty(only{1}) && ~ismember(c{1}, only), continue; end
    fx('clear');
    TRACE = []; MCMC_NORMALS = []; MCMC_ITER = []; MCMC_RECORD = true;
    dynare(c{1}, 'noclearall', 'nograph');
    MCMC_RECORD = false;
    write_case(c{1}, outdir, stock_status, evalin('base', 'estim_params_'), evalin('base', 'M_'));   % (dynare runs in the base workspace)
    fprintf('make_fixtures: case %s written\n', c{1});
end
fprintf('make_fixtures: done\n');

%% local functions
function write_case(name, outdir, stock_status, raw_estim_params, raw_M)
global TRACE MCMC_NORMALS MCMC_ITER
S = load(fullfile(name, 'method_of_moments', [name '_mom_results.mat']));
[oo, o, M, ep, b] = deal(S.oo_, S.options_mom_, S.M_, S.estim_params_, S.bayestopt_);
mode = load(fullfile(name, 'method_of_moments', [name '_mode.mat']));
bayesian = any(b.pshape > 0);
names = b.name;
% the starting values and the bounds, by the lines of +mom/run.m
[x0, ~, ~, lb, ub] = set_prior(raw_estim_params, raw_M, o);
if o.use_calibration_initialization   % the calibrated parameters are those of M_ after the run, which doesn't search in this case
    x0 = do_parameter_initialization(ep, get_all_parameters(ep, raw_M), x0);
end
if bayesian
    B = prior_bounds(b, o.prior_trunc);
    B.lb = max(B.lb, lb);
    B.ub = min(B.ub, ub);
else
    B.lb = lb;
    B.ub = ub;
end
B = mom.set_correct_bounds_for_stderr_corr(ep, B);
fid = open_csv(outdir, ['fixtures_' name '.csv'], ['IRF matching, case ' name], stock_status);
fprintf(fid, 'quantity,index,name,value\n');
put(fid, 'x0', x0, names);
put(fid, 'lb', B.lb, names);
put(fid, 'ub', B.ub, names);
put(fid, 'data_moments', oo.mom.data_moments);
put(fid, 'irf_index', o.mom.irfIndex);
put(fid, 'horizon', o.irf);
[i, j, v] = find(oo.mom.weighting_info.W);
put(fid, 'W_row', i); put(fid, 'W_column', j); put(fid, 'W_value', v);
put(fid, 'Winv_logdet', oo.mom.weighting_info.Winv_logdet);
put(fid, 'mode', mode.xparam1, names);
put(fid, 'fval', mode.fval);
if o.cova_compute
    put(fid, 'hessian', mode.hh);
    if bayesian
        invhess = oo.mom.posterior.optimization.Variance;
        put(fid, 'laplace', oo.mom.MarginalDensity.LaplaceApproximation);
    else
        % the lines of +mom/run.m, which keeps the standard errors only
        hsd = sqrt(diag(mode.hh));
        invhess = inv(mode.hh./(hsd*hsd'))./(hsd*hsd');
    end
    put(fid, 'covariance', invhess);
    put(fid, 'std', sqrt(diag(invhess)), names);
end
put(fid, 'Q', oo.mom.Q);
put(fid, 'model_moments', oo.mom.model_moments);
put(fid, 'irf_model_varobs', oo.mom.irf_model_varobs);
if o.order == 1 && isfield(o, 'mh_replic') && o.mh_replic > 0
    write_mcmc(fid, name, outdir, stock_status, oo, o, M, b, MCMC_NORMALS, MCMC_ITER);
end
fclose(fid);
if ~isempty(TRACE)
    fid = open_csv(outdir, ['trace_' name '.csv'], ['the evaluations of the objective by newrat and csminwel, in order, case ' name], stock_status);
    fprintf(fid, '%s,fval,info1,info4\n', strjoin(strrep(names', ', ', ' '), ','));
    fprintf(fid, [strjoin(repmat({'%.17g'}, 1, numel(names) + 3), ',') '\n'], TRACE');
    fclose(fid);
end
if strcmp(name, 'rbc_mcmc'), return; end
% the objective at fixed points
f = @(x, options) evaluate(x, oo, options, M, ep, b, B);
fid = open_csv(outdir, ['points_' name '.csv'], ['the objective of IRF matching at fixed points, case ' name], stock_status);
fprintf(fid, 'point,variant,quantity,index,value\n');
if o.order == 1
    points = fixed_points(x0, mode.xparam1, B, names);
    relative = o;
    relative.relative_irf = true;
    for k = 1:size(points, 1)
        put_point(fid, points{k, 1}, 'plain', points{k, 2}, f(points{k, 2}, o));
        if k <= 3, put_point(fid, points{k, 1}, 'relative', points{k, 2}, f(points{k, 2}, relative)); end
    end
else
    points = fixed_points(x0, x0, B, names);
    % the shocks of irf.m: for each shock, for each replication, randn(horizon + drop, number of shocks)
    rng(20270106, 'twister');
    T = o.irf + o.drop;
    normals = zeros(0, M.exo_nbr + 2);
    for s = 1:M.exo_nbr
        for r = 1:o.replic
            normals = [normals; s*ones(T, 1), r*ones(T, 1), randn(T, M.exo_nbr)]; %#ok<AGROW>
        end
    end
    fz = open_csv(outdir, ['normals_' name '.csv'], 'the standard normal numbers of irf.m at order 2, before the Cholesky factor', stock_status);
    fprintf(fz, 'shock,replication,%s\n', strjoin(arrayfun(@(k) sprintf('z%d', k), 1:M.exo_nbr, 'UniformOutput', false), ','));
    fprintf(fz, ['%d,%d' repmat(',%.17g', 1, M.exo_nbr) '\n'], normals');
    fclose(fz);
    for pruning = [true false]
        for relative = [false true]
            v = o;
            v.pruning = pruning;
            v.relative_irf = relative;
            label = sprintf('pruning%d_relative%d', pruning, relative);
            for k = 1:3
                rng(20270106, 'twister');
                put_point(fid, points{k, 1}, label, points{k, 2}, f(points{k, 2}, v));
            end
        end
    end
end
fclose(fid);
end

function r = evaluate(x, oo, o, M, ep, b, B)
[fval, info, ~, ~, ~, Q, moments] = mom.objective_function(x, oo.mom.data_moments, oo.mom.weighting_info, o, M, ep, b, B, oo.dr, oo.steady_state, ...
                                                           oo.exo_steady_state, oo.exo_det_steady_state);
r = struct('fval', fval, 'info1', info(1), 'info4', 0, 'Q', Q, 'moments', moments);
if info(1) ~= 0, r.info4 = info(4); end
end

function points = fixed_points(x0, x1, B, names)
% the starting values, the end of the search, points around it (within the bounds), points outside each bound, and for NKM a point without a unique
% solution (a weak response of the interest rate to inflation)
points = {'start', x0; 'end', x1};
s = RandStream('mt19937ar', 'Seed', 7);
for k = 1:4
    x = x1 .* (1 + 0.15*(2*rand(s, numel(x1), 1) - 1));
    x = max(min(x, B.ub - 1e-6), B.lb + 1e-6);
    points(end+1, :) = {sprintf('near%d', k), x}; %#ok<AGROW>
end
i = find(isfinite(B.lb), 1);
if ~isempty(i), x = x1; x(i) = B.lb(i) - 0.1; points(end+1, :) = {'below', x}; end
i = find(isfinite(B.ub), 1);
if ~isempty(i), x = x1; x(i) = B.ub(i) + 0.2; points(end+1, :) = {'above', x}; end
i = find(strcmp(names, 'phipi'));
if ~isempty(i), x = x1; x(i) = 0.6; points(end+1, :) = {'indeterminate', x}; end
end

function put_point(fid, point, variant, x, r)
r.x = x;
for q = {'x', 'fval', 'info1', 'info4', 'Q', 'moments'}
    v = r.(q{1});
    for k = 1:numel(v)
        fprintf(fid, '%s,%s,%s,%d,%.17g\n', point, variant, q{1}, k, v(k));
    end
end
end

function write_mcmc(fid, name, outdir, stock_status, oo, o, M, b, normals, iterations)
npar = numel(b.name);
put(fid, 'jscale', b.jscale, b.name);
put(fid, 'mhm', oo.mom.MarginalDensity.ModifiedHarmonicMean);
for q = {'mean', 'median', 'variance', 'hpdinf', 'hpdsup'}
    put(fid, ['posterior_' q{1}], cellfun(@(n) oo.mom.(['posterior_' q{1}]).parameters.(n), b.name), b.name);
end
put(fid, 'posterior_deciles', cell2mat(cellfun(@(n) oo.mom.posterior_deciles.parameters.(n)(:)', b.name, 'UniformOutput', false)));
put(fid, 'metropolis_mean', oo.mom.posterior.metropolis.mean, b.name);
put(fid, 'metropolis_Variance', oo.mom.posterior.metropolis.Variance);
[~, covariance] = compute_mh_covariance_matrix(M.fname, M.dname);
put(fid, 'mh_covariance', covariance);
fz = open_csv(outdir, ['normals_' name '.csv'], ['the standard normal vectors of rand_multivariate_normal, in order, case ' name], stock_status);
fprintf(fz, '%s\n', strjoin(arrayfun(@(k) sprintf('z%d', k), 1:npar, 'UniformOutput', false), ','));
fprintf(fz, [strjoin(repmat({'%.17g'}, 1, npar), ',') '\n'], normals');
fclose(fz);
fz = open_csv(outdir, ['iterations_' name '.csv'], ['each proposal, chain after chain: log posterior kernel and uniform (NaN: none drawn), case ' name], stock_status);
fprintf(fz, 'logpost,u\n');
fprintf(fz, '%.17g,%.17g\n', iterations');
fclose(fz);
fz = open_csv(outdir, ['chains_' name '.csv'], ['the draws (x2, logpo2 of the mh files), case ' name], stock_status);
fprintf(fz, 'block,%s,logpost\n', strjoin(b.name', ','));
for k = 1:o.mh_nblck
    s = load(fullfile(name, 'metropolis', sprintf('%s_mh1_blck%d.mat', name, k)));
    fprintf(fz, ['%d,' strjoin(repmat({'%.17g'}, 1, npar + 1), ',') '\n'], [k*ones(size(s.x2, 1), 1) s.x2 s.logpo2]');
end
fclose(fz);
end

function put(fid, quantity, v, names)
v = full(v(:));
for k = 1:numel(v)
    n = '';
    if nargin > 3, n = strrep(names{k}, ', ', ' '); end
    fprintf(fid, '%s,%d,%s,%.17g\n', quantity, k, n, v(k));
end
end

function fid = open_csv(outdir, file, what, stock_status)
fid = fopen(fullfile(outdir, file), 'w');
fx('header', fid, what, 'make_fixtures.m', stock_status);
end

function record_optimizer(root)
make_copy(fullfile(root, 'optimization', 'penalty_objective_function.m'), sprintf('if info(1)\n    fval = base_penalty + info(4);\nend'), ...
          sprintf(['if info(1)\n    fval = base_penalty + info(4);\nend\n' ...
                   'global TRACE; info4_ = 0; if numel(info) >= 4, info4_ = info(4); end\n' ...
                   'TRACE(end+1, :) = [x(:)'' fval info(1) info4_];\n']));
end

function record_mcmc(root)
make_copy(fullfile(root, 'distributions', 'rand_multivariate_normal.m'), 'draw = Mean + randn(1,n) * Sigma_upper_chol;', ...
          sprintf(['global MCMC_RECORD MCMC_NORMALS\nz_ = randn(1,n);\n' ...
                   'if isequal(MCMC_RECORD, true), MCMC_NORMALS(end+1, :) = z_; end\ndraw = Mean + z_ * Sigma_upper_chol;']));
make_copy(fullfile(root, 'estimation', 'posterior_sampler_iteration.m'), ...
          sprintf('    r = logpost-last_posterior;\n    if (logpost > -inf) && (log(rand) < r)'), ...
          sprintf(['    r = logpost-last_posterior;\n    global MCMC_RECORD MCMC_ITER\n    u_ = NaN;\n    if (logpost > -inf), u_ = rand; end\n' ...
                   '    if isequal(MCMC_RECORD, true), MCMC_ITER(end+1, :) = [logpost u_]; end\n    if (logpost > -inf) && (log(u_) < r)']));
end

function make_copy(original, anchor, replacement)
src = fileread(original);
assert(numel(strfind(src, anchor)) == 1, 'anchor not found once in %s', original);
[~, name] = fileparts(original);
fid = fopen([name '.m'], 'w');
fwrite(fid, strrep(src, anchor, replacement));
fclose(fid);
end
