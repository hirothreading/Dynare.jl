% Fixtures for the MCMC parity test (see README.md). Run it through run_matlab.sh. Uses MATLAB
% Dynare 7.2 routines only; no expected values are typed in here.
%
% Two Dynare routines are replaced by copies written into the (temporary) current folder, which
% MATLAB uses instead of the originals. Each copy draws the same random numbers in the same order
% as the original, and records them:
% - distributions/rand_multivariate_normal.m records each standard normal vector it draws (the
%   proposals and the chains' initial points), and each new Cholesky factor it is given;
% - estimation/posterior_sampler_iteration.m records, for each proposal, its log posterior kernel
%   and the uniform of the acceptance test (NaN where MATLAB draws none: proposals outside the
%   bounds or with an infinite kernel).
% Recording is switched off for the long run (fs2000_default), which only needs its results.
%
% Cases (MCMC_ONLY=<case> runs one of them):
% - fs2000_replay:  fs2000_rho005, newrat mode, riccati_tol = -1 (the full Kalman filter in every
%                   period, as Dynare.jl), 2 chains of 2000 draws; everything recorded.
% - fs2000_one_chain: as fs2000_replay with one chain of 1000 draws (mh_nblocks = 1: the chain
%                   starts at the mode, without drawing an initial point).
% - fs2000_default: fs2000_rho005, MATLAB's defaults (riccati_tol = 1e-6), 2 chains of 20000
%                   draws; results only, with batch-means standard errors of the posterior means.
% - nkm_replay:     NKM with the OccBin piecewise Kalman filter, from MATLAB's newrat end point
%                   (mode_file, mode_compute = 0), proposal covariance from the prior
%                   variances (its Hessian there is not positive definite), mh_jscale = 0.2,
%                   2 chains of 300 draws; everything recorded.

% Runs stock Dynare 7.2 (../_common/use_stock_dynare72.m: the .orig-72 copies of the locally patched files of the install,
% PORTING_STATUS.md, "Local patches in the Dynare 7.2 installs"); the status text goes into the header of each fixture.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
outdir = getenv('OUT_DIR');
only = getenv('MCMC_ONLY');
dynare_config();   % puts Dynare's subfolders on the path, as dynare does
dynare_root = fileparts(which('dynare'));

make_copy(fullfile(dynare_root, 'distributions', 'rand_multivariate_normal.m'), ...
          'draw = Mean + randn(1,n) * Sigma_upper_chol;', ...
          sprintf(['global MCMC_RECORD MCMC_NORMALS MCMC_SIGMAS\n' ...
                   'z_ = randn(1,n);\n' ...
                   'if isequal(MCMC_RECORD, true)\n' ...
                   '    MCMC_NORMALS(end+1, :) = z_;\n' ...
                   '    if isempty(MCMC_SIGMAS) || ~isequal(MCMC_SIGMAS{end}, Sigma_upper_chol), MCMC_SIGMAS{end+1} = Sigma_upper_chol; end\n' ...
                   'end\n' ...
                   'draw = Mean + z_ * Sigma_upper_chol;']));
make_copy(fullfile(dynare_root, 'estimation', 'posterior_sampler_iteration.m'), ...
          sprintf('    r = logpost-last_posterior;\n    if (logpost > -inf) && (log(rand) < r)'), ...
          sprintf(['    r = logpost-last_posterior;\n' ...
                   '    global MCMC_RECORD MCMC_ITER\n' ...
                   '    u_ = NaN;\n' ...
                   '    if (logpost > -inf), u_ = rand; end\n' ...
                   '    if isequal(MCMC_RECORD, true), MCMC_ITER(end+1, :) = [logpost u_]; end\n' ...
                   '    if (logpost > -inf) && (log(u_) < r)']));
clear functions
rehash
assert(startsWith(which('rand_multivariate_normal'), pwd), 'the copy of rand_multivariate_normal is not used');
assert(startsWith(which('posterior_sampler_iteration'), pwd), 'the copy of posterior_sampler_iteration is not used');

if isempty(only) || strcmp(only, 'fs2000_replay')
    run_case('fs2000_replay', 'fs2000_rho005', ...
             'estimation(datafile=''fs2000_data.csv'', nobs=192, mh_replic=2000, plot_priors=0, nograph);', ...
             'options_.riccati_tol = -1;', true, outdir, stock_status);
end
if isempty(only) || strcmp(only, 'fs2000_one_chain')
    run_case('fs2000_one_chain', 'fs2000_rho005', ...
             'estimation(datafile=''fs2000_data.csv'', nobs=192, mh_replic=1000, mh_nblocks=1, plot_priors=0, nograph);', ...
             'options_.riccati_tol = -1;', true, outdir, stock_status);
end
if isempty(only) || strcmp(only, 'fs2000_default')
    run_case('fs2000_default', 'fs2000_rho005', ...
             'estimation(datafile=''fs2000_data.csv'', nobs=192, mh_replic=20000, plot_priors=0, nograph);', ...
             '', false, outdir, stock_status);
end
if isempty(only) || strcmp(only, 'nkm_replay')
    % mode file at MATLAB's newrat end point (../occbin_nkm/fixtures_mode.csv); hh is not used
    % (mcmc_jumping_covariance = prior_variance)
    t = readtable('fixtures_mode.csv', 'CommentStyle', '#', 'TextType', 'string');
    t = t(t.point == "newrat_end" & t.quantity == "param", :);
    xparam1 = t.value;
    parameter_names = cellstr(t.name);
    hh = eye(numel(xparam1));
    save('nkm_mcmc_mode.mat', 'xparam1', 'hh', 'parameter_names');
    run_case('nkm_replay', 'nkm_pkf_mcmc', '', '', true, outdir, stock_status);
end
fprintf('make_fixtures: done\n');

function make_copy(original, anchor, replacement)
src = fileread(original);
assert(numel(strfind(src, anchor)) == 1, 'anchor not found in %s', original);
[~, name, ext] = fileparts(original);
fid = fopen([name ext], 'w');
fwrite(fid, strrep(src, anchor, replacement));
fclose(fid);
end

function run_case(name, modname, estimation_line, verbatim, do_record, outdir, stock_status)
global M_ options_ oo_ estim_params_ bayestopt_ MCMC_RECORD MCMC_NORMALS MCMC_SIGMAS MCMC_ITER
% a copy of the .mod file whose estimation statement is replaced (if estimation_line is given),
% with MATLAB's parallel sampler switched off so that the copies above record every draw
src = fileread([modname '.mod']);
lines = splitlines(src);
k = find(startsWith(strtrim(lines), 'estimation('));
assert(numel(k) == 1, 'one estimation statement expected in %s.mod', modname);
if ~isempty(estimation_line)
    lines{k} = estimation_line;
end
lines{k} = sprintf('verbatim;\noptions_.parallel_info.use_pct.estimation.sampler = false;\n%s\nend;\n%s', verbatim, lines{k});
fid = fopen([name '.mod'], 'w');
fprintf(fid, '%s\n', strjoin(lines, newline));
fclose(fid);
MCMC_RECORD = do_record;
MCMC_NORMALS = [];
MCMC_SIGMAS = {};
MCMC_ITER = [];
dynare(name, 'noclearall', 'nograph')
MCMC_RECORD = false;

npar = numel(bayestopt_.name);
nblck = options_.mh_nblck;
replic = options_.mh_replic;
metropolis = fullfile(M_.dname, 'metropolis');
record = load_last_mh_history_file(metropolis, M_.fname);
assert(record.MhDraws(1, 2) == 1, 'one draw file per chain expected');
bounds = prior_bounds(bayestopt_, options_.prior_trunc);

fid = fopen(fullfile(outdir, ['fixtures_' name '.csv']), 'w');
fprintf(fid, '# MCMC of MATLAB Dynare 7.2''s estimation command, case %s (see README.md). Written by make_fixtures.m; do not edit.\n', name);
fprintf(fid, '# Dynare %s, MATLAB %s, %s, %s\n', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
fprintf(fid, '# Dynare files: %s\n', stock_status);
fprintf(fid, 'quantity,index,name,value\n');
put = @(q, i, n, v) fprintf(fid, '%s,%d,%s,%.17g\n', q, i, n, v);
put('npar', 0, '', npar); put('nblck', 0, '', nblck); put('replic', 0, '', replic);
put('mh_drop', 0, '', options_.mh_drop); put('mh_conf_sig', 0, '', options_.mh_conf_sig);
put('mh_init_scale_factor', 0, '', options_.mh_init_scale_factor);
put('MaxNumberOfBytes', 0, '', options_.MaxNumberOfBytes);
put('harmonic_mean_tolerance', 0, '', options_.marginal_data_density.harmonic_mean.tolerance);
put('log_marginal_density_mhm', 0, '', oo_.MarginalDensity.ModifiedHarmonicMean);
for b = 1:nblck
    put('acceptance_ratio', b, '', record.AcceptanceRatio(b));
end
xparam1 = oo_.posterior.optimization.mode;
invhess = options_.posterior_sampler_options.current_options.invhess;
for i = 1:npar
    [type, pname] = type_and_name(i, M_, estim_params_);
    put('start', i, bayestopt_.name{i}, xparam1(i));
    put('jscale', i, bayestopt_.name{i}, bayestopt_.jscale(i));
    put('lb', i, bayestopt_.name{i}, bounds.lb(i));
    put('ub', i, bayestopt_.name{i}, bounds.ub(i));
    put('posterior_mean', i, bayestopt_.name{i}, oo_.posterior_mean.(type).(pname));
    put('posterior_median', i, bayestopt_.name{i}, oo_.posterior_median.(type).(pname));
    put('posterior_variance', i, bayestopt_.name{i}, oo_.posterior_variance.(type).(pname));
    put('posterior_hpdinf', i, bayestopt_.name{i}, oo_.posterior_hpdinf.(type).(pname));
    put('posterior_hpdsup', i, bayestopt_.name{i}, oo_.posterior_hpdsup.(type).(pname));
    deciles = oo_.posterior_deciles.(type).(pname);
    for d = 1:9
        put(sprintf('posterior_decile_%d', d), i, bayestopt_.name{i}, deciles(d));
    end
    for j = 1:npar
        put('invhess', (i - 1) * npar + j, '', invhess(i, j));
    end
end
% kept draws: batch-means standard error of each posterior mean (50 batches per chain)
first = max(1, floor(options_.mh_drop * replic) + 1);
se2 = zeros(npar, 1);
for b = 1:nblck
    s = load(fullfile(metropolis, sprintf('%s_mh1_blck%d.mat', M_.fname, b)), 'x2');
    x = s.x2(first:end, :);
    nb = floor(size(x, 1) / 50);
    bm = zeros(50, npar);
    for k = 1:50
        bm(k, :) = mean(x((k - 1) * nb + 1:k * nb, :), 1);
    end
    se2 = se2 + var(bm, 0, 1)' / 50;
end
for i = 1:npar
    put('posterior_mean_se', i, bayestopt_.name{i}, sqrt(se2(i)) / nblck);
end
for k = 1:numel(MCMC_SIGMAS)
    S = MCMC_SIGMAS{k};
    for i = 1:npar
        for j = 1:npar
            put(sprintf('sigma_upper_chol_%d', k), (i - 1) * npar + j, '', S(i, j));
        end
    end
end
fclose(fid);

if do_record
    % every standard normal vector, in the order drawn
    fid = fopen(fullfile(outdir, ['normals_' name '.csv']), 'w');
    fprintf(fid, '# Standard normal vectors drawn by rand_multivariate_normal, in order, case %s. Written by make_fixtures.m; do not edit.\n', name);
    fprintf(fid, '# Dynare files: %s\n', stock_status);
    fprintf(fid, '%s\n', strjoin(arrayfun(@(k) sprintf('z%d', k), 1:npar, 'UniformOutput', false), ','));
    fprintf(fid, [strjoin(repmat({'%.17g'}, 1, npar), ',') '\n'], MCMC_NORMALS');
    fclose(fid);
    % each proposal: its log posterior kernel and the uniform of the acceptance test
    assert(size(MCMC_ITER, 1) == nblck * replic, 'one record per iteration expected');
    fid = fopen(fullfile(outdir, ['iterations_' name '.csv']), 'w');
    fprintf(fid, '# Each proposal of the MCMC, chain after chain, case %s: log posterior kernel and uniform of the acceptance test (NaN: none drawn). Written by make_fixtures.m; do not edit.\n', name);
    fprintf(fid, '# Dynare files: %s\n', stock_status);
    fprintf(fid, 'block,iter,logpost,u\n');
    for b = 1:nblck
        for t = 1:replic
            r = MCMC_ITER((b - 1) * replic + t, :);
            fprintf(fid, '%d,%d,%.17g,%.17g\n', b, t, r(1), r(2));
        end
    end
    fclose(fid);
    % the chains, as MATLAB stored them
    fid = fopen(fullfile(outdir, ['chains_' name '.csv']), 'w');
    fprintf(fid, '# Draws of the MCMC (x2, logpo2 of the mh files), case %s. Written by make_fixtures.m; do not edit.\n', name);
    fprintf(fid, '# Dynare files: %s\n', stock_status);
    fprintf(fid, 'block,iter,%s,logpost\n', strjoin(bayestopt_.name', ','));
    for b = 1:nblck
        s = load(fullfile(metropolis, sprintf('%s_mh1_blck%d.mat', M_.fname, b)), 'x2', 'logpo2');
        fprintf(fid, ['%d,%d,' strjoin(repmat({'%.17g'}, 1, npar + 1), ',') '\n'], [b * ones(replic, 1) (1:replic)' s.x2 s.logpo2]');
    end
    fclose(fid);
end
fprintf('make_fixtures: case %s written\n', name);
end

function [type, name] = type_and_name(ip, M_, estim_params_)
nvx = estim_params_.nvx;
assert(estim_params_.nvn == 0 && estim_params_.ncx == 0 && estim_params_.ncn == 0, ...
       'only shock standard deviations and parameters are handled');
if ip <= nvx
    type = 'shocks_std';
    name = M_.exo_names{estim_params_.var_exo(ip, 1)};
else
    type = 'parameters';
    name = M_.param_names{estim_params_.param_vals(ip - nvx, 1)};
end
end
