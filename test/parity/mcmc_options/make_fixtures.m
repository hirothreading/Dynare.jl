% Fixtures for the parity test of the MCMC options of the estimation command (see README.md). Run it
% through run_matlab.sh. Uses MATLAB Dynare 7.2 routines only; no expected value is typed in here.
%
% Dynare routines replaced by copies written into the (temporary) current folder, which MATLAB uses
% instead of the originals. Each copy draws the same random numbers in the same order as the
% original and records them (or what it selects):
% - distributions/rand_multivariate_normal.m: each standard normal vector (tuning, initial points,
%   proposals);
% - estimation/posterior_sampler_iteration.m: each proposal's log posterior kernel and the uniform of
%   its acceptance test (NaN where none is drawn);
% - estimation/calibrate_mh_scale_parameter.m (mh_tune_jscale): the same for each tuning proposal,
%   and the scale after each update;
% - estimation/get_posterior_subsample.m: the two uniforms of each sub-draw (chain, draw) and the
%   parameter draws it returns, per call (bayesian_irf, moments_varendo, prior_posterior_statistics);
% - estimation/prior_posterior_statistics_core.m: the parameter draw of each smoother/forecast run
%   and the standard normal shocks of each PointForecast path (simulate_posterior_forecasts).
%
% Cases (MO_ONLY=<case>[,<case>...] runs some): mo_tune_a, mo_tune_b, mo_tune_c (mh_tune_jscale), mo_load
% (two sessions: the second with load_mh_file), mo_post and mo_post1 (bayesian_irf, moments_varendo,
% forecast after the MCMC). Every case: fs2000_rho005 at the mode of ../mode_file (mode_compute = 0),
% riccati_tol = -1 (MATLAB's full Kalman filter in every period, as Dynare.jl), MATLAB's parallel
% sampler switched off so that the copies see every draw.

% Runs stock Dynare 7.2 (../_common/use_stock_dynare72.m: the .orig-72 copies of the locally patched files of the install,
% PORTING_STATUS.md, "Local patches in the Dynare 7.2 installs"); the status text goes into the header of each fixture.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
outdir = getenv('OUT_DIR');
only = getenv('MO_ONLY');
dynare_config();
dynare_root = fileparts(which('dynare'));

make_copy(fullfile(dynare_root, 'distributions', 'rand_multivariate_normal.m'), ...
          {'draw = Mean + randn(1,n) * Sigma_upper_chol;', ...
           sprintf(['global MO_REC MO_NORMALS\n' ...
                    'z_ = randn(1,n);\n' ...
                    'if isequal(MO_REC, true), MO_NORMALS(end+1, :) = z_; end\n' ...
                    'draw = Mean + z_ * Sigma_upper_chol;'])});
make_copy(fullfile(dynare_root, 'estimation', 'posterior_sampler_iteration.m'), ...
          {sprintf('    r = logpost-last_posterior;\n    if (logpost > -inf) && (log(rand) < r)'), ...
           sprintf(['    r = logpost-last_posterior;\n' ...
                    '    global MO_REC MO_ITER\n' ...
                    '    u_ = NaN;\n' ...
                    '    if (logpost > -inf), u_ = rand; end\n' ...
                    '    if isequal(MO_REC, true), MO_ITER(end+1, :) = [logpost u_]; end\n' ...
                    '    if (logpost > -inf) && (log(u_) < r)'])});
make_copy(fullfile(dynare_root, 'estimation', 'calibrate_mh_scale_parameter.m'), ...
          {'    if logpo0>-inf && log(rand)<logpo0-logpo1', ...
           sprintf(['    global MO_REC MO_TUNE\n' ...
                    '    u_ = NaN;\n' ...
                    '    if logpo0>-inf, u_ = rand; end\n' ...
                    '    if isequal(MO_REC, true), MO_TUNE(end+1, :) = [logpo0 u_]; end\n' ...
                    '    if logpo0>-inf && log(u_)<logpo0-logpo1'])}, ...
          {'        jsux = 0; jj = 0;', ...
           sprintf(['        global MO_SCALES\n' ...
                    '        MO_SCALES(end+1, :) = [j Scale correction r1 r2];\n' ...
                    '        jsux = 0; jj = 0;'])});
make_copy(fullfile(dynare_root, 'estimation', 'get_posterior_subsample.m'), ...
          {sprintf('        ChainNumber = ceil(rand*options_.mh_nblck);\n        DrawNumber  = ceil(rand*NumberOfDraws);'), ...
           sprintf(['        u1_ = rand; u2_ = rand;\n' ...
                    '        global MO_SUBU MO_SUBDRAWS\n' ...
                    '        MO_SUBU(end+1, :) = [numel(MO_SUBDRAWS)+1 iter u1_ u2_];\n' ...
                    '        ChainNumber = ceil(u1_*options_.mh_nblck);\n' ...
                    '        DrawNumber  = ceil(u2_*NumberOfDraws);'])}, ...
          {sprintf('        old_mhblck = mhblck;\n    end'), ...
           sprintf(['        old_mhblck = mhblck;\n    end\n' ...
                    '    global MO_SUBDRAWS\n' ...
                    '    MO_SUBDRAWS{end+1} = pdraws;'])});
make_copy(fullfile(dynare_root, 'estimation', 'prior_posterior_statistics_core.m'), ...
          {'        deep = x(b,:);', ...
           sprintf(['        deep = x(b,:);\n' ...
                    '        global MO_PPSDRAWS\n' ...
                    '        MO_PPSDRAWS(end+1, :) = deep;'])}, ...
          {'        e = randn(nxs,n,horizon);', ...
           sprintf(['        e = randn(nxs,n,horizon);\n' ...
                    '        setappdata(0, ''MO_FCNORM'', [getappdata(0, ''MO_FCNORM''); e(:)'']);'])});
clear functions
rehash
for f = {'rand_multivariate_normal', 'posterior_sampler_iteration', 'calibrate_mh_scale_parameter', ...
         'get_posterior_subsample', 'prior_posterior_statistics_core'}
    assert(startsWith(which(f{1}), pwd), 'the copy of %s is not used', f{1});
end

if isempty(only) || any(strcmp(strsplit(only, ','), 'mo_tune_a'))
    % converges (c1, c2 widened so that five steps in a row can meet them)
    run_case('mo_tune_a', '', 'options_.mh_tune_jscale.stepsize = 100; options_.mh_tune_jscale.maxiter = 3000; options_.mh_tune_jscale.c1 = 0.1; options_.mh_tune_jscale.c2 = 0.1;', true, outdir, stock_status);
end
if isempty(only) || any(strcmp(strsplit(only, ','), 'mo_tune_b'))
    % stops at maxiter
    run_case('mo_tune_b', '', 'options_.mh_tune_jscale.stepsize = 100; options_.mh_tune_jscale.maxiter = 300;', true, outdir, stock_status);
end
if isempty(only) || any(strcmp(strsplit(only, ','), 'mo_tune_c'))
    % a huge guess: no proposal accepted in the first step, the scale is divided by 10
    run_case('mo_tune_c', '', 'options_.mh_tune_jscale.stepsize = 50; options_.mh_tune_jscale.maxiter = 200;', true, outdir, stock_status);
end
if isempty(only) || any(strcmp(strsplit(only, ','), 'mo_load'))
    % session 1, then its metropolis folder is copied to the fixtures, then session 2 (load_mh_file)
    run_case('mo_load', '', '', false, outdir, stock_status);
    mdir = fullfile(outdir, 'metropolis_mo_load');
    if ~isfolder(mdir), mkdir(mdir); end
    delete(fullfile(mdir, '*.mat'));
    for f = [dir(fullfile('mo_load', 'metropolis', 'mo_load_mh*_blck*.mat')); dir(fullfile('mo_load', 'metropolis', 'mo_load_mh_history_*.mat'))]'
        copyfile(fullfile(f.folder, f.name), fullfile(mdir, f.name));
    end
    src = fileread('mo_load.mod');
    assert(numel(strfind(src, 'mh_replic=300, mh_nblocks=2)')) == 1);
    fid = fopen('mo_load.mod', 'w'); fwrite(fid, strrep(src, 'mh_replic=300, mh_nblocks=2)', 'mh_replic=200, mh_nblocks=2, load_mh_file)')); fclose(fid);
    run_case('mo_load', '_2', '', true, outdir, stock_status);
end
if isempty(only) || any(strcmp(strsplit(only, ','), 'mo_post'))
    run_case('mo_post', '', '', false, outdir, stock_status);
end
if isempty(only) || any(strcmp(strsplit(only, ','), 'mo_post1'))
    run_case('mo_post1', '', '', false, outdir, stock_status);
end
fprintf('make_fixtures: done\n');

function make_copy(original, varargin)
src = fileread(original);
for k = 1:numel(varargin)
    anchor = varargin{k}{1};
    assert(numel(strfind(src, anchor)) == 1, 'anchor %d not found once in %s', k, original);
    src = strrep(src, anchor, varargin{k}{2});
end
[~, name, ext] = fileparts(original);
fid = fopen([name ext], 'w');
fwrite(fid, src);
fclose(fid);
end

function run_case(name, suffix, verbatim, record_mcmc, outdir, stock_status)
global M_ options_ oo_ estim_params_ bayestopt_ MO_REC MO_NORMALS MO_ITER MO_TUNE MO_SCALES MO_SUBU MO_SUBDRAWS MO_PPSDRAWS
fx('clear');
% the .mod file with MATLAB-only settings inserted before its estimation statement
% (written over the copy in the temporary folder, under the case's own name: the metropolis folder
% of mo_load must be mo_load/ for both sessions; the text is put back afterwards)
src = fileread([name '.mod']);
lines = splitlines(src);
k = find(startsWith(strtrim(lines), 'estimation('));
assert(numel(k) == 1, 'one estimation statement expected in %s.mod', name);
lines{k} = sprintf('verbatim;\noptions_.parallel_info.use_pct.estimation.sampler = false;\noptions_.riccati_tol = -1;\n%s\nend;\n%s', verbatim, lines{k});
fid = fopen([name '.mod'], 'w'); fprintf(fid, '%s\n', strjoin(lines, newline)); fclose(fid);
MO_REC = record_mcmc;
MO_NORMALS = []; MO_ITER = []; MO_TUNE = []; MO_SCALES = [];
MO_SUBU = []; MO_SUBDRAWS = {}; MO_PPSDRAWS = [];
setappdata(0, 'MO_FCNORM', []);   % (a global declared in the subfunction simulate_posterior_forecasts stayed empty)
t0 = tic;
dynare(name, 'noclearall', 'nograph')
elapsed = toc(t0);
MO_REC = false;
MO_FCNORM = getappdata(0, 'MO_FCNORM');
fid = fopen([name '.mod'], 'w'); fwrite(fid, src); fclose(fid);
tag = [name suffix];

npar = numel(bayestopt_.name);
nblck = options_.mh_nblck;
metropolis = fullfile(M_.dname, 'metropolis');
record = load_last_mh_history_file(metropolis, M_.fname);
assert(sum(record.MhDraws(:, 2)) == 1, 'one draw file per chain expected');
replic = sum(record.MhDraws(:, 1));
bounds = prior_bounds(bayestopt_, options_.prior_trunc);

fid = fopen(fullfile(outdir, ['fixtures_' tag '.csv']), 'w');
fprintf(fid, '# MCMC options of MATLAB Dynare 7.2''s estimation command, case %s (see README.md). Written by make_fixtures.m; do not edit.\n', tag);
fprintf(fid, '# Dynare %s, MATLAB %s, %s, %s; MATLAB run %.1f s\n', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')), elapsed);
fprintf(fid, '# Dynare files: %s\n', stock_status);
fprintf(fid, 'quantity,index,name,value\n');
put = @(q, i, n, v) fprintf(fid, '%s,%d,%s,%.17g\n', q, i, n, v);
put('npar', 0, '', npar); put('nblck', 0, '', nblck); put('replic', 0, '', replic);
put('session_replic', 0, '', options_.mh_replic);
put('mh_drop', 0, '', options_.mh_drop); put('mh_conf_sig', 0, '', options_.mh_conf_sig);
put('mh_init_scale_factor', 0, '', options_.mh_init_scale_factor);
put('MaxNumberOfBytes', 0, '', options_.MaxNumberOfBytes);
put('harmonic_mean_tolerance', 0, '', options_.marginal_data_density.harmonic_mean.tolerance);
put('mh_jscale', 0, '', options_.mh_jscale);
put('log_marginal_density_mhm', 0, '', oo_.MarginalDensity.ModifiedHarmonicMean);
if isempty(options_.sub_draws), put('sub_draws', 0, '', NaN); else, put('sub_draws', 0, '', options_.sub_draws); end
t = options_.mh_tune_jscale;
put('tune_status', 0, '', t.status);
if t.status
    put('tune_target', 0, '', t.target); put('tune_maxiter', 0, '', t.maxiter); put('tune_rho', 0, '', t.rho);
    put('tune_stepsize', 0, '', t.stepsize); put('tune_c1', 0, '', t.c1); put('tune_c2', 0, '', t.c2); put('tune_c3', 0, '', t.c3);
    if isempty(t.guess), put('tune_guess', 0, '', NaN); else, put('tune_guess', 0, '', t.guess); end
end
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
        put('proposal_chol', (i - 1) * npar + j, '', record.ProposalCovariance(i, j));
    end
    for b = 1:nblck
        put('last_parameters', (b - 1) * npar + i, '', record.LastParameters(b, i));
    end
end
for b = 1:nblck
    put('last_logpost', b, '', record.LastLogPost(b));
end
for k = 1:size(MO_SCALES, 1)
    put('tune_step_iteration', k, '', MO_SCALES(k, 1)); put('tune_step_scale', k, '', MO_SCALES(k, 2));
    put('tune_step_correction', k, '', MO_SCALES(k, 3)); put('tune_step_r1', k, '', MO_SCALES(k, 4));
    put('tune_step_r2', k, '', MO_SCALES(k, 5));
end
fclose(fid);

% the draws, as MATLAB stored them (all sessions)
fid = fopen(fullfile(outdir, ['chains_' tag '.csv']), 'w');
fprintf(fid, '# Draws of the MCMC (x2, logpo2 of the mh files, all sessions), case %s. Written by make_fixtures.m; do not edit.\n', tag);
fprintf(fid, 'block,iter,%s,logpost\n', strjoin(bayestopt_.name', ','));
for b = 1:nblck
    s = load(fullfile(metropolis, sprintf('%s_mh1_blck%d.mat', M_.fname, b)), 'x2', 'logpo2');
    fprintf(fid, ['%d,%d,' strjoin(repmat({'%.17g'}, 1, npar + 1), ',') '\n'], [b * ones(replic, 1) (1:replic)' s.x2 s.logpo2]');
end
fclose(fid);

if record_mcmc
    write_matrix(fullfile(outdir, ['normals_' tag '.csv']), MO_NORMALS, ...
                 sprintf('Standard normal vectors drawn by rand_multivariate_normal, in order (tuning, initial points, proposals), case %s.', tag), stock_status);
    write_matrix(fullfile(outdir, ['iterations_' tag '.csv']), MO_ITER, ...
                 sprintf('Each proposal of the MCMC, chain after chain, case %s: log posterior kernel, uniform of the acceptance test (NaN: none drawn).', tag), stock_status);
    if ~isempty(MO_TUNE)
        write_matrix(fullfile(outdir, ['tune_' tag '.csv']), MO_TUNE, ...
                     sprintf('Each proposal of calibrate_mh_scale_parameter, case %s: log posterior kernel, uniform of the acceptance test (NaN: none drawn).', tag), stock_status);
    end
end
if ~isempty(MO_SUBU)
    write_matrix(fullfile(outdir, ['subsample_' tag '.csv']), MO_SUBU, ...
                 sprintf('The uniforms of get_posterior_subsample, case %s: call, sub-draw, uniform of the chain, uniform of the draw (calls in order: bayesian_irf, moments_varendo, prior_posterior_statistics).', tag), stock_status);
    D = [];
    for c = 1:numel(MO_SUBDRAWS)
        D = [D; c * ones(size(MO_SUBDRAWS{c}, 1), 1) (1:size(MO_SUBDRAWS{c}, 1))' MO_SUBDRAWS{c}]; %#ok<AGROW>
    end
    write_matrix(fullfile(outdir, ['subdraws_' tag '.csv']), D, ...
                 sprintf('The parameter draws returned by get_posterior_subsample, case %s: call, sub-draw, parameters (MATLAB''s order).', tag), stock_status);
end
if ~isempty(MO_PPSDRAWS)
    write_matrix(fullfile(outdir, ['ppsdraws_' tag '.csv']), MO_PPSDRAWS, ...
                 sprintf('The parameter draw of each run of prior_posterior_statistics_core (smoother, forecasts), case %s (MATLAB''s order).', tag), stock_status);
end
if ~isempty(MO_FCNORM)
    write_matrix(fullfile(outdir, ['fcnormals_' tag '.csv']), MO_FCNORM, ...
                 sprintf('The shocks randn(nxs,1,horizon) of each PointForecast path (column-major), draw after draw, case %s.', tag), stock_status);
end
% the posterior objects of oo_, one row per array: path,size1,size2,values (column-major)
fid = fopen(fullfile(outdir, ['oo_' tag '.csv']), 'w');
fx('header', fid, sprintf('Posterior objects of oo_, case %s: one row per array, path,rows,columns,values (column-major); density fields left out.', tag), 'make_fixtures.m', stock_status);
for f = {'PosteriorIRF', 'PosteriorTheoreticalMoments', 'MeanForecast', 'PointForecast'}
    if isfield(oo_, f{1})
        dump_struct(fid, f{1}, oo_.(f{1}));
    end
end
% the smoother after the MCMC: the posterior mean only (a check of the draws it ran at)
for f = {'SmoothedVariables', 'SmoothedShocks'}
    if isfield(oo_, f{1}) && isfield(oo_.(f{1}), 'Mean')
        dump_struct(fid, [f{1} '.Mean'], oo_.(f{1}).Mean);
    end
end
fprintf(fid, 'varlist,%d,%d,%s\n', numel(options_.varlist), 1, strjoin(options_.varlist', ','));
fclose(fid);
fprintf('make_fixtures: case %s written\n', tag);
end

function dump_struct(fid, path, s)
if isstruct(s)
    for f = fieldnames(s)'
        if strcmp(f{1}, 'density'), continue, end
        dump_struct(fid, [path '.' f{1}], s.(f{1}));
    end
elseif iscell(s)
    for k = 1:numel(s)
        dump_struct(fid, sprintf('%s{%d}', path, k), s{k});
    end
elseif isnumeric(s) || islogical(s)
    fx('row', fid, sprintf('%s,%d,%d', path, size(s, 1), size(s, 2)), double(s));
end
end

function write_matrix(file, M, what, stock_status)
fid = fopen(file, 'w');
fx('header', fid, what, 'make_fixtures.m', stock_status);
for k = 1:size(M, 1)
    fx('row', fid, sprintf('%d', k), M(k, :));
end
fclose(fid);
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
