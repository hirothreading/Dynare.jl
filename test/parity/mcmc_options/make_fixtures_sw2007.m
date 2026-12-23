% Fixtures for the Smets and Wouters (2007) cases of the parity test of the MCMC options of the
% estimation command (see README.md, section "Smets and Wouters (2007)"). Run it through
% run_matlab_sw2007.sh. Uses MATLAB Dynare 7.2 routines only; no expected value is typed in here.
%
% The same recording as make_fixtures.m (the fs2000 cases): copies of five Dynare routines are
% written into the (temporary) current folder, which MATLAB uses instead of the originals; each
% draws the same random numbers in the same order as the original and records them:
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
% Cases (SW_ONLY=<case>[,<case>...] runs some): sw_tune_a, sw_tune_b (mh_tune_jscale), sw_load (two
% sessions: the second with load_mh_file), sw_post and sw_post1 (bayesian_irf, moments_varendo,
% forecast after the MCMC). Every case: ../sw2007/sw2007_common.inc, default set-up, at the mode of
% ../mode_file/sw_newrat_mode.mat (mode_compute = 0); MATLAB's default options (riccati_tol = 1e-6
% included); MATLAB's parallel sampler switched off so that the copies see every draw.
%
% Output, per case <tag>: <tag>.csv (two '#' lines; rows 'quantity,values...' for the options and
% scalars; 'names,...' the estimated parameters in MATLAB's order; 'varlist,...'; and an index
% 'array,<name>,<offset>,<rows>,<columns>' of the arrays in <tag>.f64: float64, little endian,
% column-major, one after the other, offsets in numbers of float64), next to <tag>.csv.

% Runs stock Dynare 7.2 (../_common/use_stock_dynare72.m: the .orig-72 copies of the locally patched files of the install,
% PORTING_STATUS.md, "Local patches in the Dynare 7.2 installs"); the status text goes into the header of each fixture.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
outdir = getenv('OUT_DIR');
only = getenv('SW_ONLY');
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

if isempty(only) || any(strcmp(strsplit(only, ','), 'sw_tune_a'))
    % mh_tune_jscale=0.3, mh_tune_guess=0.3; c1, c2 widened so that five steps in a row can meet them
    % (the convergence test of calibrate_mh_scale_parameter.m)
    run_case('sw_tune_a', '', 'options_.mh_tune_jscale.stepsize = 20; options_.mh_tune_jscale.maxiter = 200; options_.mh_tune_jscale.c1 = 0.35; options_.mh_tune_jscale.c2 = 0.35;', true, outdir, stock_status);
end
if isempty(only) || any(strcmp(strsplit(only, ','), 'sw_tune_b'))
    % MATLAB's default target and guess (2.38/sqrt(npar)); stops at maxiter
    run_case('sw_tune_b', '', 'options_.mh_tune_jscale.stepsize = 25; options_.mh_tune_jscale.maxiter = 50;', true, outdir, stock_status);
end
if isempty(only) || any(strcmp(strsplit(only, ','), 'sw_load'))
    % session 1, then its metropolis folder is copied to the fixtures, then session 2 (load_mh_file)
    run_case('sw_load', '', '', false, outdir, stock_status);
    mdir = fullfile(outdir, 'metropolis_sw_load');
    if ~isfolder(mdir), mkdir(mdir); end
    delete(fullfile(mdir, '*.mat'));
    for f = [dir(fullfile('sw_load', 'metropolis', 'sw_load_mh*_blck*.mat')); dir(fullfile('sw_load', 'metropolis', 'sw_load_mh_history_*.mat'))]'
        copyfile(fullfile(f.folder, f.name), fullfile(mdir, f.name));
    end
    src = fileread('sw_load.mod');
    assert(numel(strfind(src, 'mh_replic=60, mh_nblocks=2,')) == 1);
    fid = fopen('sw_load.mod', 'w'); fwrite(fid, strrep(src, 'mh_replic=60, mh_nblocks=2,', 'mh_replic=40, mh_nblocks=2, load_mh_file,')); fclose(fid);
    run_case('sw_load', '_2', '', true, outdir, stock_status);
end
if isempty(only) || any(strcmp(strsplit(only, ','), 'sw_post'))
    run_case('sw_post', '', '', false, outdir, stock_status);
end
if isempty(only) || any(strcmp(strsplit(only, ','), 'sw_post1'))
    run_case('sw_post1', '', '', false, outdir, stock_status);
end
fprintf('make_fixtures_sw2007: done\n');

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
% the .mod file with MATLAB-only settings inserted before its estimation statement (written over the
% copy in the temporary folder, under the case's own name: the metropolis folder of sw_load must be
% sw_load/ for both sessions; the text is put back afterwards)
src = fileread([name '.mod']);
lines = splitlines(src);
k = find(startsWith(strtrim(lines), 'estimation('));
assert(numel(k) == 1, 'one estimation statement expected in %s.mod', name);
lines{k} = sprintf('verbatim;\noptions_.parallel_info.use_pct.estimation.sampler = false;\n%s\nend;\n%s', verbatim, lines{k});
fid = fopen([name '.mod'], 'w'); fprintf(fid, '%s\n', strjoin(lines, newline)); fclose(fid);
MO_REC = record_mcmc;
MO_NORMALS = []; MO_ITER = []; MO_TUNE = []; MO_SCALES = [];
MO_SUBU = []; MO_SUBDRAWS = {}; MO_PPSDRAWS = [];
setappdata(0, 'MO_FCNORM', []);
t0 = tic;
dynare(name, 'noclearall', 'nograph')
elapsed = toc(t0);
MO_REC = false;
MO_FCNORM = getappdata(0, 'MO_FCNORM');
fid = fopen([name '.mod'], 'w'); fwrite(fid, src); fclose(fid);
tag = [name suffix];
assert(options_.riccati_tol == 1e-6, 'MATLAB''s default riccati_tol expected');

npar = numel(bayestopt_.name);
nblck = options_.mh_nblck;
metropolis = fullfile(M_.dname, 'metropolis');
record = load_last_mh_history_file(metropolis, M_.fname);
assert(sum(record.MhDraws(:, 2)) == 1, 'one draw file per chain expected');
replic = sum(record.MhDraws(:, 1));
bounds = prior_bounds(bayestopt_, options_.prior_trunc);

arrays = cell(0, 2);

fid = fopen(fullfile(outdir, [tag '.csv']), 'w');
fx('header', fid, sprintf('MCMC options of MATLAB Dynare 7.2''s estimation command, Smets and Wouters (2007), case %s (see README.md); MATLAB run %.1f s. Arrays in %s.f64.', tag, elapsed, tag), ...
   'make_fixtures_sw2007.m', stock_status);
put = @(q, v) fx('row', fid, q, v);
fprintf(fid, 'names,%s\n', strjoin(bayestopt_.name', ','));
put('npar', npar); put('nblck', nblck); put('replic', replic);
put('session_replic', options_.mh_replic);
put('mh_drop', options_.mh_drop); put('mh_conf_sig', options_.mh_conf_sig);
put('mh_init_scale_factor', options_.mh_init_scale_factor);
put('MaxNumberOfBytes', options_.MaxNumberOfBytes);
put('harmonic_mean_tolerance', options_.marginal_data_density.harmonic_mean.tolerance);
put('riccati_tol', options_.riccati_tol);
put('mh_jscale', options_.mh_jscale);
assert(isreal(oo_.MarginalDensity.ModifiedHarmonicMean) && isscalar(oo_.MarginalDensity.ModifiedHarmonicMean), 'modified harmonic mean not a real number');
put('log_marginal_density_mhm', oo_.MarginalDensity.ModifiedHarmonicMean);
if isempty(options_.sub_draws), put('sub_draws', NaN); else, put('sub_draws', options_.sub_draws); end
put('posterior_max_subsample_draws', options_.posterior_max_subsample_draws);
t = options_.mh_tune_jscale;
put('tune_status', t.status);
if t.status
    put('tune_target', t.target); put('tune_maxiter', t.maxiter); put('tune_rho', t.rho);
    put('tune_stepsize', t.stepsize); put('tune_c1', t.c1); put('tune_c2', t.c2); put('tune_c3', t.c3);
    if isempty(t.guess), put('tune_guess', NaN); else, put('tune_guess', t.guess); end
end
put('acceptance_ratio', record.AcceptanceRatio);
put('last_logpost', record.LastLogPost);
fprintf(fid, 'varlist,%s\n', strjoin(options_.varlist', ','));

xparam1 = oo_.posterior.optimization.mode;
invhess = options_.posterior_sampler_options.current_options.invhess;
arrays = add(arrays, 'start', xparam1(:));
arrays = add(arrays, 'lb', bounds.lb(:)); arrays = add(arrays, 'ub', bounds.ub(:));
if any(strcmp(tag, {'sw_tune_a', 'sw_tune_b', 'sw_load'}))   % (the same in every case: one mode file)
    arrays = add(arrays, 'invhess', invhess);
end
arrays = add(arrays, 'last_parameters', record.LastParameters);          % nblck x npar
if strcmp(tag, 'sw_load_2')
    arrays = add(arrays, 'proposal_chol', record.ProposalCovariance);    % as the history file has it
end
stats = {'posterior_mean', 'posterior_median', 'posterior_variance', 'posterior_hpdinf', 'posterior_hpdsup'};
S = zeros(npar, numel(stats) + 9);
for i = 1:npar
    [type, pname] = type_and_name(i, M_, estim_params_);
    for s = 1:numel(stats)
        S(i, s) = oo_.(stats{s}).(type).(pname);
    end
    S(i, numel(stats) + (1:9)) = oo_.posterior_deciles.(type).(pname);
end
arrays = add(arrays, 'posterior_statistics', S);   % columns: mean, median, variance, hpdinf, hpdsup, deciles 1-9
if ~isempty(MO_SCALES)
    arrays = add(arrays, 'tune_steps', MO_SCALES);   % iteration, scale, correction, r1, r2
end
% the draws, as MATLAB stored them: per chain, x2 and logpo2, from the first draw of this session
% (the draws of earlier sessions are in the fixtures of the earlier session)
first_row = replic - options_.mh_replic + 1;
put('chain_first_row', first_row);
for b = 1:nblck
    s = load(fullfile(metropolis, sprintf('%s_mh1_blck%d.mat', M_.fname, b)), 'x2', 'logpo2');
    assert(size(s.x2, 1) == replic);
    arrays = add(arrays, sprintf('chain_%d', b), [s.x2(first_row:end, :) s.logpo2(first_row:end)]);
end
if record_mcmc
    arrays = add(arrays, 'normals', MO_NORMALS);          % one row per standard normal vector, in order
    arrays = add(arrays, 'iterations', MO_ITER);          % log posterior kernel, uniform (NaN: none drawn)
    if ~isempty(MO_TUNE), arrays = add(arrays, 'tune', MO_TUNE); end
end
if ~isempty(MO_SUBU)
    arrays = add(arrays, 'subsample', MO_SUBU);           % call, sub-draw, uniform of the chain, uniform of the draw
    D = [];
    for c = 1:numel(MO_SUBDRAWS)
        D = [D; c * ones(size(MO_SUBDRAWS{c}, 1), 1) MO_SUBDRAWS{c}]; %#ok<AGROW>
    end
    arrays = add(arrays, 'subdraws', D);                  % call, parameters (MATLAB's order)
end
if ~isempty(MO_PPSDRAWS), arrays = add(arrays, 'ppsdraws', MO_PPSDRAWS); end
if ~isempty(MO_FCNORM), arrays = add(arrays, 'fcnormals', MO_FCNORM); end
% the posterior objects of oo_ (density fields left out; fields named after an endogenous variable
% that is not in the variable list left out)
skip = setdiff(M_.endo_names, options_.varlist);
if isempty(options_.varlist), skip = {}; end
for f = {'PosteriorIRF', 'PosteriorTheoreticalMoments', 'MeanForecast', 'PointForecast'}
    if isfield(oo_, f{1})
        arrays = dump_struct(arrays, ['oo:' f{1}], oo_.(f{1}), skip);
    end
end
for f = {'SmoothedVariables'}
    if isfield(oo_, f{1}) && isfield(oo_.(f{1}), 'Mean')
        arrays = dump_struct(arrays, ['oo:' f{1} '.Mean'], oo_.(f{1}).Mean, skip);
    end
end

offset = 0;
bfid = fopen(fullfile(outdir, [tag '.f64']), 'w', 'ieee-le');
for a = 1:size(arrays, 1)
    A = arrays{a, 2};
    fprintf(fid, 'array,%s,%d,%d,%d\n', arrays{a, 1}, offset, size(A, 1), size(A, 2));
    fwrite(bfid, A(:), 'float64');
    offset = offset + numel(A);
end
fclose(bfid);
fclose(fid);
fprintf('make_fixtures_sw2007: case %s written\n', tag);
end

function arrays = add(arrays, aname, A)
arrays(end + 1, :) = {aname, double(A)};
end

function arrays = dump_struct(arrays, path, s, skip)
if isstruct(s)
    for g = fieldnames(s)'
        if strcmp(g{1}, 'density') || any(strcmp(g{1}, skip)), continue, end
        arrays = dump_struct(arrays, [path '.' g{1}], s.(g{1}), skip);
    end
elseif iscell(s)
    for kk = 1:numel(s)
        arrays = dump_struct(arrays, sprintf('%s{%d}', path, kk), s{kk}, skip);
    end
elseif isnumeric(s) || islogical(s)
    arrays = add(arrays, path, s);
end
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
