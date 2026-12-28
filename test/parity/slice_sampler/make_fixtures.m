% MATLAB Dynare 7.2 reference fixtures for the slice sampler and the options of posterior_sampler_options (README.md). Run through run_matlab.sh, in
% a temporary folder, on the stock Dynare 7.2 files; no expected value is typed in. ONLY (environment): names of cases of cases.txt, or 'replays'.
%
% Dynare routines replaced by copies in the temporary folder, which draw the same random numbers in the same order as the originals and record them
% (slice_random_number.m): estimation/slice_sampler.m, estimation/rotated_slice_sampler.m, and, for the two cases of the random-walk
% Metropolis-Hastings, distributions/rand_multivariate_normal.m, rand_multivariate_student.m and estimation/posterior_sampler_iteration.m.
%
% convergence_diagnostics/mcmc_diagnostics.m is copied to keep the statistics of Brooks and Gelman, which MATLAB only plots.
%
% Output (OUT_DIR): fixtures.csv and replays.csv: case,session,quantity,index,values (%.17g); info.csv: case,session,kind,text; sw_four_mode.mat (a mode
% search with mode_compute = 4), sw_four_modes.mat (xparams: that mode and two points around it), sw_four_scale.mat (Scale); metropolis_<case>: MATLAB's files after
% the first session of the cases two and mh_cov. With ONLY the names of the files start with 'some_', and the .mat files come from OUT_DIR.
stock = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock);
outdir = getenv('OUT_DIR');
only = strsplit(getenv('ONLY'), ',');
if isempty(only{1}), only = {}; end
prefix = '';
if ~isempty(only), prefix = 'some_'; end
root = fileparts(which('dynare'));
global SL_RECORD SL_UNIFORMS SL_PRIOR SL_EVENTS SL_NORMALS SL_STOP
SL_RECORD = false; SL_STOP = Inf;

make_copy(fullfile(root, 'estimation', 'slice_sampler.m'), {'rand(1,1)', 'slice_random_number(''rand'')', 5}, ...
          {'Prior.draw()', 'slice_random_number(''prior'', Prior)', 3});
make_copy(fullfile(root, 'estimation', 'rotated_slice_sampler.m'), {'rand(1,1)', 'slice_random_number(''rand'')', 3}, ...
          {'randperm(n-1,n-1)', 'slice_random_number(''randperm'', n-1)', 1});
make_copy(fullfile(root, 'distributions', 'rand_multivariate_normal.m'), ...
          {'draw = Mean + randn(1,n) * Sigma_upper_chol;', ...
           sprintf('global SL_NORMALS\nz_ = randn(1,n);\nSL_NORMALS = [SL_NORMALS z_];\ndraw = Mean + z_ * Sigma_upper_chol;'), 1});
make_copy(fullfile(root, 'distributions', 'rand_multivariate_student.m'), ...
          {'draw = Mean + (randn(n,dim) * Sigma_upper_chol) .* sqrt(df./sum(randn(n,df).^2,2));', ...
           sprintf(['global SL_NORMALS\nassert(n == 1);\nz_ = randn(n,dim);\nw_ = randn(n,df);\nSL_NORMALS = [SL_NORMALS z_ w_];\n' ...
                    'draw = Mean + (z_ * Sigma_upper_chol) .* sqrt(df./sum(w_.^2,2));']), 1});
make_copy(fullfile(root, 'estimation', 'posterior_sampler_iteration.m'), ...
          {sprintf('    r = logpost-last_posterior;\n    if (logpost > -inf) && (log(rand) < r)'), ...
           sprintf('    r = logpost-last_posterior;\n    if (logpost > -inf) && (log(slice_random_number(''rand'')) < r)'), 1});
make_copy(fullfile(root, 'convergence_diagnostics', 'mcmc_diagnostics.m'), ...
          {'UDIAG(:,[2 4 6],:) = UDIAG(:,[2 4 6],:)/nblck;', ...
           sprintf('UDIAG(:,[2 4 6],:) = UDIAG(:,[2 4 6],:)/nblck;\nglobal SL_UDIAG\nSL_UDIAG = {xx, UDIAG};'), 1});
clear functions
rehash
for f = {'slice_sampler', 'rotated_slice_sampler', 'rand_multivariate_normal', 'rand_multivariate_student', 'posterior_sampler_iteration', 'mcmc_diagnostics'}
    assert(startsWith(which(f{1}), pwd), 'the copy of %s is not used', f{1});
end

common.sw = 'datafile=''usmodel_data.csv'', first_obs=1, nobs=80, plot_priors=0, nograph';
common.nkm = 'datafile=''nkm_data.csv'', first_obs=1, nobs=120, plot_priors=0, nograph';

% the mode file, the file of modes and the scale file
matfiles = {'sw_four_mode.mat', 'sw_four_modes.mat', 'sw_four_scale.mat'};
if isempty(only)
    write_mod('sw_four_search', [fileread('sw_four.mod') newline 'estimation(' common.sw ', mode_compute=4, mh_replic=0);' newline]);
    fx('clear');
    dynare('sw_four_search', 'noclearall');
    m = load(fullfile('sw_four_search', 'Output', 'sw_four_search_mode.mat'));
    xparam1 = m.xparam1; hh = m.hh; parameter_names = m.parameter_names; fval = m.fval; %#ok<NASGU>
    save(matfiles{1}, 'xparam1', 'hh', 'parameter_names', 'fval', '-v7');
    sd = sqrt(diag(inv(hh)));
    xparams = [xparam1, xparam1 + 1.5*sd.*[1; -1; 1; 1], xparam1 - sd.*[1; 1; 1; -1]]; %#ok<NASGU>
    save(matfiles{2}, 'xparams', '-v7');
    Scale = 0.6; %#ok<NASGU>
    save(matfiles{3}, 'Scale', '-v7');
    for f = matfiles, copyfile(f{1}, fullfile(outdir, f{1})); end
else
    for f = matfiles
        if isfile(fullfile(outdir, f{1})), copyfile(fullfile(outdir, f{1}), f{1}); end
    end
end

fid = start_file(outdir, [prefix 'fixtures.csv'], 'Results of the estimation cases of cases.txt: case,session,quantity,index,values.', stock);
fi = start_file(outdir, [prefix 'info.csv'], 'Texts of the cases of cases.txt and replays.txt: case,session,kind,text.', stock);
for c = read_cases('cases.txt')
    [name, model, sessions] = deal(c{1}{:});
    if ~isempty(only) && ~ismember(name, only), continue, end
    sessions = strsplit(sessions, ';;');
    for k = 1:numel(sessions)
        run_session(name, model, strrep(sessions{k}, '<o>', common.(strtok(model, '_'))), k, numel(sessions), fid, fi, outdir, prefix);
    end
end
fclose(fid);

if isempty(only) || ismember('replays', only)
    fid = start_file(outdir, [prefix 'replays.csv'], 'Results of slice_sampler.m on the cases of replays.txt: case,session,quantity,index,values.', stock);
    for c = read_cases('replays.txt'), run_replay(c{1}, fid, fi); end
    fclose(fid);
end
fclose(fi);
fprintf('make_fixtures: done\n');

function run_session(name, model, options, k, nsessions, fid, fi, outdir, prefix)
global M_ options_ oo_ estim_params_ bayestopt_ SL_RECORD SL_UNIFORMS SL_PRIOR SL_EVENTS SL_NORMALS SL_STOP
fprintf('=== %s, session %d\n', name, k);
native = sprintf('options_.parallel_info.use_pct.estimation.sampler = false;\n');
write_mod(name, [fileread([model '.mod']) newline 'verbatim;' newline native 'end;' newline 'estimation(' options ');' newline]);
fx('clear');
clear global M_ options_ oo_ estim_params_ bayestopt_
global M_ options_ oo_ estim_params_ bayestopt_ %#ok<REDEFGL>
SL_UNIFORMS = []; SL_PRIOR = []; SL_EVENTS = []; SL_NORMALS = []; SL_RECORD = true;
global SL_UDIAG
SL_UDIAG = {};
interrupted = strcmp(name, 'recover') && k == 1;
if interrupted, SL_STOP = 240; make_stop(); end
t0 = tic;
try
    dynare(name, 'noclearall', 'nointeractive');
    failed = '';
catch ME
    failed = ME.message;
end
elapsed = toc(t0);
SL_RECORD = false; SL_STOP = Inf;
if interrupted, remove_stop(); end
fprintf('=== %s, session %d: %.1f s, %s\n', name, k, elapsed, failed);
fprintf(fi, '%s,%d,failed,%s\n', name, k, strrep(failed, newline, ' '));
fprintf(fi, '%s,%d,seconds,%.1f\n', name, k, elapsed);
if ~isempty(failed), return, end
put = @(q, i, v) fx('row', fid, sprintf('%s,%d,%s,%d', name, k, q, i), double(v));
fprintf(fi, '%s,%d,parameters,%s\n', name, k, strjoin(bayestopt_.name(:)', ' '));
npar = numel(bayestopt_.name);
folder = fullfile(M_.dname, 'metropolis');
record = load_last_mh_history_file(folder, M_.fname);
nblck = record.Nblck;
sampler = options_.posterior_sampler_options.current_options;
bounds = prior_bounds(bayestopt_, options_.prior_trunc);
put('prior_trunc', 0, options_.prior_trunc);
put('mh_drop', 0, options_.mh_drop);
put('prior_lb', 0, bounds.lb); put('prior_ub', 0, bounds.ub);
put('lb', 0, sampler.bounds.lb); put('ub', 0, sampler.bounds.ub);
put('prior_mode', 0, bayestopt_.p5); put('prior_mean', 0, bayestopt_.p1);
for b = 1:nblck
    if k == 1, put('initial', b, record.InitialParameters(b, :)); put('initial_logpost', b, record.InitialLogPost(b)); end
    x = zeros(0, npar); lp = zeros(0, 1);
    for f = 1:sum(record.MhDraws(:, 2))
        s = load(fullfile(folder, sprintf('%s_mh%d_blck%d.mat', M_.fname, f, b)));
        x = [x; s.x2]; lp = [lp; s.logpo2]; %#ok<AGROW>
    end
    first = 1;
    if k > 1 && ~strcmp(name, 'recover'), first = sum(record.MhDraws(1:end-1, 1)) + 1; end   % the draws of this session
    for i = first:size(x, 1), put(sprintf('draw%d', b), i, [x(i, :) lp(i)]); end
    stream = RandStream('mt19937ar'); stream.State = record.LastSeeds(b).Unifor;
    put('next_rand', b, rand(stream));
end
put('sessions', 0, record.MhDraws(:, 1));
put('evaluations', 0, record.FunctionEvalPerIteration);
put('acceptance', 0, record.AcceptanceRatio);
put('kept', 0, [record.KeepedDraws.FirstMhFile record.KeepedDraws.FirstLine]);
if isfield(sampler, 'V1'), put('V1', 0, sampler.V1); put('WR', 0, sampler.WR); put('invhess', 0, sampler.invhess); end
if ~isempty(record.ProposalCovariance), put('proposal_chol', 0, record.ProposalCovariance); put('jscale', 0, record.ProposalScaleVec); end
if ~isempty(SL_PRIOR)
    for i = 1:size(SL_PRIOR, 1), put('prior_draw', i, SL_PRIOR(i, :)); end
    put('uniforms', 0, SL_UNIFORMS);
elseif startsWith(model, 'nkm_ivf')
    put('uniforms', 0, SL_UNIFORMS);   % the solver of the inversion filter (csolve.m) draws randn from the stream of the chain
elseif ~strcmp(sampler.posterior_sampling_method, 'slice')
    put('uniforms', 0, SL_UNIFORMS);
    put('normals', 0, SL_NORMALS);
end
put('uniform_count', 0, numel(SL_UNIFORMS));
% the statistics
put('mhm', 0, oo_.MarginalDensity.ModifiedHarmonicMean);
for q = {'posterior_mean', 'posterior_median', 'posterior_variance', 'posterior_hpdinf', 'posterior_hpdsup', 'posterior_mode', 'posterior_std_at_mode'}
    if isfield(oo_, q{1}), put(q{1}, 0, by_parameter(oo_.(q{1}), M_, estim_params_)); end
end
put('metropolis_variance', 0, oo_.posterior.metropolis.Variance);
if isfield(oo_, 'convergence')
    if isfield(oo_.convergence, 'geweke')
        for b = 1:nblck
            names = fieldnames(oo_.convergence.geweke(b));
            for i = 1:numel(names)
                g = oo_.convergence.geweke(b).(names{i});
                put(sprintf('geweke%d', b), i, [g.posteriormean g.posteriorstd g.prob_chi2_test(:)']);
            end
        end
    end
    fprintf(fi, '%s,%d,convergence_fields,%s\n', name, k, strjoin(fieldnames(oo_.convergence)', ' '));
end
if ~isempty(SL_UDIAG)
    put('bg_iterations', 0, SL_UDIAG{1}([1 end])); put('bg_lines', 0, numel(SL_UDIAG{1}));
    for i = 1:npar, for j = 1:6, put(sprintf('bg%d', i), j, SL_UDIAG{2}(:, j, i)); end, end
end
if isfield(record, 'InefficiencyFactorsPerBlock'), put('inefficiency', 0, record.InefficiencyFactorsPerBlock); end
for b = 1:nblck
    f = fullfile(folder, sprintf('slice_iter_info_%d.mat', b));
    fprintf(fi, '%s,%d,iter_info%d,%d\n', name, k, b, isfile(f));
    if isfile(f) && strcmp(sampler.posterior_sampling_method, 'slice')
        s = load(f);
        put('info_neval', b, s.neval); put('info_it', b, s.it); put('info_theta', b, s.theta); put('info_fxsim', b, s.fxsim);
        if isfield(s, 'mytxt')
            for i = 1:size(s.mytxt, 1), for j = 1:size(s.mytxt, 2), fprintf(fi, '%s,%d,mytxt%d_%d_%d,%s\n', name, k, b, i, j, s.mytxt{i, j}); end, end
        end
    end
end
if k == 1 && nsessions > 1 && ismember(name, {'two', 'mh_cov'}) && isempty(prefix)
    target = fullfile(outdir, ['metropolis_' name]);
    if ~isfolder(target), mkdir(target); end
    delete(fullfile(target, '*.mat'));
    for f = [dir(fullfile(folder, [name '_mh*_blck*.mat'])); dir(fullfile(folder, [name '_mh_history_*.mat']))]'
        copyfile(fullfile(f.folder, f.name), fullfile(target, f.name));
    end
end
end

function v = by_parameter(s, M_, estim_params_)
v = [];
for i = 1:estim_params_.nvx, v(end+1) = s.shocks_std.(M_.exo_names{estim_params_.var_exo(i, 1)}); end %#ok<AGROW>
for i = 1:estim_params_.np, v(end+1) = s.parameters.(M_.param_names{estim_params_.param_vals(i, 1)}); end %#ok<AGROW>
end

% the run of the case recover stops with an error after SL_STOP uniform numbers, as a crash would
function make_stop()
src = fileread('slice_random_number.m');
write_text('slice_random_number_kept.m.txt', src);
write_text('slice_random_number.m', strrep(src, 'x = rand(1,1);', sprintf('x = rand(1,1);\n    global SL_STOP\n    if numel(SL_UNIFORMS) >= SL_STOP, error(''stopped by make_fixtures.m''); end')));
clear slice_random_number
rehash
end
function remove_stop()
write_text('slice_random_number.m', fileread('slice_random_number_kept.m.txt'));
clear slice_random_number
rehash
end

function run_replay(c, fid, fi)
global SL_RECORD SL_UNIFORMS SL_PRIOR SL_EVENTS
[name, objective, b, start, prior, opts, n] = deal(c{:});
b = reshape(str2num(['[' b ']']), 3, 2); %#ok<ST2NM>
theta = str2num(['[' start ']'])'; %#ok<ST2NM>
o = default_slice();
nmodes = 0;
for e = strsplit(opts, ';')
    if isempty(e{1}), continue, end
    kv = strsplit(e{1}, '=');
    if strcmp(kv{1}, 'modes'), nmodes = str2double(kv{2}); continue, end
    path = strsplit(kv{1}, '.');
    o = setfield(o, path{:}, str2double(kv{2})); %#ok<SFLD>
end
o.use_prior_draws.mh_blck = logical(o.use_prior_draws.status);
o.curr_block = 1;
o.bounds.lb = b(:, 1); o.bounds.ub = b(:, 2);
o.W1 = o.initial_step_size*(b(:, 2) - b(:, 1));
if nmodes
    points = [1 1 0; -1 -1 0; 1.5 -0.5 0.5; -0.3 0.8 -1]';
    for j = 1:nmodes, o.mode(j).m = points(:, j); end
    o.rotated = 1;
    o.WR = [];
elseif o.rotated
    invhess = inv([2 0.8 0; 0.8 1 -0.6; 0 -0.6 4]);
    invhess = (invhess + invhess')/2;
    [o.V1, D] = eig(invhess);
    o.WR = sqrt(diag(D))*3;
    fx('row', fid, [name ',1,invhess,0'], invhess);
    fx('row', fid, [name ',1,V1,0'], o.V1);
    fx('row', fid, [name ',1,WR,0'], o.WR);
end
bayes.name = {'a'; 'b'; 'c'};
if prior == 'u'
    bayes.pshape = 5*ones(3, 1); bayes.p3 = b(:, 1); bayes.p4 = b(:, 2); bayes.p6 = b(:, 1); bayes.p7 = b(:, 2);
else
    bayes.pshape = 3*ones(3, 1); bayes.p3 = -Inf(3, 1); bayes.p4 = Inf(3, 1); bayes.p6 = zeros(3, 1); bayes.p7 = ones(3, 1);
end
opt.prior_trunc = 1e-10;
M.dname = 'replay'; if ~isfolder('replay/metropolis'), mkdir('replay/metropolis'); end
global SL_COUNT
SL_COUNT = 0;      % slice_objective.m stops with an error after 20000 evaluations: MATLAB doesn't end the case flat_edge
f = @(x, varargin) slice_objective(x, objective);
rng(7, 'twister');
SL_UNIFORMS = []; SL_PRIOR = []; SL_EVENTS = []; SL_RECORD = true;
last = -f(theta);
failed = '';
for i = 1:str2double(n)
    o.last_posterior = last;
    try
        [theta, last, neval, o] = slice_sampler(f, theta, [b(:, 1) b(:, 2)], o, [], [], opt, M, [], bayes);
    catch ME
        failed = ME.message;
        break
    end
    fx('row', fid, sprintf('%s,1,draw,%d', name, i), [theta(:)' last sum(neval)]);
end
SL_RECORD = false;
fprintf(fi, '%s,1,replay_failed,%s\n', name, failed);
s = load('replay/metropolis/slice_iter_info_1.mat');
if isfield(s, 'mytxt') && isempty(failed)
    for i = 1:size(s.mytxt, 1), for j = 1:size(s.mytxt, 2), fprintf(fi, '%s,1,mytxt1_%d_%d,%s\n', name, i, j, s.mytxt{i, j}); end, end
end
fx('row', fid, [name ',1,uniforms,0'], SL_UNIFORMS);
for i = 1:size(SL_PRIOR, 1), fx('row', fid, sprintf('%s,1,prior_draw,%d', name, i), SL_PRIOR(i, :)); end
fx('row', fid, [name ',1,try_prior,0'], double(o.use_prior_draws.mh_blck));
end

function o = default_slice()
global options_
if isempty(options_) || ~isfield(options_, 'posterior_sampler_options')
    M.endo_nbr = 0; M.fname = 'replay'; M.dname = 'replay';
    write_mod('defaults', sprintf('var y; varexo e; model; y = e; end;\n'));
    dynare defaults noclearall
end
o = options_.posterior_sampler_options.slice;
end

function fid = start_file(outdir, name, what, stock)
fid = fopen(fullfile(outdir, name), 'w');
fx('header', fid, what, 'make_fixtures.m', stock);
end
function write_mod(name, text), write_text([name '.mod'], text); end
function write_text(name, text)
fid = fopen(name, 'w'); fwrite(fid, text); fclose(fid);
end
function cases = read_cases(file)
lines = strtrim(splitlines(fileread(file)));
lines = lines(~cellfun(@isempty, lines) & ~startsWith(lines, '#'));
cases = cellfun(@(l) strsplit(l, '|', 'CollapseDelimiters', false), lines', 'UniformOutput', false);
end
function make_copy(original, varargin)
src = fileread(original);
for k = 1:numel(varargin)
    [anchor, new, n] = deal(varargin{k}{:});
    assert(numel(strfind(src, anchor)) == n, 'anchor %s found %d times in %s', anchor, numel(strfind(src, anchor)), original);
    src = strrep(src, anchor, new);
end
[~, name, ext] = fileparts(original);
write_text([name ext], src);
end
