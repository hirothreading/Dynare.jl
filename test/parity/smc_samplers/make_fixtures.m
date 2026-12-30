% MATLAB Dynare 7.2 reference fixtures for the samplers hssmc, dsmh and dime_mcmc (README.md). Run through run_matlab.sh, in a temporary folder, on the stock Dynare 7.2
% files; no expected value is typed in. ONLY (environment): names of cases of cases.txt or behaviour.txt, 'statistics', 'dime_statistics' or 'dime_prior'.
%
% Routines of Dynare replaced by copies in the temporary folder that draw the same random numbers in the same order and record them (smc_record.m):
% estimation/smc/hssmc.m (also its parfor loop is a for loop), dsmh.m, dime.m and distributions/rand_multivariate_student.m. estimation/get_posterior_subsample.m is copied to keep the draws it chooses, and
% kalman/save_display_classical_smoother_results.m to keep the results of the posterior smoother, which the classical one erases.
%
% The DIME cases of cases.txt run with dime.m corrected (corrected_dime.m), then with the stock one: stock_dime.csv says what that changes. Those of behaviour.txt run with the stock one.
%
% Output (OUT_DIR): <case>.mat for each case of cases.txt: the record of the random numbers (log), the particles after each stage and oo_'s results; info.csv: case,kind,text;
% statistics.csv: means of independent runs of the sampler, for the comparison with Dynare.jl's own random numbers;
% stock_dime.csv; dime_statistics.csv: the same for statistics_dime.txt, with the corrected and the stock dime.m; dime_prior.csv: both on a posterior known exactly (dime_prior_run.m). With ONLY the .csv files start with 'some_'.
stock = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock);
outdir = getenv('OUT_DIR');
only = strsplit(getenv('ONLY'), ',');
if isempty(only{1}), only = {}; end
prefix = '';
if ~isempty(only), prefix = 'some_'; end
root = fileparts(which('dynare'));
global SMC_RECORDING
SMC_RECORDING = false;
smc_record('start');

make_copy(fullfile(root, 'estimation', 'smc', 'hssmc.m'), ...
          {'parfor j=1:size(particles, 2)', sprintf('for j=1:size(particles, 2)\n        smc_record(''step'', 1, j);'), 1}, ...
          {'weights = weights.*exp(', sprintf('smc_record(''at'', i, 0, 0);\n        weights = weights.*exp('), 1}, ...
          {'kitagawa(weights)', 'kitagawa(weights, smc_record(''K'', ''rand''))', 2}, ...
          {'randn(size(mu))', 'smc_record(''Z'', ''randn'', size(mu))', 1}, ...
          {'if rand<exp(', 'if smc_record(''U'', ''rand'')<exp(', 1}, ...
          {'acpt(i) = smcopt.acpt;', sprintf('acpt(i) = smcopt.acpt;\n        smc_record(''stat'', [phi(i) ESS(i) acpt(i) scl(i) resampled_particle_swarm mdd]);'), 1});
make_copy(fullfile(root, 'estimation', 'smc', 'dsmh.m'), ...
          {'for i=1:opts.H', sprintf('for i=1:opts.H\n    smc_record(''at'', i, 0, 0);'), 1}, ...
          {'kitagawa(weights,rand(1,1),opts.G)', 'kitagawa(weights,smc_record(''K'', ''rand'', 1, 1),opts.G)', 2}, ...
          {'for l=1:opts.K', sprintf('for l=1:opts.K\n            smc_record(''step'', l, j);'), 1}, ...
          {'randn(npar,1)', 'smc_record(''Z'', ''randn'', npar, 1)', 2}, ...
          {'isfinite(loglikx) && rand(1,1)<exp(', 'isfinite(loglikx) && smc_record(''U'', ''rand'', 1, 1)<exp(', 1}, ...
          {'u1 = rand(1,1);', sprintf('smc_record(''step'', l, j);\n        u1 = smc_record(''A'', ''rand'', 1, 1);'), 1}, ...
          {'u2 = rand(1,1);', 'u2 = smc_record(''B'', ''rand'', 1, 1);', 1}, ...
          {'tt = toc(t0) ;', sprintf('tt = toc(t0) ;\n    smc_record(''stat'', [lambda(i) ESS(i) acpt c zhat]);\n    smc_record(''stage'', i, param, tlogpost_iminus1, loglik);'), 1});
set_dime('corrected');
make_copy(fullfile(root, 'distributions', 'rand_multivariate_student.m'), ...
          {'randn(n,dim)', 'smc_record(''G'', ''randn'', n, dim)', 1}, {'randn(n,df)', 'smc_record(''H'', ''randn'', n, df)', 1});
make_copy(fullfile(root, 'estimation', 'get_posterior_subsample.m'), ...
          {'DrawNumbers  = ceil(rand(SampleSize,1)*NumberOfDraws);', ...
           sprintf('DrawNumbers  = ceil(rand(SampleSize,1)*NumberOfDraws);\n        global SMC_SUBSAMPLES\n        SMC_SUBSAMPLES{end+1} = DrawNumbers;'), 2});
make_copy(fullfile(root, 'kalman', 'save_display_classical_smoother_results.m'), ...
          {'smoother_error=false;', sprintf('smoother_error=false;\nglobal SMC_POSTERIOR_SMOOTHER\nif isfield(oo_, ''SmoothedVariables''), SMC_POSTERIOR_SMOOTHER = oo_.SmoothedVariables; end'), 1});
clear functions
rehash
for f = {'hssmc', 'dsmh', 'dime', 'rand_multivariate_student', 'get_posterior_subsample', 'save_display_classical_smoother_results'}
    assert(startsWith(which(f{1}), pwd), 'the copy of %s is not used', f{1});
end

common = containers.Map();
for c = read_cases('common_options.txt'), common(c{1}{1}) = c{1}{2}; end

fs = -1;
if isempty(only) || any(startsWith(only, 'dm_'))
    fs = fopen(fullfile(outdir, [prefix 'stock_dime.csv']), 'w');
    fx('header', fs, 'The DIME cases with the stock dime.m and with the corrected one, the same random numbers: case,quantity,file,values of each parameter.', 'make_fixtures.m', stock);
end
fi = fopen(fullfile(outdir, [prefix 'info.csv']), 'w');
fx('header', fi, 'Texts of the cases of cases.txt and behaviour.txt: case,kind,text.', 'make_fixtures.m', stock);
for file = {'cases.txt', 'behaviour.txt'}
    for c = read_cases(file{1})
        [name, model, options] = deal(c{1}{:});
        if ~isempty(only) && ~ismember(name, only), continue, end
        options = strrep(options, '<o>', common(strtok(model, '_')));
        keep = strcmp(file{1}, 'cases.txt');
        if ~keep, set_dime('stock'); else, set_dime('corrected'); end
        r = run_case(name, model, options, fi, outdir, keep);
        if keep && startsWith(name, 'dm_')
            set_dime('stock');
            f0 = fopen('stock_info.txt', 'w');
            s = run_case(name, model, options, f0, outdir, false);
            fclose(f0);
            for q = {'posterior_mean', 'posterior_variance', 'posterior_mode'}
                fx('row', fs, [name ',' q{1} ',corrected'], r.(q{1}));
                fx('row', fs, [name ',' q{1} ',stock'], s.(q{1}));
            end
            fx('row', fs, [name ',largest_log_posterior,corrected'], max(r.lprobs(:)));
            fx('row', fs, [name ',largest_log_posterior,stock'], max(s.lprobs(:)));
        end
    end
end
fclose(fi);
if fs > 0, fclose(fs); end

if isempty(only) || ismember('statistics', only)
    fid = fopen(fullfile(outdir, [prefix 'statistics.csv']), 'w');
    fx('header', fid, 'Independent runs of the cases of statistics.txt: case,seed,values (posterior mean of each parameter, log marginal density).', 'make_fixtures.m', stock);
    for c = read_cases('statistics.txt')
        [name, model, options, seeds] = deal(c{1}{:});
        for seed = str2num(seeds) %#ok<ST2NM>
            v = run_statistics(name, model, strrep(options, '<o>', common(strtok(model, '_'))), seed);
            fx('row', fid, sprintf('%s,%d', name, seed), v);
        end
    end
    fclose(fid);
end
if isempty(only) || ismember('dime_statistics', only)
    fid = fopen(fullfile(outdir, [prefix 'dime_statistics.csv']), 'w');
    fx('header', fid, 'Independent runs of the cases of statistics_dime.txt: case,file (dime.m),seed,values (posterior mean of each parameter, log marginal density).', 'make_fixtures.m', stock);
    for c = read_cases('statistics_dime.txt')
        [name, model, options, seeds, kinds] = deal(c{1}{:});
        for kind = strsplit(kinds, ',')
            set_dime(kind{1});
            for seed = str2num(seeds) %#ok<ST2NM>
                v = run_statistics(name, model, strrep(options, '<o>', common(strtok(model, '_'))), seed);
                fx('row', fid, sprintf('%s,%s,%d', name, kind{1}, seed), v);
            end
        end
    end
    fclose(fid);
end

if isempty(only) || ismember('dime_prior', only)
    write_text('defaults.mod', sprintf('var y; varexo e; model; y = e; end;\n'));
    dynare defaults noclearall
    fid = fopen(fullfile(outdir, [prefix 'dime_prior.csv']), 'w');
    fx('header', fid, 'dime.m on a posterior known exactly (dime_prior_run.m), 30 chains, the last 400 of 600 iterations: file (dime.m),seed,means (Gamma(3,1); Beta(2,4); N(0,1)),variances.', 'make_fixtures.m', stock);
    for kind = {'corrected', 'start', 'stock'}
        set_dime(kind{1});
        for seed = 1000:1000:10000
            x = dime_prior_run(seed, [30 600 399]);
            fx('row', fid, sprintf('%s,%d', kind{1}, seed), [mean(x) var(x)]);
        end
    end
    fclose(fid);
end
fprintf('make_fixtures: done\n');

% dime.m in the current folder: 'corrected' (corrected_dime.m), 'stock' or, to tell which correction does what, 'start' (stock but for the start from the log posterior kernel); with the recorder
function set_dime(kind)
edits = {};
c = corrected_dime();
if strcmp(kind, 'start'), c = {c{1, :}; 'x = ptransform(x'', bounds, true);', sprintf('x = ptransform(x'', bounds, true);\n    lprob = logprior + lprob;')}; end
if ~strcmp(kind, 'stock'), for k = 1:size(c, 1), edits{end+1} = {c{k, 1}, c{k, 2}, 1}; end, end %#ok<AGROW>
edits = [edits, {{'for iter = 1:opts.niter', sprintf('for iter = 1:opts.niter\n        smc_record(''at'', iter, 0, 0);'), 1}, ...
          {'randi([1 cursize-1], 1, cursize)', 'smc_record(''I'', ''randi'', [1 cursize-1], 1, cursize)', 1}, ...
          {'randi([1 cursize-2], 1, cursize)', 'smc_record(''J'', ''randi'', [1 cursize-2], 1, cursize)', 1}, ...
          {'randn(cursize, 1)', 'smc_record(''F'', ''randn'', cursize, 1)', 1}, ...
          {'rand(cursize,1) <= opts.aimh_prob', 'smc_record(''X'', ''rand'', cursize, 1) <= opts.aimh_prob', 1}, ...
          {'log(rand(cursize,1))', 'log(smc_record(''U'', ''rand'', cursize, 1))', 1}, ...
          {'ncov = cov(x);', sprintf('ncov = cov(x);\n        smc_record(''stat'', [lweight naccepted]);'), 1}}];
make_copy(fullfile(fileparts(which('dynare')), 'estimation', 'smc', 'dime.m'), edits{:});
clear functions
rehash
assert(startsWith(which('dime'), pwd), 'the copy of dime is not used');
end

function failed = run_dynare(name, model, options, before)
write_text([name '.mod'], [fileread([model '.mod']) newline 'verbatim;' newline 'options_.parallel_info.use_pct.estimation.smc_initialization = false;' newline ...
                           'options_.parallel_info.use_pct.estimation.dime = false;' newline before newline 'end;' newline 'estimation(' options ');' newline]);
evalin('base', 'clear global M_ options_ oo_ estim_params_ bayestopt_ dataset_ dataset_info estimation_info');
try
    dynare(name, 'noclearall', 'nointeractive');
    failed = '';
catch ME
    failed = ME.message;
    fprintf('=== error: %s\n', getReport(ME, 'extended', 'hyperlinks', 'off'));
end
end

function r = run_case(name, model, options, fi, outdir, keep)
global SMC_RECORDING SMC_SUBSAMPLES
fprintf('=== %s\n', name);
smc_record('start'); SMC_RECORDING = true; SMC_SUBSAMPLES = {}; r = struct();
t0 = tic;
failed = run_dynare(name, model, options, '');
SMC_RECORDING = false;
fprintf('=== %s: %.1f s, %s\n', name, toc(t0), failed);
fprintf(fi, '%s,failed,%s\n', name, strrep(failed, newline, ' '));
global M_ options_ oo_ estim_params_ bayestopt_
if ~isempty(failed), return, end
fprintf(fi, '%s,parameters,%s\n', name, strjoin(bayestopt_.name(:)', ' '));
r = struct();
r.log = smc_record('get');
r.computer = computer;
sampler = options_.posterior_sampler_options.posterior_sampling_method;
r.current_options = rmfield(options_.posterior_sampler_options.current_options, 'posterior_sampling_method');
r.prior_trunc = options_.prior_trunc;
bounds = prior_bounds(bayestopt_, options_.prior_trunc);
r.prior_lb = bounds.lb; r.prior_ub = bounds.ub;
if strcmp(sampler, 'hssmc')
    n = options_.posterior_sampler_options.current_options.steps;
    r.weights = NaN(options_.posterior_sampler_options.current_options.particles, n);     % NaN: particles resampled at this stage, all the weights equal
    r.stages = unique([1 2 ceil(n/2) n]);     % the stages whose particles are kept
    for i = 1:n
        s = load(fullfile(M_.dname, 'hssmc', sprintf('particles-%d-%d.mat', i, n)));
        k = find(r.stages == i);
        if ~isempty(k), r.particles(:, :, k) = s.particles; end
        r.tlogpost(:, i) = s.tlogpostkernel; r.loglik(:, i) = s.loglikelihood;
        if isfield(s, 'weights'), r.weights(:, i) = s.weights; end
    end
end
if strcmp(sampler, 'dsmh')
    s = load(fullfile(M_.dname, 'dsmh', sprintf('particles-1-%d.mat', r.current_options.H)));
    r.initial_particles = s.particles; r.initial_logprior = s.tlogpostkernel; r.initial_loglik = s.loglikelihood;
    s = load(fullfile(M_.dname, 'dsmh', 'parameters_particles_final.mat'));
    r.final_particles = s.particles; r.final_logpost = s.tlogpostkernel; r.final_loglik = s.loglikelihood;
elseif strcmp(sampler, 'dime_mcmc')
    s = load(fullfile(M_.dname, 'dime', sprintf('particles-1-%d.mat', r.current_options.niter)));
    r.initial_particles = s.particles; r.initial_logprior = s.tlogpostkernel; r.initial_loglik = s.loglikelihood;
    s = load(fullfile(M_.dname, 'dime', 'chains.mat'));
    r.chains = s.chains; r.lprobs = s.lprobs; r.tune = s.tune;
    if isfield(oo_, 'lprob'), r.lprob = oo_.lprob; end
end
if isfield(oo_, 'MarginalDensity') && isfield(oo_.MarginalDensity, sampler), r.mdd = oo_.MarginalDensity.(sampler); end
for q = {'posterior_mean', 'posterior_median', 'posterior_variance', 'posterior_hpdinf', 'posterior_hpdsup', 'posterior_mode', 'posterior_std_at_mode'}
    if isfield(oo_, q{1}), r.(q{1}) = by_parameter(oo_.(q{1}), M_, estim_params_); end
end
r.metropolis_mean = oo_.posterior.metropolis.mean;
r.metropolis_variance = oo_.posterior.metropolis.Variance;
r.subsamples = zeros(0, 0);
if ~isempty(SMC_SUBSAMPLES), r.subsamples = [SMC_SUBSAMPLES{:}]; end
if isfield(oo_, 'PosteriorIRF')
    r.irf_mean = oo_.PosteriorIRF.dsge.Mean;
    r.moments_covariance_mean = oo_.PosteriorTheoreticalMoments.dsge.covariance.Mean;
    global SMC_POSTERIOR_SMOOTHER %#ok<TLEV>
    r.smoothed_mean = SMC_POSTERIOR_SMOOTHER.Mean;
    r.mean_forecast_mean = oo_.MeanForecast.Mean;
    r.classical_smoothed = oo_.SmoothedVariables;
    r.classical_forecast = oo_.forecast.Mean;
end
fprintf(fi, '%s,fields,%s\n', name, strjoin(fieldnames(oo_)', ' '));
if keep, save(fullfile(outdir, [name '.mat']), '-struct', 'r', '-v7'); end
end

function v = run_statistics(name, model, options, seed)
global SMC_RECORDING
SMC_RECORDING = false;
failed = run_dynare(name, model, options, sprintf('set_dynare_seed(%d);', seed));
assert(isempty(failed), '%s: %s', name, failed);
global oo_ options_
v = oo_.posterior.metropolis.mean(:)';
sampler = options_.posterior_sampler_options.posterior_sampling_method;
if isfield(oo_, 'MarginalDensity') && isfield(oo_.MarginalDensity, sampler), v(end+1) = oo_.MarginalDensity.(sampler); end
end

function v = by_parameter(s, M_, estim_params_)
v = [];
for i = 1:estim_params_.nvx, v(end+1) = s.shocks_std.(M_.exo_names{estim_params_.var_exo(i, 1)}); end %#ok<AGROW>
for i = 1:estim_params_.np, v(end+1) = s.parameters.(M_.param_names{estim_params_.param_vals(i, 1)}); end %#ok<AGROW>
end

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
