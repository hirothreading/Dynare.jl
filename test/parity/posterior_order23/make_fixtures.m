% Fixtures of the posterior analyses of the estimation command at order 2 and 3 (see README.md), for the commands of cases.txt, with MATLAB Dynare 7.2. Run it through
% run_matlab.sh. No expected value is typed in here.
%
% Copies of two Dynare functions in the (temporary) current folder record the random numbers of the posterior analyses (po_lib.m):
% - estimation/get_posterior_subsample.m: the two uniforms of each sub-draw (chain, draw) and the parameter draws that it returns, for each call (bayesian_irf, then moments_varendo);
% - stochastic_solver/irf.m: the standard normal numbers of the simulations, rounded to six decimals (MATLAB goes on with the rounded numbers).
%
%   <case>.csv, <case>.f64   as ../mcmc_options/sw_post.*: options and names, and an index 'array,<name>,<offset>,<rows>,<columns>' of the arrays in <case>.f64 (float64, little
%                            endian, column-major): the chains, the sub-draws, the statistics of the parameters and the posterior objects of oo_; 'message' lines: what the command printed
%   irf_draws.mat            <case>: the normal numbers of irf.m times 1e6 (int32), in order: a matrix (irf + drop) x shocks for each parameter draw, shock and replication
%   posterior_moments.csv    posterior_moments.m on samples with NaN and Inf: sample,conf_sig,x...  and result,mean,median,variance,hpd_inf,hpd_sup,deciles
%   metropolis_nkm2_pruning  the files of the MCMC of that case, for load_mh_file
stock = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock);
outdir = getenv('OUT_DIR');
only = getenv('ONLY');
po_lib('record');
D = struct();
if ~isempty(only) && isfile(fullfile(outdir, 'irf_draws.mat')), D = load(fullfile(outdir, 'irf_draws.mat')); end
cases = po_lib('cases', 'cases.txt');
for k = 1:size(cases, 1)
    if isempty(only) || any(strcmp(strsplit(only, ','), cases{k, 1}))
        D.(cases{k, 1}) = run_case(cases(k, :), outdir, stock);
    end
end
D.made_by = sprintf('make_fixtures.m, Dynare %s, MATLAB %s, %s', dynare_version(), version, computer);
save(fullfile(outdir, 'irf_draws.mat'), '-struct', 'D', '-v7');
% posterior_moments.m with NaN and Inf, which the responses of explosive simulations have
fid = fopen(fullfile(outdir, 'posterior_moments.csv'), 'w');
fx('header', fid, 'posterior_moments.m on samples with NaN and Inf (see make_fixtures.m).', 'make_fixtures.m', stock);
x = sin((1:20).^2)';
samples = {x, [x(1:19); NaN], [x(1:17); NaN(3, 1)], [NaN(12, 1); x(1:8)], NaN(20, 1), [x(1:18); Inf; Inf], [x(1:18); -Inf; NaN]};
for s = samples
    [m, md, v, h, d] = posterior_moments(s{1}, 0.7);
    fx('row', fid, 'sample', [0.7; s{1}]);
    fx('row', fid, 'result', [m; md; v; h(:); d(:)]);
end
fclose(fid);
fprintf('make_fixtures: done\n');

function normals = run_case(c, outdir, stock)
global M_ options_ oo_ estim_params_ bayestopt_ PO_SUBU PO_SUBDRAWS PO_NORMALS
name = c{1};
fx('clear');
c{6} = [c{6} ', nograph'];
po_lib('write', c{:});
PO_SUBU = []; PO_SUBDRAWS = {}; PO_NORMALS = {};
t0 = tic;
text = evalc('dynare(name, ''noclearall'', ''nointeractive'')');
fprintf('%s\nCASE %s: %.1f s\n', text, name, toc(t0));
npar = numel(bayestopt_.name);
metropolis = fullfile(M_.dname, 'metropolis');
record = load_last_mh_history_file(metropolis, M_.fname);
replic = sum(record.MhDraws(:, 1));
fid = fopen(fullfile(outdir, [name '.csv']), 'w');
fx('header', fid, sprintf('The posterior analyses of MATLAB Dynare at order > 1, case %s of cases.txt. Arrays in %s.f64.', name, name), 'make_fixtures.m', stock);
put = @(q, v) fx('row', fid, q, double(v));
fprintf(fid, 'names,%s\n', strjoin(bayestopt_.name(:)', ','));
fprintf(fid, 'varlist,%s\n', strjoin(options_.varlist(:)', ','));
if isfield(options_, 'irf_shocks'), fprintf(fid, 'irf_shocks,%s\n', strjoin(options_.irf_shocks(:)', ',')); else, fprintf(fid, 'irf_shocks\n'); end
put('order', options_.order); put('pruning', options_.pruning); put('irf', options_.irf); put('replic', options_.replic); put('drop', options_.drop);
put('relative_irf', options_.relative_irf); put('ar', options_.ar); put('contemporaneous_correlation', options_.contemporaneous_correlation);
put('nblck', record.Nblck); put('mhdraws', replic); put('mh_drop', options_.mh_drop); put('mh_conf_sig', options_.mh_conf_sig);
put('MaxNumberOfBytes', options_.MaxNumberOfBytes); put('sub_draws', options_.sub_draws); put('acceptance_ratio', record.AcceptanceRatio);
put('log_marginal_density_mhm', oo_.MarginalDensity.ModifiedHarmonicMean);
for f = {'PosteriorIRF', 'PosteriorTheoreticalMoments'}, put(['has_' f{1}], isfield(oo_, f{1})); end
lines = splitlines(text);
for l = lines(startsWith(strtrim(lines), {'Estimation::compute_moments_varendo:', 'PosteriorIRF'}))', fprintf(fid, 'message,%s\n', strtrim(l{1})); end
arrays = cell(0, 2);
for b = 1:record.Nblck
    s = load(fullfile(metropolis, sprintf('%s_mh1_blck%d.mat', M_.fname, b)), 'x2', 'logpo2');
    assert(size(s.x2, 1) == replic);
    arrays = add(arrays, sprintf('chain_%d', b), [s.x2 s.logpo2]);
end
stats = {'posterior_mean', 'posterior_median', 'posterior_variance', 'posterior_hpdinf', 'posterior_hpdsup', 'posterior_deciles'};
for f = stats, arrays = dump_struct(arrays, ['oo:' f{1}], oo_.(f{1}), {}); end
arrays = add(arrays, 'metropolis_mean', oo_.posterior.metropolis.mean);
arrays = add(arrays, 'metropolis_variance', oo_.posterior.metropolis.Variance);
arrays = add(arrays, 'final_params', M_.params);          % the parameters of the model after the command
arrays = add(arrays, 'subsample', PO_SUBU);               % call, sub-draw, uniform of the chain, uniform of the draw
S = [];
for i = 1:numel(PO_SUBDRAWS), S = [S; i*ones(size(PO_SUBDRAWS{i}, 1), 1) PO_SUBDRAWS{i}]; end %#ok<AGROW>
arrays = add(arrays, 'subdraws', S);                      % call, parameters (MATLAB's order)
for f = {'PosteriorIRF', 'PosteriorTheoreticalMoments'}
    if isfield(oo_, f{1}), arrays = dump_struct(arrays, ['oo:' f{1}], oo_.(f{1}), setdiff(M_.endo_names, options_.varlist)); end
end
offset = 0;
bfid = fopen(fullfile(outdir, [name '.f64']), 'w', 'ieee-le');
for a = 1:size(arrays, 1)
    A = arrays{a, 2};
    fprintf(fid, 'array,%s,%d,%d,%d\n', arrays{a, 1}, offset, size(A, 1), size(A, 2));
    fwrite(bfid, A(:), 'float64');
    offset = offset + numel(A);
end
fclose(bfid);
fclose(fid);
assert(size(S, 2) == npar + 1);
normals = vertcat(PO_NORMALS{:});
if strcmp(name, 'nkm2_pruning')
    folder = fullfile(outdir, ['metropolis_' name]);
    if ~isfolder(folder), mkdir(folder); end
    for f = [dir(fullfile(metropolis, '*_mh*_blck*.mat')); dir(fullfile(metropolis, '*_mh_history_*.mat'))]', copyfile(fullfile(f.folder, f.name), fullfile(folder, f.name)); end
end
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
    for i = 1:numel(s), arrays = dump_struct(arrays, sprintf('%s{%d}', path, i), s{i}, skip); end
elseif isnumeric(s) || islogical(s)
    arrays = add(arrays, path, s);
end
end
