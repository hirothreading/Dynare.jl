% Converts the inputs of the Smets and Wouters (2007) replication (usmodel_data.mat,
% usmodel_mode.mat, usmodel_shock_decomp_mode.mat; see README.md) into usmodel_data.csv and
% usmodel_mode_point.csv, and checks that the clean model sw2007_original.mod (CSV data) computes
% the same thing as the untouched Smets_Wouters_2007_45.mod (.mat data). Run it through
% run_matlab.sh make_inputs. Uses MATLAB Dynare 7.2 routines only; no values are typed in here.

addpath(pwd);
outdir = getenv('OUT_DIR');
assert(~isempty(outdir), 'OUT_DIR is not set');
chk = fopen(fullfile(outdir, 'make_inputs_check.txt'), 'w');
say = @(varargin) fprintf(chk, varargin{:});
say('make_inputs_check.txt: written by make_inputs.m; do not edit.\n');
say('Dynare %s, MATLAB %s, %s, %s\n\n', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));

%% 1. Data: every series of usmodel_data.mat, with 17 significant digits, read back exactly
d = load('usmodel_data.mat');
series = fieldnames(d)';
X = cell2mat(cellfun(@(s) d.(s)(:), series, 'UniformOutput', false));
assert(size(X, 1) == 230 && size(X, 2) == numel(series) && all(isfinite(X(:))));
fid = fopen(fullfile(outdir, 'usmodel_data.csv'), 'w');
fprintf(fid, '%s\n', strjoin(series, ','));
fprintf(fid, [strjoin(repmat({'%.17g'}, 1, numel(series)), ',') '\n'], X');
fclose(fid);
copyfile(fullfile(outdir, 'usmodel_data.csv'), 'usmodel_data.csv');
assert(isequal(readmatrix('usmodel_data.csv'), X), 'usmodel_data.csv does not reproduce the .mat data');
say('usmodel_data.csv: %d observations of the series %s; read back equal to usmodel_data.mat (isequal).\n', size(X, 1), strjoin(series, ' '));

%% 2. The mode file used by the models (kept next to the models: mode_file=usmodel_mode)
copyfile('usmodel_mode.mat', fullfile(outdir, 'usmodel_mode.mat'));
m1 = load('usmodel_mode.mat');          % xparam1, hh (no parameter_names)
m2 = load('usmodel_shock_decomp_mode.mat');   % xparam1, hh, parameter_names

%% 3. Three runs, all with mode_compute=0 and the mode file usmodel_mode.mat:
%%    orig    the untouched Smets_Wouters_2007_45.mod (.mat data), without the prior_function / ksdensity /
%%            figure block (needs a figure) -- everything else kept: tex, write_latex_prior_table, shock_decomposition
%%    clean   sw2007_original.mod (CSV data)
%%    default sw2007_default.mod (CSV data), for the data and parameter order checks
src = fileread('Smets_Wouters_2007_45.mod');
a = strfind(src, 'all_positive = false;');
b = strfind(src, 'plot(xi,f);');
assert(isscalar(a) && isscalar(b) && a < b);
b = b + numel('plot(xi,f);') - 1;
removed = src(a:b);
assert(contains(removed, 'prior_function') && contains(removed, 'ksdensity') && contains(removed, 'figure'));
% The original run is in its own folder with the .mat data only: with usmodel_data.csv next to it,
% datafile=usmodel_data (no extension) is ambiguous for Dynare.
mkdir('orig_run');
fid = fopen(fullfile('orig_run', 'sw2007_orig_batch.mod'), 'w'); fwrite(fid, [src(1:a-1) src(b+1:end)]); fclose(fid);
copyfile('usmodel_data.mat', 'orig_run'); copyfile('usmodel_mode.mat', 'orig_run');
here = pwd;
say('\nOriginal run: Smets_Wouters_2007_45.mod with lines %d-%d removed (the prior_function / ksdensity / figure block, which needs a figure); nothing else changed, so tex, write_latex_prior_table and shock_decomposition y still run.\n', ...
    numel(strfind(src(1:a), newline)) + 1, numel(strfind(src(1:b), newline)) + 1);

res = struct();
runs = {'orig', 'sw2007_orig_batch'; 'clean', 'sw2007_original'; 'default', 'sw2007_default'};
for k = 1:size(runs, 1)
    if k == 1, cd('orig_run'); end
    dynare(runs{k, 2}, 'noclearall', 'nograph')
    r.names = bayestopt_.name(:);
    r.laplace = oo_.MarginalDensity.LaplaceApproximation;
    r.mode = oo_.posterior.optimization.mode;
    [fval, info, lprior] = eval_point(r.mode, M_, estim_params_, oo_, options_, bayestopt_);
    assert(info(1) == 0, 'the likelihood fails at the mode-file point');
    r.fval = fval; r.lprior = lprior;
    r.smoothed = oo_.SmoothedVariables;
    r.shocks = oo_.SmoothedShocks;
    if isfield(oo_, 'shock_decomposition'), r.sd = oo_.shock_decomposition; else, r.sd = []; end
    r.endo = M_.endo_names; r.exo = M_.exo_names;
    r.presample = options_.presample; r.lik_init = options_.lik_init; r.nobs = options_.nobs;
    [ds, ~] = makedataset(options_);
    r.data = ds.data;
    r.varobs = options_.varobs(:)';
    cd(here);
    res.(runs{k, 1}) = r;
end

%% 4. Checks
o = res.orig; c = res.clean; df = res.default;
% Dynare stores the data in the order of varobs
assert(isequal(o.varobs, c.varobs) && isequal(o.varobs, df.varobs));
Xobs = X(:, cellfun(@(v) find(strcmp(series, v)), o.varobs));
assert(isequal(c.data, Xobs) && isequal(df.data, Xobs), 'a clean model does not load the usmodel_data.mat data');
assert(isequal(o.data, Xobs), 'the original model does not load the usmodel_data.mat data');
say('\nData loaded by Dynare (columns in the order of varobs: %s): original (.mat) %dx%d, clean (CSV) %dx%d: isequal to usmodel_data.mat: yes.\n', strjoin(o.varobs, ' '), size(o.data), size(c.data));
assert(isequal(o.names, c.names) && isequal(o.names, df.names) && numel(o.names) == numel(m1.xparam1));
assert(isequal(o.mode, m1.xparam1) && isequal(c.mode, m1.xparam1), 'the mode is not the mode-file vector');
say('Estimated parameters: %d, same order in the three runs; the mode used is xparam1 of usmodel_mode.mat (isequal).\n', numel(o.names));
say('Options seen by dsge_likelihood: original presample=%d lik_init=%d; clean presample=%d lik_init=%d; default presample=%d lik_init=%d.\n', ...
    o.presample, o.lik_init, c.presample, c.lik_init, df.presample, df.lik_init);
say('\nMinus the log posterior kernel at the mode-file point (dsge_likelihood, %%.17g):\n  original %.17g\n  clean    %.17g\n  default  %.17g (default filter initialisation, no presample: a different objective)\n', o.fval, c.fval, df.fval);
say('Log posterior kernel (original) %.17g, log prior %.17g\n', -o.fval, o.lprior);
say('Laplace approximation of the log data density (from the hessian of the mode file):\n  original %.17g\n  clean    %.17g\n  default  %.17g\n', o.laplace, c.laplace, df.laplace);
assert(o.fval == c.fval, 'the log posterior differs between the original and the clean model');
assert(o.laplace == c.laplace, 'the Laplace approximation differs between the original and the clean model');
say('Original and clean: log posterior and Laplace approximation exactly equal (==).\n');
names = fieldnames(o.smoothed);
neq = 0;
for i = 1:numel(names)
    assert(isfield(c.smoothed, names{i}) && isequal(o.smoothed.(names{i}), c.smoothed.(names{i})), ...
           'smoothed %s differs between the original and the clean model', names{i});
    neq = neq + 1;
end
say('Smoothed variables of the original run (%d variables) exactly equal to the clean run''s.\n', neq);
names = fieldnames(o.shocks);
for i = 1:numel(names)
    assert(isequal(o.shocks.(names{i}), c.shocks.(names{i})), 'smoothed shock %s differs', names{i});
end
say('Smoothed shocks (%d) exactly equal.\n', numel(names));
assert(~isempty(o.sd) && isequal(o.sd, c.sd), 'shock decomposition differs between the original and the clean model');
say('Shock decomposition array (%s) of the original run exactly equal to the clean run''s.\n', mat2str(size(o.sd)));

%% 5. Mode points: usmodel_mode.mat and usmodel_shock_decomp_mode.mat
% the older Dynare spelling of shock names in parameter_names is 'ea', now 'stderr ea'
assert(isequal(m2.parameter_names(:), regexprep(o.names, '^stderr ', '')), 'parameter_names of usmodel_shock_decomp_mode.mat differ from the model''s order');
fid = fopen(fullfile(outdir, 'usmodel_mode_point.csv'), 'w');
fprintf(fid, 'name,usmodel_mode,usmodel_shock_decomp_mode\n');
for i = 1:numel(o.names)
    fprintf(fid, '%s,%.17g,%.17g\n', o.names{i}, m1.xparam1(i), m2.xparam1(i));
end
fclose(fid);
dm = abs(m1.xparam1 - m2.xparam1);
say('\nusmodel_mode.mat has xparam1 and hh only (no parameter_names; parameter order taken from Dynare, %d parameters).\n', numel(m1.xparam1));
say('usmodel_shock_decomp_mode.mat has xparam1, hh and parameter_names, which equal the model''s order (shocks spelled ''ea'', not ''stderr ea'', as in older Dynare versions). xparam1 equal to usmodel_mode.mat: %d; hh equal: %d.\n', ...
    isequal(m1.xparam1, m2.xparam1), isequal(m1.hh, m2.hh));
say('Largest absolute difference in xparam1: %.6g at %s; %d of %d entries differ.\n', max(dm), o.names{find(dm == max(dm), 1)}, nnz(dm), numel(dm));
idx = find(dm > 0);
for i = idx(:)'
    say('  %-20s usmodel_mode %.10g  shock_decomp_mode %.10g\n', o.names{i}, m1.xparam1(i), m2.xparam1(i));
end
fclose(chk);
fprintf('make_inputs: all checks passed\n');
