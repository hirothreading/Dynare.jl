% How far MATLAB's own log posterior moves at the starting points of the slice sampler under the perturbation of the measured-noise criterion
% (../measured_noise.jl), for the check of the log posterior at these points in test_slice_sampler.jl. Run through run_matlab.sh make_noise, on the
% machine of the fixtures and on the stock Dynare 7.2 files. No value is typed in.
%
% The prior mode and the draws from the prior where chains start are far from the mode of the posterior (log posteriors of -4000 to -13000, where the shocks
% are ten times too small for the data): the log likelihood is a sum of large terms. The cases of cases.txt named below run with mh_replic = 1 and a
% copy of slice_sampler.m that first evaluates the objective at the starting point: a base evaluation, which must reproduce initial_logpost of
% fixtures.csv bit for bit, and 4 with every parameter p of the model and of the point replaced by p*(1 + 1e-13*s) (1e-13*s for p = 0), s = +-1.
%
% Output: noise.csv: case,chain,initial_logpost,base,move (the maximum over the 4 of |perturbed - base|). Signs:
% RandStream('mt19937ar', 'Seed', 20261222), 2*(rand(n, 4) > 0.5) - 1 for the parameters of the model, then for those of the point.
stock = use_stock_dynare72();
outdir = getenv('OUT_DIR');
global SL_START
root = fileparts(which('dynare'));
src = fileread(fullfile(root, 'estimation', 'slice_sampler.m'));
anchor = 'endo_init_state = false;';
k = strfind(src, anchor);
assert(~isempty(k), 'make_noise: anchor not found in slice_sampler.m');
src = [src(1:k(1)-1) 'slice_noise(objective_function, theta, varargin{:});' newline src(k(1):end)];
fid = fopen('slice_sampler.m', 'w'); fwrite(fid, src); fclose(fid);
clear functions
rehash
assert(startsWith(which('slice_sampler'), pwd), 'the copy of slice_sampler is not used');
fn = fopen(fullfile(outdir, 'noise.csv'), 'w');
fx('header', fn, 'Moves of MATLAB''s log posterior at the starting points under parameters times (1 + 1e-13 s), 4 runs, seed 20261222: case,chain,quantity,base,move.', 'make_noise.m', stock);
lines = splitlines(fileread('fixtures.csv'));
for name = {'one', 'two'}
    c = lines_of('cases.txt', [name{1} '|']);
    c = strsplit(c{1}, '|', 'CollapseDelimiters', false);
    sessions = strsplit(c{3}, ';;');
    data = 'datafile=''usmodel_data.csv'', first_obs=1, nobs=80, plot_priors=0, nograph';
    options = regexprep(strrep(sessions{1}, '<o>', data), 'mh_replic=\d+', 'mh_replic=1');
    fid = fopen([name{1} '.mod'], 'w');
    fprintf(fid, '%s\nverbatim;\noptions_.parallel_info.use_pct.estimation.sampler = false;\nend;\nestimation(%s, nodiagnostic);\n', fileread([c{2} '.mod']), options);
    fclose(fid);
    SL_START = zeros(0, 2);
    fx('clear');
    try
        dynare(name{1}, 'noclearall', 'nointeractive');
    catch ME
        fprintf('%s stops after the sampler: %s\n', name{1}, ME.message);    % one draw is too few for the statistics
    end
    for b = 1:size(SL_START, 1)
        committed = lines(startsWith(lines, sprintf('%s,1,initial_logpost,%d,', name{1}, b)));
        v = strsplit(committed{1}, ',');
        assert(str2double(v{end}) == SL_START(b, 1), 'make_noise: the base does not reproduce fixtures.csv (%s, chain %d)', name{1}, b);
        fx('row', fn, sprintf('%s,%d,initial_logpost', name{1}, b), SL_START(b, :));
    end
end
fclose(fn);
fprintf('make_noise: done\n');

function l = lines_of(file, start)
l = splitlines(fileread(file));
l = l(startsWith(l, start));
end
