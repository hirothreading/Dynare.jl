% Fixtures of the parity test of the graphs of the estimation command (posterior graphs; see README.md).
% Run it through run_matlab.sh. Uses MATLAB Dynare 7.2 routines only; no expected value is typed in here.
%
% Copies of three Dynare routines are written into the (temporary) current folder, which MATLAB then uses
% instead of the originals; each draws the same figures as the original and records the numbers drawn:
% - kalman/plot_classical_smoother_results.m: yf (smoothed observed variables), dataset_info.rawdata,
%   oo_.SmoothedShocks, oo_.SmoothedMeasurementErrors and the measurement errors plotted (ME_plot_tol);
% - estimation/trace_plot.m: the draws plotted (all draws of the chains, mh_drop = 0) and, for one chain,
%   the moving average and its half-window options_.trace_plot_ma;
% - estimation/mh_autocorrelation_function.m: the autocorrelations plotted.
%
% Cases:
% - pg_sw (Smets and Wouters (2007), ../sw2007/sw2007_common.inc): MCMC of 2 x 500 draws from the mode of
%   ../mode_file/sw_newrat_mode.mat (mode_compute = 0), nodiagnostic, default graph options. Recorded:
%   oo_.posterior_density, oo_.prior_density, oo_.posterior_mode, the bandwidth of each posterior density
%   (mh_optimal_bandwidth on the sorted kept draws, as posterior_moments.m), draw_prior_density of each
%   parameter, pltorg(1:30), kernel_density_estimate and mh_optimal_bandwidth with each kernel (bandwidth
%   0) and the plug-in bandwidth (-1, the kernels that have one) on the draws of one parameter, the smoother
%   graphs, trace_plot and mh_autocorrelation_function calls (one chain, two chains, a smaller moving average
%   window, the posterior density), generate_trace_plots(1) and generate_trace_plots([1 2]), and the graph
%   files written. MATLAB's metropolis folder is copied to metropolis_pg_sw/.
% - variants of pg_sw with load_mh_file, mh_replic = 0 (MATLAB's draws of pg_sw) and the graph options
%   nograph, nodisplay, posterior_nograph, plot_priors = 0, graph_format = pdf, graph_format = (eps, pdf),
%   graph_format = none: the graph files written and whether oo_.prior_density and oo_.posterior_density
%   exist.
% - pg_priors (the prior shapes that SW2007 lacks, estimated measurement errors): draw_prior_density of each
%   parameter, the smoother graphs at the point of pg_priors_mode.mat (written here: the initial values of
%   estimated_params, Hessian = identity), the graph files written.
%
% Output (OUT_DIR): pg_sw.csv/.f64, pg_priors.csv/.f64 (two '#' lines; rows 'quantity,values...';
% 'names,...', 'plot_names,...': the estimated parameters in MATLAB's order (bayestopt_.name, get_the_name);
% 'array,<name>,<offset>,<rows>,<columns>' an index of the arrays in the .f64 file: float64, little endian,
% column-major, one after the other, offsets in numbers of float64); files.csv (variant,file: the graph files
% of each run); metropolis_pg_sw/; pg_priors_mode.mat.
%
% None of these runs reaches the locally patched lines of the Dynare 7.2 install (no OccBin, no mh_recover).

% Runs stock Dynare 7.2 (../_common/use_stock_dynare72.m: the .orig-72 copies of the locally patched files of the install,
% PORTING_STATUS.md, "Local patches in the Dynare 7.2 installs"); the status text goes into the header of each fixture.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
outdir = getenv('OUT_DIR');
assert(~isempty(outdir), 'OUT_DIR is not set');
dynare_config();
dynare_root = fileparts(which('dynare'));
global M_ options_ oo_ estim_params_ bayestopt_ PG_REC PG_TRACE PG_ACF PG_SMOOTHER

make_copy(fullfile(dynare_root, 'kalman', 'plot_classical_smoother_results.m'), ...
          {sprintf('if ~options_.nograph\n    [nbplt,nr,nc,~,~,nstar] = pltorg(n_varobs);'), ...
           sprintf(['global PG_REC PG_SMOOTHER\n' ...
                    'if isequal(PG_REC, true)\n' ...
                    '    if exist(''index'', ''var''), me_index_ = index; else, me_index_ = []; end\n' ...
                    '    if isfield(oo_, ''SmoothedMeasurementErrors''), me_ = oo_.SmoothedMeasurementErrors; else, me_ = struct(); end\n' ...
                    '    PG_SMOOTHER = struct(''yf'', yf, ''rawdata'', dataset_info.rawdata, ''shocks'', oo_.SmoothedShocks, ''me'', me_, ''me_index'', me_index_, ''nvn'', estim_params_.nvn);\n' ...
                    'end\n' ...
                    'if ~options_.nograph\n    [nbplt,nr,nc,~,~,nstar] = pltorg(n_varobs);'])});
make_copy(fullfile(dynare_root, 'estimation', 'trace_plot.m'), ...
          {sprintf('if ~isfolder(M_.dname)\n    mkdir(''.'',M_.dname);\nend'), ...
           sprintf(['global PG_REC PG_TRACE\n' ...
                    'if isequal(PG_REC, true)\n' ...
                    '    if n_nblocks_to_plot==1, ma_ = MovingAverage; n_ = N; else, ma_ = []; n_ = NaN; end\n' ...
                    '    PG_TRACE{end+1} = struct(''type'', type, ''blck'', blck, ''column'', column, ''draws'', PosteriorDraws, ''ma'', ma_, ''window'', n_);\n' ...
                    'end\n' ...
                    'if ~isfolder(M_.dname)\n    mkdir(''.'',M_.dname);\nend'])});
make_copy(fullfile(dynare_root, 'estimation', 'mh_autocorrelation_function.m'), ...
          {'hh_fig=dyn_figure(options_.nodisplay,''Name'',FigureName);', ...
           sprintf(['global PG_REC PG_ACF\n' ...
                    'if isequal(PG_REC, true)\n' ...
                    '    PG_ACF{end+1} = struct(''type'', type, ''blck'', blck, ''column'', column, ''autocor'', autocor, ''size'', options_.mh_autocorrelation_function_size);\n' ...
                    'end\n' ...
                    'hh_fig=dyn_figure(options_.nodisplay,''Name'',FigureName);'])});
clear functions
rehash
for f = {'plot_classical_smoother_results', 'trace_plot', 'mh_autocorrelation_function'}
    assert(startsWith(which(f{1}), pwd), 'the copy of %s is not used', f{1});
end

ffid = fopen(fullfile(outdir, 'files.csv'), 'w');
fx('header', ffid, 'Graph files written by MATLAB Dynare 7.2 in each run (test/parity/posterior_graphs/README.md); no run reaches the locally patched lines of the Dynare 7.2 install (no OccBin, no mh_recover)', 'make_fixtures.m', stock_status);
fprintf(ffid, 'variant,file\n');

%% pg_sw: the MCMC
PG_REC = true; PG_TRACE = {}; PG_ACF = {}; PG_SMOOTHER = [];
src_sw = fileread('pg_sw.mod');
clean_graphs('pg_sw');
t0 = tic;
run_mod('pg_sw', src_sw);
elapsed = toc(t0);
list_files(ffid, 'pg_sw', 'default');
mdir = fullfile(outdir, 'metropolis_pg_sw');
if ~isfolder(mdir), mkdir(mdir); end
delete(fullfile(mdir, '*.mat'));
for f = [dir(fullfile('pg_sw', 'metropolis', 'pg_sw_mh*_blck*.mat')); dir(fullfile('pg_sw', 'metropolis', 'pg_sw_mh_history_*.mat'))]'
    copyfile(fullfile(f.folder, f.name), fullfile(mdir, f.name));
end

fid = fopen(fullfile(outdir, 'pg_sw.csv'), 'w');
fx('header', fid, sprintf('Posterior graphs of MATLAB Dynare 7.2''s estimation command, Smets and Wouters (2007), case pg_sw (see README.md); MATLAB run %.1f s; which gaminv: %s; which betainv: %s; which norminv: %s; which wblinv: %s. Arrays in pg_sw.f64. No run reaches the locally patched lines of the Dynare 7.2 install (no OccBin, no mh_recover).', ...
                          elapsed, which('gaminv'), which('betainv'), which('norminv'), which('wblinv')), 'make_fixtures.m', stock_status);
arrays = cell(0, 2);
npar = numel(bayestopt_.name);
fprintf(fid, 'names,%s\n', strjoin(bayestopt_.name', ','));
fprintf(fid, 'plot_names,%s\n', strjoin(plot_names(npar), ','));
fx('row', fid, 'npar', npar);
fx('row', fid, 'mh_nblck', options_.mh_nblck);
fx('row', fid, 'mh_drop', options_.mh_drop);
fx('row', fid, 'trace_plot_ma', options_.trace_plot_ma);
fx('row', fid, 'mh_autocorrelation_function_size', options_.mh_autocorrelation_function_size);
fx('row', fid, 'ME_plot_tol', options_.ME_plot_tol);
fx('row', fid, 'nodisplay', options_.nodisplay);
P = zeros(30, 6);
for n = 1:30
    [a1, a2, a3, a4, a5, a6] = pltorg(n);
    P(n, :) = [a1 a2 a3 a4 a5 a6];
end
arrays = add(arrays, 'pltorg', P);                       % nbplt, nr, nc, lr, lc, nstar for 1:30
arrays = add_priors(arrays, npar);
pmode = zeros(npar, 1);
bw = zeros(npar, 1);
for i = 1:npar
    [type, name] = type_and_name(i, M_, estim_params_, options_);
    arrays = add(arrays, sprintf('posterior_density_%d', i), oo_.posterior_density.(type).(name));
    arrays = add(arrays, sprintf('prior_density_oo_%d', i), oo_.prior_density.(type).(name));
    pmode(i) = oo_.posterior_mode.(type).(name);
    xx = sort(GetAllPosteriorDraws(options_, M_.dname, M_.fname, i));
    bw(i) = mh_optimal_bandwidth(xx, numel(xx), 0, 'gaussian');
end
arrays = add(arrays, 'posterior_mode', pmode);
arrays = add(arrays, 'bandwidth', bw);
% the kernels and bandwidth rules on the kept draws of the first parameter
xx = sort(GetAllPosteriorDraws(options_, M_.dname, M_.fname, 1));
kernels = {'gaussian', 'uniform', 'triangle', 'epanechnikov', 'quartic', 'triweight', 'cosinus'};
for k = 1:numel(kernels)
    for b = [0 -1]
        if b == -1 && ~any(strcmp(kernels{k}, {'gaussian', 'triweight', 'cosinus'})), continue, end
        h = mh_optimal_bandwidth(xx, numel(xx), b, kernels{k});
        [x, f] = kernel_density_estimate(xx, 512, numel(xx), h, kernels{k});
        arrays = add(arrays, sprintf('kde_%s_%d', kernels{k}, -b), [x f]);
        % [real imag]: the plug-in bandwidth can be complex (Dynare bug, DYNARE_BUGS.md #795), the density is
        % then the real part of a complex convolution
        fx('row', fid, sprintf('kde_h_%s_%d', kernels{k}, -b), [real(h) imag(h)]);
    end
end
% MATLAB's plug-in rules refused (uniform kernel) and broken (bandwidth = -2, Dynare bug: undefined n)
fx('row', fid, 'kde_error_uniform_1', raises(@() mh_optimal_bandwidth(xx, numel(xx), -1, 'uniform')));
fx('row', fid, 'kde_error_gaussian_2', raises(@() mh_optimal_bandwidth(xx, numel(xx), -2, 'gaussian')));
arrays = add_smoother(arrays);

% trace plots and autocorrelations
PG_TRACE = {}; PG_ACF = {};
trace_plot(options_, M_, estim_params_, 'PosteriorDensity', 1);
trace_plot(options_, M_, estim_params_, 'DeepParameter', 2, 'crpi');
trace_plot(options_, M_, estim_params_, 'StructuralShock', 1, 'ea');
trace_plot(options_, M_, estim_params_, 'DeepParameter', [1 2], 'csigma');
trace_plot(options_, M_, estim_params_, 'PosteriorDensity', [1 2]);
opt_ma = options_;
opt_ma.trace_plot_ma = 50;
trace_plot(opt_ma, M_, estim_params_, 'DeepParameter', 1, 'cfc');
mh_autocorrelation_function(options_, M_, estim_params_, 'DeepParameter', 1, 'crpi');
mh_autocorrelation_function(options_, M_, estim_params_, 'StructuralShock', 2, 'em');
% the posterior density has no autocorrelation function: an error without a name (MATLAB's 'Not enough
% input arguments'), nothing (no figure) with one
acf_pd_error = raises(@() mh_autocorrelation_function(options_, M_, estim_params_, 'PosteriorDensity', 1));
mh_autocorrelation_function(options_, M_, estim_params_, 'PosteriorDensity', 1, 'crpi');
fx('row', fid, 'trace_count', numel(PG_TRACE));
for k = 1:numel(PG_TRACE)
    t = PG_TRACE{k};
    fprintf(fid, 'trace_type_%d,%s\n', k, t.type);
    fx('row', fid, sprintf('trace_blck_%d', k), t.blck);
    fx('row', fid, sprintf('trace_column_%d', k), t.column);
    fx('row', fid, sprintf('trace_window_%d', k), t.window);
    arrays = add(arrays, sprintf('trace_draws_%d', k), t.draws);
    if ~isempty(t.ma), arrays = add(arrays, sprintf('trace_ma_%d', k), t.ma); end
end
fx('row', fid, 'acf_count', numel(PG_ACF));
fx('row', fid, 'acf_posterior_density_error', acf_pd_error);
for k = 1:numel(PG_ACF)
    t = PG_ACF{k};
    fprintf(fid, 'acf_type_%d,%s\n', k, t.type);
    fx('row', fid, sprintf('acf_blck_%d', k), t.blck);
    fx('row', fid, sprintf('acf_column_%d', k), t.column);
    arrays = add(arrays, sprintf('acf_%d', k), t.autocor);
end
list_files(ffid, 'pg_sw', 'trace');
clean_graphs('pg_sw');
PG_REC = false;
generate_trace_plots(1);
list_files(ffid, 'pg_sw', 'generate_trace_plots_1');
clean_graphs('pg_sw');
generate_trace_plots([1 2]);
list_files(ffid, 'pg_sw', 'generate_trace_plots_12');
write_arrays(fid, arrays, fullfile(outdir, 'pg_sw.f64'));
fclose(fid);

%% the variants of pg_sw: MATLAB's draws loaded, other graph options
variants = {'nograph', 'nograph'; 'nodisplay', 'nodisplay'; 'posterior_nograph', 'posterior_nograph';
            'plot_priors_0', 'plot_priors=0'; 'graph_format_pdf', 'graph_format=pdf';
            'graph_format_eps_pdf', 'graph_format=(eps,pdf)'; 'graph_format_none', 'graph_format=none'};
for v = 1:size(variants, 1)
    src = strrep(src_sw, 'mh_replic=500,', sprintf('mh_replic=0, load_mh_file, %s,', variants{v, 2}));
    assert(~strcmp(src, src_sw));
    clean_graphs('pg_sw');
    run_mod('pg_sw', src);
    list_files(ffid, 'pg_sw', variants{v, 1});
    fprintf(ffid, '%s,has_prior_density=%d\n', variants{v, 1}, isfield(oo_, 'prior_density'));
    fprintf(ffid, '%s,has_posterior_density=%d\n', variants{v, 1}, isfield(oo_, 'posterior_density'));
end

%% pg_priors: the other prior shapes; the smoother graphs with measurement errors
PG_REC = true; PG_SMOOTHER = [];
src_pr = fileread('pg_priors.mod');
% a first run without the mode file (mode_compute = 0: no smoother, no MCMC) gives the names and initial values
run_mod('pg_priors', strrep(src_pr, 'mode_file=pg_priors_mode, ', ''));
xparam1 = [estim_params_.var_exo(:, 2); estim_params_.var_endo(:, 2); estim_params_.corrx(:, 3); estim_params_.corrn(:, 3); estim_params_.param_vals(:, 2)];
parameter_names = bayestopt_.name;
hh = eye(numel(xparam1));
save('pg_priors_mode.mat', 'xparam1', 'hh', 'parameter_names');
copyfile('pg_priors_mode.mat', fullfile(outdir, 'pg_priors_mode.mat'));
clean_graphs('pg_priors');
run_mod('pg_priors', src_pr);
list_files(ffid, 'pg_priors', 'pg_priors');
fid = fopen(fullfile(outdir, 'pg_priors.csv'), 'w');
fx('header', fid, 'Posterior graphs of MATLAB Dynare 7.2''s estimation command, the other prior shapes, case pg_priors (see README.md). Arrays in pg_priors.f64. No run reaches the locally patched lines of the Dynare 7.2 install (no OccBin, no mh_recover).', 'make_fixtures.m', stock_status);
arrays = cell(0, 2);
npar = numel(bayestopt_.name);
fprintf(fid, 'names,%s\n', strjoin(bayestopt_.name', ','));
fprintf(fid, 'plot_names,%s\n', strjoin(plot_names(npar), ','));
fx('row', fid, 'npar', npar);
fx('row', fid, 'pshape', bayestopt_.pshape);
fx('row', fid, 'p3', bayestopt_.p3);
fx('row', fid, 'p4', bayestopt_.p4);
fx('row', fid, 'p6', bayestopt_.p6);
fx('row', fid, 'p7', bayestopt_.p7);
arrays = add(arrays, 'xparam1', xparam1);
arrays = add_priors(arrays, npar);
arrays = add_smoother(arrays);
write_arrays(fid, arrays, fullfile(outdir, 'pg_priors.f64'));
fclose(fid);
fclose(ffid);
fprintf('make_fixtures: done\n');

function run_mod(name, src)
% the .mod file with MATLAB's parallel sampler switched off (so that every MCMC is serial), written over
% the copy in the temporary folder, then run
lines = splitlines(src);
k = find(startsWith(strtrim(lines), 'estimation('));
assert(numel(k) == 1, 'one estimation statement expected in %s.mod', name);
lines{k} = sprintf('verbatim;\noptions_.parallel_info.use_pct.estimation.sampler = false;\nend;\n%s', lines{k});
fid = fopen([name '.mod'], 'w'); fprintf(fid, '%s\n', strjoin(lines, newline)); fclose(fid);
fx('clear');
dynare(name, 'noclearall');
end

function clean_graphs(name)
d = fullfile(name, 'graphs');
if isfolder(d)
    delete(fullfile(d, '*'));
end
end

function list_files(ffid, name, variant)
d = dir(fullfile(name, 'graphs'));
for f = d'
    if f.isdir, continue, end
    fprintf(ffid, '%s,%s\n', variant, f.name);
end
end

function names = plot_names(npar)
global M_ estim_params_ options_
names = cell(1, npar);
for i = 1:npar
    names{i} = get_the_name(i, 0, M_, estim_params_, options_.varobs);
end
end

function arrays = add_priors(arrays, npar)
global bayestopt_
for i = 1:npar
    [x, f] = draw_prior_density(i, bayestopt_);
    arrays = add(arrays, sprintf('prior_grid_%d', i), [x(:) f(:)]);
end
end

function arrays = add_smoother(arrays)
global PG_SMOOTHER M_ options_
s = PG_SMOOTHER;
assert(~isempty(s), 'plot_classical_smoother_results was not called');
arrays = add(arrays, 'smoother_yf', s.yf);                 % observed variables (options_.varobs) x periods
arrays = add(arrays, 'smoother_rawdata', s.rawdata);       % periods x observed variables
S = zeros(numel(s.shocks.(M_.exo_names{1})), M_.exo_nbr);
for k = 1:M_.exo_nbr
    S(:, k) = s.shocks.(M_.exo_names{k});
end
arrays = add(arrays, 'smoother_shocks', S);                % periods x shocks (M_.exo_names)
if s.nvn
    E = zeros(size(S, 1), numel(options_.varobs));
    for k = 1:numel(options_.varobs)
        E(:, k) = s.me.(options_.varobs{k});
    end
    arrays = add(arrays, 'smoother_me', E);                % periods x observed variables
    arrays = add(arrays, 'smoother_me_index', s.me_index(:));
end
end

function [type, name] = type_and_name(ip, M_, estim_params_, options_)
nvx = estim_params_.nvx;
nvn = estim_params_.nvn;
assert(estim_params_.ncx == 0 && estim_params_.ncn == 0 && estim_params_.nsx == 0 && estim_params_.nendoinit == 0, ...
       'only standard deviations and parameters are handled');
if ip <= nvx
    type = 'shocks_std';
    name = M_.exo_names{estim_params_.var_exo(ip, 1)};
elseif ip <= nvx + nvn
    type = 'measurement_errors_std';
    name = options_.varobs{estim_params_.nvn_observable_correspondence(ip - nvx, 1)};
else
    type = 'parameters';
    name = M_.param_names{estim_params_.param_vals(ip - nvx - nvn, 1)};
end
end

function r = raises(f)
try
    f();
    r = 0;
catch
    r = 1;
end
end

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

function arrays = add(arrays, aname, A)
arrays(end + 1, :) = {aname, double(A)};
end

function write_arrays(fid, arrays, f64)
offset = 0;
bfid = fopen(f64, 'w', 'ieee-le');
for a = 1:size(arrays, 1)
    A = arrays{a, 2};
    fprintf(fid, 'array,%s,%d,%d,%d\n', arrays{a, 1}, offset, size(A, 1), size(A, 2));
    fwrite(bfid, A(:), 'float64');
    offset = offset + numel(A);
end
fclose(bfid);
end
