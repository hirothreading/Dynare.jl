% Fixtures of the parity test of the posterior IRF, posterior smoother, forecast and calib_smoother graphs
% (test/parity/posterior_graphs2, see README.md). Run it through run_matlab.sh. Uses MATLAB Dynare 7.2 routines
% only; no expected value is typed in here.
%
% Copies of three Dynare routines are written into the (temporary) current folder, which MATLAB then uses
% instead of the originals; each does what the original does and records:
% - dyn_saveas.m: before saving, what the figure holds (pg2_record_figure.m: the file name, the figure's
%   name, the subplot grid and title of each axes, every line and area with its XData, YData, style,
%   colour, BaseValue, the axis limits);
% - estimation/get_posterior_subsample.m: the two uniforms of each sub-draw and the parameter draws it
%   returns, per call (PosteriorIRF, prior_posterior_statistics), as ../mcmc_options/make_fixtures_sw2007.m;
% - estimation/prior_posterior_statistics_core.m: the parameter draw of each smoother/forecast run and the
%   standard normal shocks of each PointForecast path.
%
% Cases (one dynare run each, in a fresh session state; files written in <model>/graphs and <model>/Output):
% - pg2_sw: pg2_sw.mod, Smets and Wouters (2007) at the mode of ../mode_file/sw_newrat_mode.mat, MCMC 2 x 60
%   draws, sub_draws = 25, mh_conf_sig = 0.8, bayesian_irf (irf = 6), smoother, filtered_vars, forecast = 4,
%   ten variables. Its metropolis folder is copied to metropolis_pg2_sw/.
% - pg2_irf: pg2_sw.mod with mh_replic = 0, load_mh_file (MATLAB's draws of pg2_sw), sub_draws = 8 (too few
%   for HPD intervals at mh_conf_sig = 0.9: no band), bayesian_irf with irf = 5, relative_irf,
%   irf_shocks = (ea, em), irf_plot_threshold = 0.5; no smoother.
% - pg2_v_<variant>: pg2_sw.mod with mh_replic = 0, load_mh_file, sub_draws = 10 and the graph options
%   nograph, posterior_nograph, posterior_graph, nodisplay, graph_format = pdf: the files written;
%   pg2_v_ss_nograph: the same after stoch_simul(nograph) (options_.nograph persists: no file).
% - pg2_cs, pg2_cs_ng: calib_smoother on SW2007 at its calibration, without and after stoch_simul(nograph).
% - pg2_fc, pg2_fc_ng: the forecast command on SW2007 (13 variables), without and after stoch_simul(nograph).
% - pg2_fc_me: the forecast command with measurement errors (fs2000), conf_sig = 0.8, graph_format = (eps, pdf).
% - pg2_est_fc: estimation(forecast = 4) without MCMC (SW2007 at the mode file's point): the classical
%   smoother's graphs and the forecasts.
%
% Output (OUT_DIR), per case: <case>.csv (two '#' lines; then rows
%   'fig,<f>,<folder>,<file>,<figure name>'                       (folder: graphs or Output)
%   'formats,<f>,<format>...', 'nodisplay,<f>,<0|1>'
%   'axes,<f>,<a>,<rows>,<columns>,<position>,<title>'
%   'lim,<f>,<a>,<xlim1>,<xlim2>,<ylim1>,<ylim2>,<xauto>,<yauto>'
%   'obj,<f>,<a>,<o>,<type>,<line style>,<r>,<g>,<b>,<line width>,<BaseValue>,<points>,<XData is 1:points>'
%       (the data, for the figures the case compares: array 'xy_<f>_<a>_<o>', YData, or [XData YData] when
%       XData is not 1:points)
%   'quantity,values...' for the options; 'names,...' (estimated parameters, MATLAB's order), 'varlist,...';
%   'array,<name>,<offset>,<rows>,<columns>' an index of the arrays in <case>.f64: float64, little endian,
%   column-major, one after the other, offsets in numbers of float64),
% and files.csv (case,folder,file: the graph files in <model>/graphs and <model>/Output after each run).
%
% None of these runs reaches the locally patched lines of the Dynare 7.2 install (no OccBin, so no OccBin PKF
% likelihood and no OccBin solver failure; no mh_recover).

% Runs stock Dynare 7.2 (../_common/use_stock_dynare72.m: the .orig-72 copies of the locally patched files of the install,
% PORTING_STATUS.md, "Local patches in the Dynare 7.2 installs"); the status text goes into the header of each fixture.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
outdir = getenv('OUT_DIR');
assert(~isempty(outdir), 'OUT_DIR is not set');
dynare_config();
dynare_root = fileparts(which('dynare'));
global PG2_REC PG2_FIGS PG2_GRIDPOS MO_SUBU MO_SUBDRAWS MO_PPSDRAWS %#ok<NUSED>

make_copy(fullfile(dynare_root, 'dyn_saveas.m'), ...
          {sprintf('if any(strcmp(''eps'',cellstr(graph_format)))\n    if isoctave'), ...
           sprintf(['global PG2_REC PG2_FIGS\n' ...
                    'if isequal(PG2_REC, true), PG2_FIGS{end+1} = pg2_record_figure(h, fname, nodisplay, graph_format); end\n' ...
                    'if any(strcmp(''eps'',cellstr(graph_format)))\n    if isoctave'])});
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
for f = {'dyn_saveas', 'get_posterior_subsample', 'prior_posterior_statistics_core'}
    assert(startsWith(which(f{1}), pwd), 'the copy of %s is not used', f{1});
end

% the axes positions MATLAB's subplot gives for each grid the graphs use
grids = [1 1; 2 1; 3 1; 2 2; 3 2; 3 3; 3 4];
PG2_GRIDPOS = {};
hf = figure('visible', 'off');
for g = 1:size(grids, 1)
    for p = 1:prod(grids(g, :))
        clf(hf);
        ax = subplot(grids(g, 1), grids(g, 2), p);
        PG2_GRIDPOS{end+1} = struct('r', grids(g, 1), 'c', grids(g, 2), 'p', p, 'pos', ax.Position); %#ok<SAGROW>
    end
end
close(hf);
for i = 1:numel(PG2_GRIDPOS)
    for j = i+1:numel(PG2_GRIDPOS)
        assert(max(abs(PG2_GRIDPOS{i}.pos - PG2_GRIDPOS{j}.pos)) > 1e-12, 'two subplot positions coincide');
    end
end

ffid = fopen(fullfile(outdir, 'files.csv'), 'w');
fx('header', ffid, 'Graph files written by MATLAB Dynare 7.2 in each run (test/parity/posterior_graphs2/README.md); no run reaches the locally patched lines of the Dynare 7.2 install (no OccBin, no mh_recover)', 'make_fixtures.m', stock_status);
fprintf(ffid, 'case,folder,file\n');

src_sw = fileread('pg2_sw.mod');
est_sw = 'mh_replic=60, mh_nblocks=2, mh_jscale=0.3, nodiagnostic, plot_priors=0, sub_draws=25, mh_conf_sig=0.8, bayesian_irf, irf=6, smoother, filtered_vars, forecast=4';
assert(numel(strfind(src_sw, est_sw)) == 1);

%% pg2_sw: the MCMC and every posterior graph
run_case('pg2_sw', 'pg2_sw', src_sw, outdir, ffid, true, 'pg2_sw_(Bayesian_IRF|SmoothedVariables|SmoothedShocks_|Constant|Trend|UpdatedVariables|FilteredVariables|MeanForecast|PointForecast)', stock_status);
mdir = fullfile(outdir, 'metropolis_pg2_sw');
if ~isfolder(mdir), mkdir(mdir); end
delete(fullfile(mdir, '*.mat'));
for f = [dir(fullfile('pg2_sw', 'metropolis', 'pg2_sw_mh*_blck*.mat')); dir(fullfile('pg2_sw', 'metropolis', 'pg2_sw_mh_history_*.mat'))]'
    copyfile(fullfile(f.folder, f.name), fullfile(mdir, f.name));
end

%% pg2_irf: the IRF options, MATLAB's draws loaded
run_case('pg2_irf', 'pg2_sw', strrep(src_sw, est_sw, ...
         'mh_replic=0, load_mh_file, mh_nblocks=2, nodiagnostic, plot_priors=0, sub_draws=8, bayesian_irf, irf=5, relative_irf, irf_shocks=(ea,em), irf_plot_threshold=0.5'), ...
         outdir, ffid, true, 'pg2_sw_Bayesian_IRF', stock_status);

%% the graph options (files only)
base = 'mh_replic=0, load_mh_file, mh_nblocks=2, nodiagnostic, plot_priors=0, sub_draws=10, bayesian_irf, irf=6, smoother, filtered_vars, forecast=4';
variants = {'nograph', 'nograph'; 'posterior_nograph', 'posterior_nograph'; 'posterior_graph', 'posterior_graph'; ...
            'nodisplay', 'nodisplay'; 'pdf', 'graph_format=pdf'};
for v = 1:size(variants, 1)
    run_case(['pg2_v_' variants{v, 1}], 'pg2_sw', strrep(src_sw, est_sw, [base ', ' variants{v, 2}]), outdir, ffid, true, '^$', stock_status);
end
% an earlier stoch_simul(nograph): options_.nograph persists into the estimation command
assert(numel(strfind(src_sw, 'estimation(')) == 1);
src_ng = strrep(strrep(src_sw, est_sw, base), 'estimation(', sprintf('stoch_simul(order=1, irf=0, noprint, nograph);\nestimation('));
run_case('pg2_v_ss_nograph', 'pg2_sw', src_ng, outdir, ffid, true, '^$', stock_status);

%% calib_smoother, forecast
for c = {'pg2_cs', 'pg2_cs_ng', 'pg2_fc', 'pg2_fc_ng', 'pg2_fc_me'}
    run_case(c{1}, c{1}, fileread([c{1} '.mod']), outdir, ffid, false, '.', stock_status);
end
run_case('pg2_est_fc', 'pg2_est_fc', fileread('pg2_est_fc.mod'), outdir, ffid, false, '^forcst', stock_status);

fclose(ffid);
fprintf('make_fixtures: done\n');

function run_case(tag, model, src, outdir, ffid, estimation, data_pattern, stock_status)
% runs <model>.mod with the text src (written over the copy in the temporary folder, MATLAB's parallel
% sampler switched off), the graph folders emptied first, and writes the case's fixtures: every figure's
% structure, and the data of the objects of the figures whose file name matches the regular expression
% data_pattern (the others are compared elsewhere: ../posterior_graphs)
global M_ options_ bayestopt_ PG2_REC PG2_FIGS MO_SUBU MO_SUBDRAWS MO_PPSDRAWS
if estimation
    lines = splitlines(src);
    k = find(startsWith(strtrim(lines), 'estimation('));
    assert(numel(k) == 1, 'one estimation statement expected');
    lines{k} = sprintf('verbatim;\noptions_.parallel_info.use_pct.estimation.sampler = false;\nend;\n%s', lines{k});
    src = strjoin(lines, newline);
end
original = fileread([model '.mod']);
fid = fopen([model '.mod'], 'w'); fprintf(fid, '%s\n', src); fclose(fid);
for d = {'graphs', 'Output'}
    if isfolder(fullfile(model, d{1})), delete(fullfile(model, d{1}, '*')); end
end
close all force
fx('clear');
PG2_FIGS = {}; MO_SUBU = []; MO_SUBDRAWS = {}; MO_PPSDRAWS = [];
setappdata(0, 'MO_FCNORM', []);
PG2_REC = true;
t0 = tic;
dynare(model, 'noclearall');
elapsed = toc(t0);
PG2_REC = false;
fcnorm = getappdata(0, 'MO_FCNORM');
fid = fopen([model '.mod'], 'w'); fwrite(fid, original); fclose(fid);
for d = {'graphs', 'Output'}
    for f = dir(fullfile(model, d{1}))'
        [~, ~, ext] = fileparts(f.name);
        if ~f.isdir && any(strcmp(ext, {'.eps', '.pdf', '.fig'}))
            fprintf(ffid, '%s,%s,%s\n', tag, d{1}, f.name);
        end
    end
end

fid = fopen(fullfile(outdir, [tag '.csv']), 'w');
fx('header', fid, sprintf('Graphs drawn by MATLAB Dynare 7.2, case %s (test/parity/posterior_graphs2/README.md); MATLAB run %.1f s. Arrays in %s.f64. No run reaches the locally patched lines of the Dynare 7.2 install (no OccBin, no mh_recover).', ...
                          tag, elapsed, tag), 'make_fixtures.m', stock_status);
arrays = cell(0, 2);
fx('row', fid, 'nograph', options_.nograph);
fx('row', fid, 'nodisplay', options_.nodisplay);
if estimation
    fprintf(fid, 'names,%s\n', strjoin(bayestopt_.name', ','));
    fprintf(fid, 'varlist,%s\n', strjoin(options_.varlist', ','));
    fx('row', fid, 'mh_nblck', options_.mh_nblck);
    fx('row', fid, 'mh_drop', options_.mh_drop);
    fx('row', fid, 'mh_conf_sig', options_.mh_conf_sig);
    fx('row', fid, 'sub_draws', options_.sub_draws);
    fx('row', fid, 'MaxNumberOfBytes', options_.MaxNumberOfBytes);
    fx('row', fid, 'irf', options_.irf);
    fx('row', fid, 'relative_irf', options_.relative_irf);
    fx('row', fid, 'irf_plot_threshold', options_.impulse_responses.plot_threshold);
    fx('row', fid, 'no_graph_posterior', options_.no_graph.posterior);
    fx('row', fid, 'forecast', options_.forecast);
    fx('row', fid, 'riccati_tol', options_.riccati_tol);
    if ~isempty(MO_SUBU)
        arrays = add(arrays, 'subsample', MO_SUBU);       % call, sub-draw, uniform of the chain, uniform of the draw
        D = [];
        for c = 1:numel(MO_SUBDRAWS)
            D = [D; c * ones(size(MO_SUBDRAWS{c}, 1), 1) MO_SUBDRAWS{c}]; %#ok<AGROW>
        end
        arrays = add(arrays, 'subdraws', D);              % call, parameters (MATLAB's order)
    end
    if ~isempty(MO_PPSDRAWS), arrays = add(arrays, 'ppsdraws', MO_PPSDRAWS); end
    if ~isempty(fcnorm), arrays = add(arrays, 'fcnormals', fcnorm); end
end
for f = 1:numel(PG2_FIGS)
    r = PG2_FIGS{f};
    fprintf(fid, 'fig,%d,%s,%s,%s\n', f, r.folder, r.file, r.name);
    fprintf(fid, 'formats,%d,%s\n', f, strjoin(r.formats, ','));
    fprintf(fid, 'nodisplay,%d,%d\n', f, r.nodisplay);
    for a = 1:numel(r.axes)
        s = r.axes{a};
        fprintf(fid, 'axes,%d,%d,%d,%d,%d,%s\n', f, a, s.grid(1), s.grid(2), s.grid(3), s.title);
        fprintf(fid, 'lim,%d,%d,%.17g,%.17g,%.17g,%.17g,%d,%d\n', f, a, s.xlim(1), s.xlim(2), s.ylim(1), s.ylim(2), s.xauto, s.yauto);
        for o = 1:numel(s.objs)
            b = s.objs{o};
            % XData: 'seq' when it is 1:n (stored only otherwise, as the first column of the array)
            seq = isequal(b.x(:)', 1:numel(b.x));
            fprintf(fid, 'obj,%d,%d,%d,%s,%s,%.17g,%.17g,%.17g,%.17g,%.17g,%d,%d\n', f, a, o, b.type, b.style, b.color(1), b.color(2), b.color(3), b.width, b.base, numel(b.x), seq);
            if ~isempty(regexp(r.file, data_pattern, 'once'))
                if seq
                    arrays = add(arrays, sprintf('xy_%d_%d_%d', f, a, o), b.y);
                else
                    arrays = add(arrays, sprintf('xy_%d_%d_%d', f, a, o), [b.x b.y]);
                end
            end
        end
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
fprintf('make_fixtures: case %s written (%d figures)\n', tag, numel(PG2_FIGS));
end

function arrays = add(arrays, aname, A)
arrays(end + 1, :) = {aname, double(A)};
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
