function osp_run_cases(cases, outdir, what, data_pattern)
% Runs the cases of the parity tests test/parity/occbin_smoother_plots and
% test/parity/shock_decomposition_graphs (their make_fixtures.m call this; see their README.md) with
% MATLAB Dynare 7.2 and writes, per case, what each figure saved by dyn_saveas.m holds and the files
% written. Hand-written; no expected value is typed in here.
%
% cases: {case, model, extra} rows: model.mod is run (dynare(model, 'noclearall')) after its graph,
%   latex and Output folders are emptied and every figure closed; extra = true adds, before the
%   estimation statement, MATLAB's switch-off of its parallel sampler (as ../posterior_graphs2).
% data_pattern: the figures whose file name matches it have their data written (the others only
%   their structure).
%
% Before the runs, use_stock_dynare72() (../_common/use_stock_dynare72.m) makes MATLAB run the stock
% files of Dynare 7.2 (the parity reference); its text is in each fixture header.
%
% Output (outdir), per case: <case>.csv (two '#' lines, then rows
%   'status,<text of use_stock_dynare72>'
%   'error,<message>' if dynare stopped with an error
%   'fig,<f>,<folder>,<file>,<figure name>,<Visible>'
%   'formats,<f>,<format>...', 'nodisplay,<f>,<0|1>'
%   'annot,<f>,<k>,<string>,<r>,<g>,<b>,<x>,<y>,<w>,<h>'
%   'axes,<f>,<a>,<rows>,<columns>,<position>,<title>'
%   'labels,<f>,<a>,<xlabel>,<ylabel>'
%   'lim,<f>,<a>,<xlim1>,<xlim2>,<ylim1>,<ylim2>,<xauto>,<yauto>'
%   'obj,<f>,<a>,<o>,<type>,<line style>,<marker>,<r>,<g>,<b>,<line width>,<points>,<XData is 1:points>'
%       (data of the figures matching data_pattern: array 'xy_<f>_<a>_<o>', YData, or [XData YData]
%       when XData is not 1:points)
%   'openfigs,<number of figures open after the run>' and 'openfig,<k>,<name>' for each
%   'flag,<name>,<value>' (oo_.occbin.smoother.error_flag, warning_flag when they exist; options)
%   'array,<name>,<offset>,<rows>,<columns>': index of the arrays in <case>.f64 (float64, little
%       endian, column-major, offsets in numbers of float64)),
% and files.csv (case,folder,file: the files in <model>/graphs, <model>/latex, <model>/Output and the
% debug file Occbin_smoother_debug_regime_history.mat of the current folder after each run).
global OSP_REC OSP_FIGS OSP_GRIDPOS %#ok<NUSED>
status = use_stock_dynare72();
dynare_root = fileparts(which('dynare'));
make_copy(fullfile(dynare_root, 'dyn_saveas.m'), ...
          {sprintf('if any(strcmp(''eps'',cellstr(graph_format)))\n    if isoctave'), ...
           sprintf(['global OSP_REC OSP_FIGS\n' ...
                    'if isequal(OSP_REC, true), OSP_FIGS{end+1} = osp_record_figure(h, fname, nodisplay, graph_format); end\n' ...
                    'if any(strcmp(''eps'',cellstr(graph_format)))\n    if isoctave'])});
clear functions
rehash
assert(startsWith(which('dyn_saveas'), pwd), 'the copy of dyn_saveas is not used');

grids = [1 1; 2 1; 3 1; 2 2; 3 2; 3 3; 3 4];
OSP_GRIDPOS = {};
hf = figure('visible', 'off');
for g = 1:size(grids, 1)
    for p = 1:prod(grids(g, :))
        clf(hf);
        ax = subplot(grids(g, 1), grids(g, 2), p);
        OSP_GRIDPOS{end+1} = struct('r', grids(g, 1), 'c', grids(g, 2), 'p', p, 'pos', ax.Position); %#ok<AGROW>
    end
end
close(hf);

ffid = fopen(fullfile(outdir, 'files.csv'), 'w');
fx('header', ffid, sprintf('Files written by MATLAB Dynare 7.2 in each run (%s, README.md); %s', what, status), 'osp_run_cases.m');
fprintf(ffid, 'case,folder,file\n');
for c = 1:size(cases, 1)
    run_case(cases{c, 1}, cases{c, 2}, cases{c, 3}, outdir, ffid, what, status, data_pattern);
end
fclose(ffid);
end

function run_case(tag, model, extra, outdir, ffid, what, status, data_pattern)
global M_ oo_ options_ OSP_REC OSP_FIGS %#ok<NUSED>
original = fileread([model '.mod']);
if extra
    lines = splitlines(original);
    k = find(startsWith(strtrim(lines), 'estimation('));
    assert(numel(k) == 1, 'one estimation statement expected');
    lines{k} = sprintf('verbatim;\noptions_.parallel_info.use_pct.estimation.sampler = false;\nend;\n%s', lines{k});
    fid = fopen([model '.mod'], 'w'); fprintf(fid, '%s\n', strjoin(lines, newline)); fclose(fid);
end
for d = {'graphs', 'latex', 'Output'}
    if isfolder(fullfile(model, d{1})), delete(fullfile(model, d{1}, '*')); end
end
if isfile('Occbin_smoother_debug_regime_history.mat'), delete('Occbin_smoother_debug_regime_history.mat'); end
close all force
fx('clear');
OSP_FIGS = {};
OSP_REC = true;
err = '';
t0 = tic;
try
    dynare(model, 'noclearall');
catch ME
    err = strrep(strrep(ME.message, newline, ' '), ',', ';');
end
elapsed = toc(t0);
global M_ oo_ options_ %#ok<REDEFGL> (cleared by fx('clear'): declared again, empty if dynare stopped early)
OSP_REC = false;
if extra
    fid = fopen([model '.mod'], 'w'); fwrite(fid, original); fclose(fid);
end
for d = {'graphs', 'latex', 'Output'}
    for f = dir(fullfile(model, d{1}))'
        if ~f.isdir
            fprintf(ffid, '%s,%s,%s\n', tag, d{1}, f.name);
        end
    end
end
if isfile('Occbin_smoother_debug_regime_history.mat')
    fprintf(ffid, '%s,.,Occbin_smoother_debug_regime_history.mat\n', tag);
end

fid = fopen(fullfile(outdir, [tag '.csv']), 'w');
fx('header', fid, sprintf('Figures saved by MATLAB Dynare 7.2, case %s (%s, README.md); MATLAB run %.1f s. Arrays in %s.f64.', ...
                          tag, what, elapsed, tag), 'osp_run_cases.m');
fprintf(fid, 'status,%s\n', status);
if ~isempty(err), fprintf(fid, 'error,%s\n', err); end
arrays = cell(0, 2);
if ~isempty(options_)
    fx('row', fid, 'flag,nograph', options_.nograph);
    fx('row', fid, 'flag,nodisplay', options_.nodisplay);
    fprintf(fid, 'flag,graph_format,%s\n', strjoin(cellstr(options_.graph_format), ' '));
    if isfield(options_, 'occbin') && isfield(options_.occbin, 'smoother')
        for fn = {'plot', 'status'}
            if isfield(options_.occbin.smoother, fn{1}), fx('row', fid, ['flag,occbin.smoother.' fn{1}], options_.occbin.smoother.(fn{1})); end
        end
    end
end
if ~isempty(oo_) && isfield(oo_, 'occbin') && isfield(oo_.occbin, 'smoother')
    for fn = {'error_flag', 'warning_flag'}
        if isfield(oo_.occbin.smoother, fn{1}), fx('row', fid, ['flag,' fn{1}], oo_.occbin.smoother.(fn{1})); end
    end
    if isfield(oo_.occbin.smoother, 'regime_history_iter')
        fx('row', fid, 'flag,iterations', size(oo_.occbin.smoother.regime_history_iter, 1));
    end
    if isfield(oo_.occbin.smoother, 'etahat'), arrays = add(arrays, 'occbin_etahat', oo_.occbin.smoother.etahat); end
end
if ~isempty(oo_) && isfield(oo_, 'occbin') && isfield(oo_.occbin, 'linear_smoother') && isfield(oo_.occbin.linear_smoother, 'etahat')
    arrays = add(arrays, 'linear_etahat', oo_.occbin.linear_smoother.etahat);
end
figs = findall(0, 'Type', 'figure');
fprintf(fid, 'openfigs,%d\n', numel(figs));
names = sort(arrayfun(@(h) char(string(h.Name)), figs, 'UniformOutput', false));
for k = 1:numel(names)
    fprintf(fid, 'openfig,%d,%s\n', k, names{k});
end
for f = 1:numel(OSP_FIGS)
    r = OSP_FIGS{f};
    fprintf(fid, 'fig,%d,%s,%s,%s,%s\n', f, r.folder, r.file, r.name, r.visible);
    fprintf(fid, 'formats,%d,%s\n', f, strjoin(r.formats, ','));
    fprintf(fid, 'nodisplay,%d,%d\n', f, r.nodisplay);
    for k = 1:numel(r.annot)
        b = r.annot{k};
        fprintf(fid, 'annot,%d,%d,%s,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n', f, k, b.string, b.color, b.pos);
    end
    for a = 1:numel(r.axes)
        s = r.axes{a};
        fprintf(fid, 'axes,%d,%d,%d,%d,%d,%s\n', f, a, s.grid(1), s.grid(2), s.grid(3), s.title);
        fprintf(fid, 'labels,%d,%d,%s,%s\n', f, a, s.xlabel, s.ylabel);
        fprintf(fid, 'lim,%d,%d,%.17g,%.17g,%.17g,%.17g,%d,%d\n', f, a, s.xlim(1), s.xlim(2), s.ylim(1), s.ylim(2), s.xauto, s.yauto);
        for o = 1:numel(s.objs)
            b = s.objs{o};
            seq = isequal(b.x(:)', 1:numel(b.x));
            fprintf(fid, 'obj,%d,%d,%d,%s,%s,%s,%.17g,%.17g,%.17g,%.17g,%d,%d\n', f, a, o, b.type, b.style, b.marker, ...
                    b.color(1), b.color(2), b.color(3), b.width, numel(b.x), seq);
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
fprintf('osp_run_cases: case %s written (%d figures saved, %d open, %.1f s)%s\n', tag, numel(OSP_FIGS), numel(figs), elapsed, ...
        ifelse(isempty(err), '', [' ERROR: ' err]));
end

function s = ifelse(c, a, b)
if c, s = a; else, s = b; end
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
