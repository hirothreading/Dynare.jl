% Writes fixtures_<case>.csv for the occbin_graph parity test (see README.md). Run it through
% run_matlab.sh. Uses MATLAB Dynare 7.2 only; no values are typed in here.
%
% Each case is a .mod file with one occbin_graph command. It is run with dynare (without
% nodisplay, so that the figures stay open), and what occbin.graph drew is read back from the
% figure handles: for each figure its name; for each axes (in creation order, i.e. subplot
% order) the subplot grid it sits in (found by comparing its Position with the positions MATLAB's
% own subplot gives for the grids pltorg.m can return), its title, every line (identified by
% colour and style: the zero line '--k', the piecewise path 'b-', the linear path 'r--') with
% its XData and YData, the axis limits, and the legend; then the files written in
% <case>/graphs. rbc_occbin is also run with 'nograph' (dynare's command-line option) and the files it wrote
% are listed (fixtures_nograph.csv): MATLAB's occbin.graph ignores options_.nograph.
%
% Every case solves with error_flag 0: none reaches the failure branch of +occbin/solver.m,
% which is locally patched in the Dynare 7.2 install (PORTING_STATUS.md, "Local patches").
%
% Columns of fixtures_<case>.csv: what,fig,panel,k,text,value
%   figure        fig, text = figure name
%   grid          fig, panel, k = 1, 2, 3: subplot rows, columns, position
%   title         fig, panel, text
%   zero_x/_y, piecewise_x/_y, linear_x/_y   fig, panel, k (point), value
%   xlim, ylim    fig, panel, k = 1, 2
%   legend        fig, panel, k, text
%   file          text = file name in <case>/graphs
%   solver_error_flag   value

% Runs stock Dynare 7.2 (../_common/use_stock_dynare72.m: the .orig-72 copies of the locally patched files of the install,
% PORTING_STATUS.md, "Local patches in the Dynare 7.2 installs"); the status text goes into the header of each fixture.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
cases = {'rbc_occbin', 'rbc_occbin_all', 'rbc_occbin_noconstant', 'nkm_graph_all', ...
         'nkm_graph_noconstant', 'nkm_graph_dup', 'nkm_graph_epsg', 'nkm_graph_unknown'};
outdir = getenv('FIXTURE_DIR');
assert(~isempty(outdir), 'FIXTURE_DIR must be set');

% the grids pltorg.m returns, and the axes positions MATLAB's subplot gives for each
grids = [1 1; 2 1; 3 1; 2 2; 3 2; 3 3];
gridpos = {};
hf = figure('visible', 'off');
for g = 1:size(grids, 1)
    for p = 1:prod(grids(g, :))
        clf(hf);
        ax = subplot(grids(g, 1), grids(g, 2), p);
        gridpos{end+1} = struct('r', grids(g, 1), 'c', grids(g, 2), 'p', p, 'pos', ax.Position); %#ok<SAGROW>
    end
end
close(hf);

for ic = 1:numel(cases)
    model = cases{ic};
    close all force
    clear functions   % occbin.solver keeps the last decision rule in persistent variables
    if isfolder(model)
        rmdir(model, 's');
    end
    dynare(model, 'noclearall');
    assert(oo_.occbin.simul.error_flag(1) == 0, 'the OccBin solver failed');

    fid = fopen(fullfile(outdir, ['fixtures_' model '.csv']), 'w');
    fprintf(fid, '# occbin_graph parity fixtures for %s.mod. Written by make_fixtures.m; do not edit.\n', model);
    fprintf(fid, '# Dynare %s, MATLAB %s, %s, %s. OccBin solver error_flag 0 (the patched failure branch of +occbin/solver.m is not reached).\n', ...
            dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
    fprintf(fid, '# Dynare files: %s\n', stock_status);
    fprintf(fid, 'what,fig,panel,k,text,value\n');
    w = @(what, fig, panel, k, text, v) fprintf(fid, '%s,%d,%d,%d,"%s",%.17g\n', what, fig, panel, k, text, v);
    w('solver_error_flag', 0, 0, 0, '', oo_.occbin.simul.error_flag(1));

    figs = findall(groot, 'Type', 'figure', 'Tag', 'dynare-figure');
    [~, order] = sort([figs.Number]);
    figs = figs(order);
    for f = 1:numel(figs)
        fig = figs(f);
        w('figure', f, 0, 0, fig.Name, NaN);
        axs = flipud(findobj(fig, 'Type', 'axes'));
        for a = 1:numel(axs)
            ax = axs(a);
            found = 0;
            for g = 1:numel(gridpos)
                if max(abs(gridpos{g}.pos - ax.Position)) < 1e-12
                    assert(found == 0, 'two subplot grids match');
                    found = g;
                end
            end
            assert(found > 0, 'axes position not found among subplot grids');
            w('grid', f, a, 1, '', gridpos{found}.r);
            w('grid', f, a, 2, '', gridpos{found}.c);
            w('grid', f, a, 3, '', gridpos{found}.p);
            w('title', f, a, 0, char(string(ax.Title.String)), NaN);
            lines = flipud(findobj(ax, 'Type', 'line'));
            for l = 1:numel(lines)
                ln = lines(l);
                if isequal(ln.Color, [0 0 0]) && strcmp(ln.LineStyle, '--')
                    role = 'zero';
                elseif isequal(ln.Color, [0 0 1]) && strcmp(ln.LineStyle, '-')
                    role = 'piecewise';
                elseif isequal(ln.Color, [1 0 0]) && strcmp(ln.LineStyle, '--')
                    role = 'linear';
                else
                    error('unknown line style');
                end
                for k = 1:numel(ln.XData)
                    w([role '_x'], f, a, k, '', ln.XData(k));
                    w([role '_y'], f, a, k, '', ln.YData(k));
                end
            end
            w('xlim', f, a, 1, '', ax.XLim(1));
            w('xlim', f, a, 2, '', ax.XLim(2));
            w('ylim', f, a, 1, '', ax.YLim(1));
            w('ylim', f, a, 2, '', ax.YLim(2));
            lg = ax.Legend;
            if ~isempty(lg)
                for k = 1:numel(lg.String)
                    w('legend', f, a, k, lg.String{k}, NaN);
                end
            end
        end
    end
    d = dir(fullfile(model, 'graphs', '*'));
    d = d(~[d.isdir]);
    for k = 1:numel(d)
        w('file', 0, 0, k, d(k).name, NaN);
    end
    fclose(fid);
end

% nograph: the figures are still drawn and the files written
close all force
clear functions
rmdir('rbc_occbin', 's');
dynare('rbc_occbin', 'noclearall', 'nograph');
assert(oo_.occbin.simul.error_flag(1) == 0, 'the OccBin solver failed');
fid = fopen(fullfile(outdir, 'fixtures_nograph.csv'), 'w');
fprintf(fid, '# rbc_occbin.mod run with nograph. Written by make_fixtures.m; do not edit.\n');
fprintf(fid, '# Dynare %s, MATLAB %s, %s, %s. OccBin solver error_flag 0 (the patched failure branch of +occbin/solver.m is not reached).\n', ...
        dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
fprintf(fid, '# Dynare files: %s\n', stock_status);
fprintf(fid, 'what,k,text,value\n');
fprintf(fid, 'nograph,0,,%d\n', options_.nograph);
fprintf(fid, 'nodisplay,0,,%d\n', options_.nodisplay);
fprintf(fid, 'open_figures,0,,%d\n', numel(findall(groot, 'Type', 'figure', 'Tag', 'dynare-figure')));
d = dir(fullfile('rbc_occbin', 'graphs', '*'));
d = d(~[d.isdir]);
for k = 1:numel(d)
    fprintf(fid, 'file,%d,"%s",NaN\n', k, d(k).name);
end
fclose(fid);
disp('make_fixtures: done');
