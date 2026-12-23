function r = osp_record_figure(h, fname, nodisplay, graph_format)
% Records what figure h holds when Dynare's dyn_saveas.m saves it (the copy of dyn_saveas.m that
% make_fixtures.m writes calls this first; see README.md). Hand-written for the parity tests of
% test/parity/occbin_smoother_plots and test/parity/shock_decomposition_graphs (from
% ../posterior_graphs2/pg2_record_figure.m, with the figure's annotations); no expected value is typed in here.
%
% r: the file name (without extension) and folder, the figure's name, its Visible property, the formats,
% nodisplay, the annotations (text boxes: string, colour, position), and for each axes in creation order
% (subplot order): the subplot grid (rows, columns, position: the axes' Position compared with the
% positions MATLAB's subplot gives, OSP_GRIDPOS), the title, the axis limits and whether they are
% automatic, and each child in creation order: for a line its type, line style, marker, colour, line width,
% XData, YData; for another object (the bars of the decompositions' charts) its type only.
global OSP_GRIDPOS
[folder, base] = fileparts(fname);
[~, folder] = fileparts(folder);
r = struct('folder', folder, 'file', base, 'name', h.Name, 'visible', char(string(h.Visible)), ...
           'formats', {cellstr(graph_format)}, 'nodisplay', nodisplay, 'axes', {{}}, 'annot', {{}});
tb = findall(h, 'Type', 'textboxshape');
tb = flipud(tb(:));
for k = 1:numel(tb)
    r.annot{end+1} = struct('string', char(string(tb(k).String)), 'color', double(tb(k).Color), ...
                            'pos', double(tb(k).Position));
end
axs = flipud(findobj(h, 'Type', 'axes'));
for a = 1:numel(axs)
    ax = axs(a);
    grid = [NaN NaN NaN];
    for g = 1:numel(OSP_GRIDPOS)
        if max(abs(OSP_GRIDPOS{g}.pos - ax.Position)) < 1e-12
            assert(isnan(grid(1)), 'two subplot grids match');
            grid = [OSP_GRIDPOS{g}.r OSP_GRIDPOS{g}.c OSP_GRIDPOS{g}.p];
        end
    end
    s = struct('grid', grid, 'title', char(string(ax.Title.String)), 'xlim', ax.XLim, 'ylim', ax.YLim, ...
               'xauto', strcmp(ax.XLimMode, 'auto'), 'yauto', strcmp(ax.YLimMode, 'auto'), ...
               'xlabel', char(string(ax.XLabel.String)), 'ylabel', char(string(ax.YLabel.String)), 'objs', {{}});
    ch = flipud(ax.Children);
    for o = 1:numel(ch)
        c = ch(o);
        if strcmp(c.Type, 'line')
            s.objs{end+1} = struct('type', c.Type, 'style', c.LineStyle, 'marker', c.Marker, 'color', double(c.Color), ...
                                   'width', c.LineWidth, 'x', double(c.XData(:)), 'y', double(c.YData(:)));
        else
            % other objects (the bars of the decompositions' own charts): their type only
            s.objs{end+1} = struct('type', c.Type, 'style', '', 'marker', '', 'color', [NaN NaN NaN], ...
                                   'width', NaN, 'x', zeros(0, 1), 'y', zeros(0, 1));
        end
    end
    r.axes{end+1} = s;
end
end
