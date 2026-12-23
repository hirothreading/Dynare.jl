function r = pg2_record_figure(h, fname, nodisplay, graph_format)
% Records what figure h holds when Dynare's dyn_saveas.m saves it (the copy of dyn_saveas.m that
% make_fixtures.m writes calls this first; see README.md). Hand-written for the parity test of
% test/parity/posterior_graphs2; no expected value is typed in here.
%
% r: the file name (without extension) and folder, the figure's name, the formats, nodisplay, and for
% each axes in creation order (subplot order): the subplot grid (rows, columns, position: the axes'
% Position compared with the positions MATLAB's subplot gives, PG2_GRIDPOS), the title, the axis
% limits and whether they are automatic, and each child (line or area, in creation order): type, line
% style, colour (Color of a line, FaceColor of an area), line width, BaseValue of an area, XData,
% YData.
global PG2_GRIDPOS
[folder, base] = fileparts(fname);
[~, folder] = fileparts(folder);
r = struct('folder', folder, 'file', base, 'name', h.Name, 'formats', {cellstr(graph_format)}, ...
           'nodisplay', nodisplay, 'axes', {{}});
axs = flipud(findobj(h, 'Type', 'axes'));
for a = 1:numel(axs)
    ax = axs(a);
    grid = [NaN NaN NaN];
    for g = 1:numel(PG2_GRIDPOS)
        if max(abs(PG2_GRIDPOS{g}.pos - ax.Position)) < 1e-12
            assert(isnan(grid(1)), 'two subplot grids match');
            grid = [PG2_GRIDPOS{g}.r PG2_GRIDPOS{g}.c PG2_GRIDPOS{g}.p];
        end
    end
    s = struct('grid', grid, 'title', char(string(ax.Title.String)), 'xlim', ax.XLim, 'ylim', ax.YLim, ...
               'xauto', strcmp(ax.XLimMode, 'auto'), 'yauto', strcmp(ax.YLimMode, 'auto'), 'objs', {{}});
    ch = flipud(ax.Children);
    for o = 1:numel(ch)
        c = ch(o);
        switch c.Type
            case 'line'
                col = c.Color; base = NaN; style = c.LineStyle;
            case 'area'
                col = c.FaceColor; base = c.BaseValue; style = c.LineStyle;
            otherwise
                error('pg2_record_figure: unexpected object %s', c.Type);
        end
        s.objs{end+1} = struct('type', c.Type, 'style', style, 'color', double(col), 'width', c.LineWidth, ...
                               'base', base, 'x', double(c.XData(:)), 'y', double(c.YData(:)));
    end
    r.axes{end+1} = s;
end
end
