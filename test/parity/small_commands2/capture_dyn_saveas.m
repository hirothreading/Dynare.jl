function dyn_saveas(h, fname, nodisplay, graph_format)
% A copy of the save part of matlab/dyn_saveas.m (Dynare 7.2, Dynare Team, GPL-3+) that first writes down what
% the figures of rplot hold, for make_fixtures.m (which puts it in the run folder, before the install's file).
global RPLOT_FID RPLOT_INFO RPLOT_RUN RPLOT_CALL
if strcmp(get(h, 'Name'), 'Simulated Trajectory')
    RPLOT_CALL = RPLOT_CALL + 1;
    [~, base] = fileparts(fname);
    key = sprintf('%s,%d', RPLOT_RUN, RPLOT_CALL);
    fprintf(RPLOT_INFO, '%s,file,%s\n', key, base);
    fprintf(RPLOT_INFO, '%s,formats,%s\n', key, strjoin(cellstr(graph_format), ' '));
    fprintf(RPLOT_INFO, '%s,nodisplay,%d\n', key, nodisplay);
    ax = flipud(findobj(h, 'Type', 'axes'));          % in the order of creation (the subplots 1, 2, ...)
    for j = 1:numel(ax)
        fprintf(RPLOT_INFO, '%s,title%d,%s\n', key, j, char(string(get(get(ax(j), 'Title'), 'String'))));
        ln = flipud(findobj(ax(j), 'Type', 'line'));
        fprintf(RPLOT_INFO, '%s,lines%d,%d\n', key, j, numel(ln));
        fx('row', RPLOT_FID, sprintf('%s,%d,0,xlim', key, j), get(ax(j), 'XLim'));
        for l = 1:numel(ln)
            fx('row', RPLOT_FID, sprintf('%s,%d,%d,x', key, j, l), get(ln(l), 'XData'));
            fx('row', RPLOT_FID, sprintf('%s,%d,%d,y', key, j, l), get(ln(l), 'YData'));
            fx('row', RPLOT_FID, sprintf('%s,%d,%d,color', key, j, l), get(ln(l), 'Color'));
            fprintf(RPLOT_INFO, '%s,style%d_%d,%s\n', key, j, l, get(ln(l), 'LineStyle'));
        end
    end
    lg = findobj(h, 'Type', 'legend');
    if ~isempty(lg), fprintf(RPLOT_INFO, '%s,legend,%s\n', key, strjoin(lg(1).String, ' ')); end
end
if any(strcmp('eps', cellstr(graph_format))), print(h, '-depsc2', [fname, '.eps']); end
if any(strcmp('pdf', cellstr(graph_format))), print(h, '-dpdf', [fname, '.pdf']); end
if nodisplay, close(h); end
end
