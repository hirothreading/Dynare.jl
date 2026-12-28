function varargout = ident_record(what, varargin)
% Records what the copies of Dynare's files made by recorded_identification.m pass on (make_fixtures.m). Hand-written; no expected value is typed in.
%   x = ident_record('normals', m, n)   randn(m, n) rounded to six decimals (a short file; MATLAB goes on with the rounded numbers), recorded
%   ident_record('record_normals', on)  only while the moments are simulated; otherwise 'normals' gives randn(m, n) and records nothing
%   x = ident_record('prior', x)        a draw from the prior
%   ident_record('data', x)             the sample that the likelihood of the information matrix gets (periods x observed variables)
%   ident_record('fallback', ME)        why there is no asymptotic information matrix
%   ident_record('eigenvalues', e, tol)  those of the correlations of the simulated moments, around the tolerance
%   ident_record('sample', S, M)        IDE_SPECTRUM and IDE_MINIMAL, which run.m doesn't save
%   ident_record('mcf', name, p, d, i)  the p-values, the statistics and the selected parameters of gsa.monte_carlo_filtering_analysis
%   ident_record('figure', h, file)     the data of a figure
global IDENT_OUT %#ok<GVMIS>
switch what
    case 'record_normals'
        IDENT_OUT.record_normals = varargin{1};
    case 'normals'
        if ~IDENT_OUT.record_normals, varargout{1} = randn(varargin{:}); return, end
        x = round(1e6*randn(varargin{1}, varargin{2}));
        IDENT_OUT.inputs(end+1, :) = {'normals', x};
        varargout{1} = x/1e6;
    case 'prior'
        IDENT_OUT.inputs(end+1, :) = {'prior', varargin{1}(:)};
        % run.m draws until the model has a solution, without a limit
        if size(IDENT_OUT.inputs, 1) > 500, error('ident_record: stopped after 500 draws from the prior, of which %d have a NaN', sum(cellfun(@(x) any(isnan(x)), IDENT_OUT.inputs(:, 2)))); end
        varargout{1} = varargin{1};
    case 'data'
        IDENT_OUT.inputs(end+1, :) = {'data', varargin{1}};
    case 'fallback'
        IDENT_OUT.fallback{end+1} = sprintf('[%s:%d] %s', varargin{1}.stack(1).name, varargin{1}.stack(1).line, strtrim(regexprep(varargin{1}.message, '\s+', ' ')));
    case 'eigenvalues'
        e = sort(real(varargin{1}), 'descend'); n = sum(e > varargin{2}); e(end+1) = 0;
        IDENT_OUT.margins(end+1, :) = {'hess', 'rank_of_simulated_moments', [n varargin{2} e(1) e(n) e(n+1)]};
    case 'sample'
        IDENT_OUT.sample = varargin;
    case 'mcf'
        IDENT_OUT.mcf(end+1, :) = varargin;
    case 'figure'
        IDENT_OUT.figures{end+1} = read_figure(varargin{:});
end
end

function F = read_figure(h, file)
% the axes of the figure in the order in which they were made: title, legend, the names written with text() and the data of the objects
[~, F.file] = fileparts(file);
F.name = get(h, 'Name');
F.rows = {};
ax = flipud(findobj(h, 'Type', 'axes'));
F.axes = numel(ax);
if contains(F.file, 'HighestCondNumber'), return, end     % the p x p scatter plots of gsa.scatter_mcf: their data are the draws themselves
for a = 1:numel(ax)
    F.rows(end+1, :) = {a, 'title', get(get(ax(a), 'Title'), 'String')};
    if ~isempty(get(ax(a), 'Legend')), F.rows(end+1, :) = {a, 'legend', strjoin(get(get(ax(a), 'Legend'), 'String'), '|')}; end
    ch = flipud(allchild(ax(a)));
    names = {};
    for c = 1:numel(ch)
        switch get(ch(c), 'Type')
            case 'text'
                if ~isempty(get(ch(c), 'String')) && ~ismember(ch(c), [get(ax(a), 'Title'), get(ax(a), 'XLabel'), get(ax(a), 'YLabel'), get(ax(a), 'ZLabel')])
                    names{end+1} = get(ch(c), 'String'); %#ok<AGROW>
                end
            case 'bar', F.rows(end+1, :) = {a, 'bar', get(ch(c), 'YData')};
            case 'line', F.rows(end+1, :) = {a, 'line', [get(ch(c), 'XData'); get(ch(c), 'YData')]};
            case 'image', F.rows(end+1, :) = {a, 'image', get(ch(c), 'CData')};
            case 'histogram', F.rows(end+1, :) = {a, 'histogram', reshape(get(ch(c), 'Data'), 1, [])};
        end
    end
    if ~isempty(names), F.rows(end+1, :) = {a, 'names', strjoin(names, '|')}; end
end
end
