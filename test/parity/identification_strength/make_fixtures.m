% MATLAB Dynare 7.2 reference fixtures for the identification strength, the Monte Carlo sample and the figures of the command identification at order 1
% (README.md). Run through run_matlab.sh, in a temporary folder. For every model of cases.txt a .mod file is written with the identification commands of its
% cases, one after the other, and run by dynare() twice: with the stock files of Dynare 7.2 and with the corrections of recorded_identification.m (both record
% what Dynare doesn't save). What is compared comes from the second run; where the first one gives something else, or fails, stock.csv says so. No expected value is typed in.
%
% Output (OUT_DIR), all but reports.txt ragged rows without header:
%   inputs.csv    case,<kind>,k,rows,columns,v,v,...  what MATLAB drew, in its order: 'data' the simulated samples, 'prior' the draws from the prior, 'normals' the
%                 normal numbers (shocks x periods) of the simulated moments, times 1e6
%   fixtures.csv  case,<part>,<field>,rows,columns,i,v,i,v,...  the elements that are not zero, column by column. <part>: hess, moments, reducedform, dynamic, spectrum,
%                 minimal at the point; mc_* the sample; max_*, min_* the draws with the largest and the smallest condition number, def<j>_* the j-th rank deficient one
%   figures.csv   case,file,axes,<kind>,... the data of the figures
%   margins.csv   case,part,... the decisions that rounding could change: see below
%   stock.csv     case,part,field where the stock files give another result; case,ERROR,message where they fail; case,FALLBACK,message: why analysis.m
%                 simulates the moments (second run)
%   reports.txt   what each command prints, after a line '##### <case>' ('##### <case>:stock' if the stock files print something else)
stock = use_stock_dynare72();
global IDENT_OUT %#ok<GVMIS>
outdir = getenv('OUT_DIR');
only = strsplit(getenv('ONLY'), ',');
lines = strsplit(strtrim(fileread('cases.txt')), newline);
C = cell(0, 4);
for k = 1:numel(lines)
    if startsWith(lines{k}, '#'), continue, end
    C(end+1, :) = strtrim(strsplit(lines{k}, '|', 'CollapseDelimiters', false)); %#ok<SAGROW>
end
runs = unique(strcat(C(:, 2), '|', C(:, 3)), 'stable');
set(0, 'DefaultFigureVisible', 'off');
R = struct();
for pass = 1:2
recorded_identification(pass == 2);
for r = 1:numel(runs)
    in = find(strcmp(strcat(C(:, 2), '|', C(:, 3)), runs{r}))';
    if ~isempty(only{1}), in = in(ismember(C(in, 1), only)); end
    if isempty(in), continue, end
    % a case that fails ends its .mod file: the ones after it run in a new one
    while ~isempty(in)
        text = '';
        for d = strsplit(C{in(1), 3})
            if ~isempty(d{1}), text = [text '@#define ' strrep(d{1}, '=', ' = ') newline]; end %#ok<AGROW>
        end
        text = [text fileread([C{in(1), 2} '.mod']) newline]; %#ok<AGROW>
        for i = in
            options = C{i, 4};
            if ~isempty(options), options = ['(' options ')']; end %#ok<AGROW>
            text = [text 'verbatim;' newline 'options_ident = struct(); options_.nograph = 0; options_.nodisplay = 1; options_.graph_format = {''none''}; ident_store(''start'', ''' C{i, 1} ...
                    ''', M_); fprintf(''\n##### ' C{i, 1} '\n'');' newline 'end;' newline 'identification' options ';' newline ...
                    'verbatim;' newline 'fprintf(''\n#####\n''); ident_store(''end'', ''' C{i, 1} ''', M_);' newline 'end;' newline]; %#ok<AGROW>
        end
        name = ['run_' C{in(1), 1}];
        fid = fopen([name '.mod'], 'w'); fwrite(fid, text); fclose(fid);
        fx('clear');
        clear lyapunov_symm dyn_first_order_solver
        close all
        fprintf('\n===== pass %d: %s (%s)\n', pass, runs{r}, strjoin(C(in, 1), ' '));
        ME = [];
        t0 = tic;
        IDENT_OUT = struct('done', {{}});
        out = evalc('try, dynare(name, ''noclearall'', ''nolog'', ''params_derivs_order=1''); catch ME, end');
        fprintf('%.1f s\n', toc(t0));
        % the progress messages of wait_bar
        out = regexprep(out, '[\x08]+', '');
        out = regexprep(out, 'Brute force collinearity for \d+ parameters\. +\d+% done', '');
        out = regexprep(out, '(MC identification checks|Monte Carlo identification checks|Simulated moment uncertainty)[^\n]*?\d+% done', '');
        parts = regexp(out, '##### (\w+)\n(.*?)\n#####\n', 'tokens');
        for p = 1:numel(parts), IDENT_OUT.results.(parts{p}{1}).report = parts{p}{2}; end
        done = ismember(C(in, 1), IDENT_OUT.done);
        for i = in(done), R(pass).(C{i, 1}) = IDENT_OUT.results.(C{i, 1}); end
        in = in(~done);
        if ~isempty(ME)
            fprintf('##### %s failed: %s\n', runs{r}, getReport(ME, 'extended', 'hyperlinks', 'off'));
            fprintf('%s\n', out(max(1, end-1500):end));
            if isempty(in), break, end
            where = '';
            if ~isempty(ME.stack), where = sprintf('[%s:%d] ', ME.stack(1).name, ME.stack(1).line); end
            R(pass).(C{in(1), 1}) = struct('error', [where strtrim(regexprep(ME.message, '\s+', ' '))]);
            in = in(2:end);
        elseif ~isempty(in)
            error('make_fixtures: %s did not run', C{in(1), 1});
        end
    end
end
end
f = struct();
heads = {'inputs', 'What MATLAB drew: case,kind,k,rows,columns,v,v,...'; 'fixtures', 'Results of identification: case,part,field,rows,columns,i,v,...';
         'figures', 'The data of the figures: case,file,axes,kind,...'; 'margins', 'Decisions that rounding could change: case,part,what,values (make_fixtures.m)';
         'stock', 'Where the stock files give another result: case,part,field or case,ERROR,message'};
for k = 1:size(heads, 1)
    f.(heads{k, 1}) = fopen(fullfile(outdir, [heads{k, 1} '.csv']), 'w');
    fx('header', f.(heads{k, 1}), heads{k, 2}, 'make_fixtures.m', [stock ', with the changes of recorded_identification.m']);
end
fr = fopen(fullfile(outdir, 'reports.txt'), 'w');
fx('header', fr, 'What the identification commands print.', 'make_fixtures.m', [stock ', with the changes of recorded_identification.m']);
for i = 1:size(C, 1)
    name = C{i, 1};
    if ~isfield(R, name) || numel(R) < 2 || isempty(R(2).(name)), continue, end
    a = R(1).(name);
    b = R(2).(name);
    assert(~isfield(b, 'error'), 'make_fixtures: %s fails with the corrections', name);
    for k = 1:size(b.inputs, 1)
        x = b.inputs{k, 2};
        fmt = ',%.17g';
        if strcmp(b.inputs{k, 1}, 'normals'), fmt = ',%d'; end
        fprintf(f.inputs, '%s,%s,%d,%d,%d%s\n', name, b.inputs{k, 1}, k, size(x, 1), size(x, 2), sprintf(fmt, x));
    end
    for k = 1:size(b.values, 1), put(f.fixtures, name, b.values{k, :}); end
    for k = 1:numel(b.figures)
        g = b.figures{k};
        fprintf(f.figures, '%s,%s,0,figure,%d,%s\n', name, g.file, g.axes, g.name);
        for q = 1:size(g.rows, 1)
            v = full(g.rows{q, 3});
            if ischar(v), v = ['=' v]; else, v = [sprintf('%d,%d', size(v, 1), size(v, 2)) sprintf(',%.12g', v)]; end
            fprintf(f.figures, '%s,%s,%d,%s,%s\n', name, g.file, g.rows{q, 1}, g.rows{q, 2}, v);
        end
    end
    for k = 1:size(b.margins, 1), fprintf(f.margins, '%s,%s,%s%s\n', name, b.margins{k, 1:2}, sprintf(',%.4g', b.margins{k, 3})); end
    fprintf(fr, '##### %s\n%s\n', name, b.report);
    for k = 1:numel(b.fallback), fprintf(f.stock, '%s,FALLBACK,%s\n', name, b.fallback{k}); end
    if isfield(a, 'error'), fprintf(f.stock, '%s,ERROR,%s\n', name, a.error); continue, end
    if ~isequal(a.report, b.report), fprintf(fr, '##### %s:stock\n%s\n', name, a.report); fprintf(f.stock, '%s,report,\n', name); end
    keys = @(x) strcat(x.values(:, 1), ',', x.values(:, 2));
    [ka, kb] = deal(keys(a), keys(b));
    for k = setxor(ka, kb)', fprintf(f.stock, '%s,%s\n', name, k{1}); end
    for k = intersect(ka, kb)'
        [x, y] = deal(a.values{strcmp(ka, k{1}), 3}, b.values{strcmp(kb, k{1}), 3});
        if ~isequaln(x, y), fprintf(f.stock, '%s,%s\n', name, k{1}); if endsWith(k{1}, {',rank', ',ino'}), put(f.fixtures, name, ['stock_' a.values{strcmp(ka, k{1}), 1}], a.values{strcmp(ka, k{1}), 2}, x); end, end
    end
end
structfun(@fclose, f); fclose(fr);
fprintf('make_fixtures: done\n');

function put(fid, name, c, field, v)
v = full(v);
if ~isreal(v), v = [real(v) imag(v)]; field = [field '_complex']; end
v = double(v);
i = find(v(:));
elements = '';
if ~isempty(i), elements = sprintf(',%d,%.16g', [i(:)'; reshape(v(i), 1, [])]); end
fprintf(fid, '%s,%s,%s,%d,%d%s\n', name, c, field, size(v, 1), size(v, 2), elements);
end
