% MATLAB Dynare 7.2 reference fixtures for the command identification at order 1 (README.md). Run through run_matlab.sh, in a temporary
% folder, on the stock Dynare 7.2 files. For every model of cases.txt a .mod file is written with the identification commands of its cases, one
% after the other, and run by dynare(). After each command ident_store.m reads <model>/identification/<model>_identif.mat, which run.m saves, and
% writes what is compared. No expected value is typed in.
%
% Output (OUT_DIR):
%   fixtures.csv  ragged rows without header: case,<criterion>,<field>,rows,columns,i,v,i,v,...  the elements of the array that are not zero, i the linear
%                 index (column by column), v in %.15g; for a cell array (pars, problpars) one row per cell: case,<criterion>,<field>:<row>:<column>,...
%                 <criterion> minimal_fixed: the minimal system with the fixed derivatives, for the cases where it is smaller than the solution, with the
%                 singular values of its Jacobian (singular_values) and of the columns of the parameters (singular_values_par) instead of the Jacobian, whose
%                 basis is arbitrary; the stock result is then only kept by its rank and sets
%   margins.csv   case,criterion,rank,tolerance,s_1,s_rank,s_rank+1: the singular values of the matrix whose rank is computed, on both sides of the
%                 rank, and the tolerance: how far the rank is from a decision by rounding
%   reports.txt   what each command prints, after a line '##### <case>' ('##### <case>:fixed' with the fixed derivatives of the minimal system)
stock = use_stock_dynare72();
global IDENT_OUT %#ok<GVMIS>
outdir = getenv('OUT_DIR');
only = strsplit(getenv('ONLY'), ',');
lines = strsplit(strtrim(fileread('cases.txt')), newline);
IDENT_OUT.values = fopen(fullfile(outdir, 'fixtures.csv'), 'w');
IDENT_OUT.margins = fopen(fullfile(outdir, 'margins.csv'), 'w');
fr = fopen(fullfile(outdir, 'reports.txt'), 'w');
fx('header', IDENT_OUT.values, 'Results of identification, ragged rows without header (make_fixtures.m): case,criterion,field,rows,columns,i,v,...', 'make_fixtures.m', stock);
fx('header', IDENT_OUT.margins, 'Singular values around the ranks: case,criterion,rank,tolerance,first,at the rank,after the rank', 'make_fixtures.m', stock);
fx('header', fr, 'What the identification commands print.', 'make_fixtures.m', stock);
C = cell(0, 4);
for k = 1:numel(lines)
    if startsWith(lines{k}, '#'), continue, end
    C(end+1, :) = strtrim(strsplit(lines{k}, '|', 'CollapseDelimiters', false)); %#ok<SAGROW>
end
runs = unique(strcat(C(:, 2), '|', C(:, 3)), 'stable');
IDENT_OUT.reduced = {};
for pass = 1:2
% the second time, the cases whose minimal system has fewer states than the solution, with a copy of get_minimal_state_representation.m whose
% derivatives are those of the states that are kept (fixed_minimal.m)
if pass == 2, fixed_minimal(); end
IDENT_OUT.pass = pass;
for r = 1:numel(runs)
    in = find(strcmp(strcat(C(:, 2), '|', C(:, 3)), runs{r}))';
    if ~isempty(only{1}), in = in(ismember(C(in, 1), only)); end
    if pass == 2, in = in(ismember(C(in, 1), IDENT_OUT.reduced)); end
    if isempty(in), continue, end
    text = '';
    for d = strsplit(C{in(1), 3})
        if ~isempty(d{1}), text = [text '@#define ' strrep(d{1}, '=', ' = ') newline]; end %#ok<AGROW>
    end
    text = [text fileread([C{in(1), 2} '.mod']) newline]; %#ok<AGROW>
    for i = in
        options = C{i, 4};
        if ~isempty(options), options = ['(' options ')']; end %#ok<AGROW>
        text = [text 'verbatim;' newline 'options_.nograph = 1; ident_clean(M_); fprintf(''\n##### ' C{i, 1} '\n'');' newline 'end;' newline ...
                'identification' options ';' newline 'verbatim;' newline 'fprintf(''\n#####\n''); ident_store(''' C{i, 1} ''', M_);' newline 'end;' newline]; %#ok<AGROW>
    end
    name = ['run_' C{in(1), 1}];
    fid = fopen([name '.mod'], 'w'); fwrite(fid, text); fclose(fid);
    fx('clear');
    clear lyapunov_symm dyn_first_order_solver
    fprintf('\n===== %s (%s)\n', runs{r}, strjoin(C(in, 1), ' '));
    ME = [];
    t0 = tic;
    out = evalc('try, dynare(name, ''noclearall'', ''nolog'', ''nograph'', ''params_derivs_order=1''); catch ME, end');
    fprintf('%.1f s\n', toc(t0));
    if ~isempty(ME)
        fprintf('##### %s failed: %s\n', runs{r}, getReport(ME, 'extended', 'hyperlinks', 'off'));
        fprintf('%s\n', out(max(1, end-3000):end));
    end
    % the progress messages of wait_bar
    out = regexprep(out, '[\x08]+', '');
    out = regexprep(out, 'Brute force collinearity for \d+ parameters\. +\d+% done', '');
    parts = regexp(out, '##### (\w+)\n(.*?)\n#####\n', 'tokens');
    suffix = '';
    if pass == 2, suffix = ':fixed'; end
    for p = 1:numel(parts), fprintf(fr, '##### %s%s\n%s\n', parts{p}{1}, suffix, parts{p}{2}); end
end
end
fclose(IDENT_OUT.values); fclose(IDENT_OUT.margins); fclose(fr);
fprintf('make_fixtures: done\n');
