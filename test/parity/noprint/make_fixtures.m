% MATLAB Dynare 7.2 reference fixtures for the option noprint, which persists from one command to the next (README.md). Run it
% through run_matlab.sh. Uses MATLAB Dynare 7.2 routines only; no expected value is typed in here.
%
% Each case of cases.txt is a .mod file; after each command (a line ending with ';' outside a block) a mark is printed with
% options_.noprint. For each command: whether its output has the line that its tables or messages always have, and
% options_.noprint after it; for each case: whether it stops, the message, and the number of commands that were passed.
%
% Output (OUT_DIR): fixtures.csv (case,index,command,quantity,value). Stock Dynare 7.2 (../_common/use_stock_dynare72.m).
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
outdir = getenv('OUT_DIR');
assert(~isempty(outdir), 'OUT_DIR is not set');
f = fopen(fullfile(outdir, 'fixtures.csv'), 'w');
fprintf(f, ['# The option noprint from one command to the next (test/parity/noprint/README.md): written by make_fixtures.m\n' ...
            '# Dynare %s, MATLAB %s, %s, %s\n# Dynare files: %s\ncase,index,command,quantity,value\n'], dynare_version(), version, computer, ...
        char(datetime('today', 'Format', 'yyyy-MM-dd')), stock_status);
% the line that the output of each command always has when it prints
lines_of = containers.Map({'steady', 'check', 'stoch_simul', 'perfect_foresight_solver', 'perfect_foresight_with_expectation_errors_solver', ...
                           'simul', 'estimation'}, ...
    {'STEADY-STATE RESULTS', 'EIGENVALUES:', 'POLICY AND TRANSITION FUNCTIONS', 'Perfect foresight solution found', ...
     'computing solution for information available at period', 'Perfect foresight solution found', 'MCMC Inefficiency factors per block'});
cases = read_cases('cases.txt');
for ic = 1:size(cases, 1)
    [name, model, lines] = cases{ic, :};
    [text, commands] = mod_file(model, lines);
    fname = ['np_' name];
    fm = fopen([fname '.mod'], 'w');
    fprintf(fm, '%s\n', text{:});
    fclose(fm);
    evalin('base', 'clear global M_ oo_ options_ estim_params_ bayestopt_ oo_recursive_ dataset_ dataset_info estimation_info');
    status = 'ok';
    msg = '';
    out = evalc('try, dynare(fname, ''noclearall'', ''nograph''); catch e, status = ''error''; msg = e.message; end');
    marks = regexp(out, '@@MARK (\d+) (\d+)', 'tokens');
    parts = regexp(out, '@@MARK \d+ \d+', 'split');
    fprintf(f, '%s,0,"",status,"%s"\n', name, status);
    fprintf(f, '%s,0,"",message,"%s"\n', name, strtrim(regexprep(strrep(msg, '"', ''''), '\s+', ' ')));
    fprintf(f, '%s,0,"",passed,%d\n', name, numel(marks) - 1);
    for k = 2:numel(marks)   % the first mark is before the first command
        c = commands{k-1};
        if isKey(lines_of, c)
            fprintf(f, '%s,%d,"%s",printed,%d\n', name, k - 1, c, contains(parts{k}, lines_of(c)));
        end
        fprintf(f, '%s,%d,"%s",noprint,%s\n', name, k - 1, c, marks{k}{2});
    end
    fprintf('CASE %s: %s %s, %d of %d commands\n', name, status, msg, numel(marks) - 1, numel(commands));
end
fclose(f);
fprintf('make_fixtures: done\n');

function [text, commands] = mod_file(model, lines)
switch model
  case 'sw', text = {'@#include "ps_model.inc"', '@#include "shocks.inc"'};
  case 'small', text = {'@#include "pb_model.inc"'};
  otherwise, text = {};
end
commands = {};
block = false;
marked = false;
for i = 1:numel(lines)
    s = lines{i};
    first = regexp(s, '^[\w\.]+', 'match', 'once');
    if block || ismember(first, {'var', 'varexo', 'model', 'initval', 'shocks', 'estimated_params'})
        if ismember(first, {'model', 'initval', 'shocks', 'estimated_params'}), block = true; end
        if strcmp(s, 'end;'), block = false; end
        text{end+1} = s; %#ok<AGROW>
        continue
    end
    if ~marked, text{end+1} = 'fprintf(''@@MARK 0 %d\n'', options_.noprint);'; marked = true; end %#ok<AGROW>
    text{end+1} = s; %#ok<AGROW>
    commands{end+1} = first; %#ok<AGROW>
    text{end+1} = sprintf('fprintf(''@@MARK %d %%d\\n'', options_.noprint);', numel(commands)); %#ok<AGROW>
end
end

function cases = read_cases(file)
% {name, model, {lines}} of each '=== name | description | model' section
cases = cell(0, 3);
for l = regexp(fileread(file), '\r?\n', 'split')
    s = l{1};
    if startsWith(s, '===')
        p = strtrim(strsplit(extractAfter(s, '==='), '|'));
        cases(end+1, :) = {p{1}, p{3}, {}}; %#ok<AGROW>
    elseif ~startsWith(s, '#') && ~isempty(strtrim(s))
        cases{end, 3}{end+1} = s;
    end
end
end
