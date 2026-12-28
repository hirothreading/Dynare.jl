% MATLAB Dynare 7.2 reference fixtures for model_info and model_diagnostics (README.md). Run through run_matlab.sh, in a temporary
% folder, on the stock Dynare 7.2 files. Runs every case of cases.txt with dynare(); no expected value is typed in.
%
% A case named *_noblock takes the option block out of the model block. The commands of a case are added at the end of its .mod file, each between two lines that print a mark; what MATLAB prints
% is recorded with evalc.
%
% Output (OUT_DIR):
%   printed.txt   '##### <case>|<command>' and the lines that the command prints; an error is the line '@@error <message>'
%                 (blanks and line breaks collapsed)
%   fixtures.csv  ragged rows without header: case,object,name,v1,... (%.17g)
%                 static_block, dynamic_block (M_.block_structure_stat, M_.block_structure): type, equation, variable by block
%                 static_order, dynamic_order: equation_reordered, variable_reordered; states (set_state_space, declaration order)
%                 for the cases with model_diagnostics whose steady state exists: ys (evaluate_steady_state from the values left by
%                 the commands), and for the static, dynamic and contemporaneous dynamic Jacobian: rank, sv (the singular values)
stock = use_stock_dynare72();
outdir = getenv('OUT_DIR');
global M_ oo_ options_
lines = strsplit(strtrim(fileread('cases.txt')), newline);
only = getenv('ONLY');
fv = fopen(fullfile(outdir, 'fixtures.csv'), 'w');
fp = fopen(fullfile(outdir, 'printed.txt'), 'w');
fx('header', fv, 'Block structure, steady state and Jacobians, ragged rows without header: case,object,name,values.', 'make_fixtures.m', stock);
fx('header', fp, 'What model_info and model_diagnostics print.', 'make_fixtures.m', stock);
mark = '@@@@@@';
for c = 1:numel(lines)
    if startsWith(lines{c}, '#'), continue, end
    f = strsplit(strtrim(lines{c}), '|', 'CollapseDelimiters', false);
    [name, model, statements, commands] = deal(f{:});
    if ~isempty(only) && ~ismember(name, strsplit(only, ',')), continue, end
    commands = strsplit(strtrim(commands), ' ');
    text = [fileread(fullfile('models', [model '.mod'])) newline statements newline];
    if endsWith(name, '_noblock'), text = strrep(text, 'model(block)', 'model'); end
    for k = 1:numel(commands)
        text = [text 'disp(''' mark ''');' newline commands{k} ';' newline 'disp(''' mark ''');' newline]; %#ok<AGROW>
    end
    fid = fopen([name '.mod'], 'w');
    fwrite(fid, text);
    fclose(fid);
    fx('clear');
    global M_ oo_ options_ %#ok<REDEFGL>
    printed = evalc('message = run_dynare(name);');
    fwrite(1, printed);
    parts = strsplit(printed, [mark newline], 'CollapseDelimiters', false);
    for k = 1:numel(commands)
        fprintf(fp, '##### %s|%s\n', name, commands{k});
        if 2*k <= numel(parts), fwrite(fp, clean(parts{2*k})); end
        if 2*k >= numel(parts)     % no mark after it: the run stopped in this command, or before it
            fprintf(fp, '@@error %s\n', message);
            break
        end
    end
    if isempty(M_) || ~isfield(M_, 'lead_lag_incidence'), continue, end
    for s = {'static', 'block_structure_stat'; 'dynamic', 'block_structure'}'
        if ~isfield(M_, s{2}), continue, end
        B = M_.(s{2});
        for b = 1:numel(B.block)
            rowe([s{1} '_block'], sprintf('%d_type', b), B.block(b).Simulation_Type, fv, name);
            rowe([s{1} '_block'], sprintf('%d_equation', b), B.block(b).equation, fv, name);
            rowe([s{1} '_block'], sprintf('%d_variable', b), B.block(b).variable, fv, name);
        end
        rowe([s{1} '_order'], 'equation', B.equation_reordered, fv, name);
        rowe([s{1} '_order'], 'variable', B.variable_reordered, fv, name);
    end
    [~, state_var] = set_state_space([], M_);
    rowe('states', 'declaration', state_var, fv, name);
    if ~ismember('model_diagnostics', commands), continue, end
    try
        numbers(name, fv)
    catch ME
        fprintf('##### %s: no numbers (%s)\n', name, ME.message);
    end
end
fclose(fv); fclose(fp);
fprintf('make_fixtures: done\n');

function s = clean(s)
% warnings on one line without MATLAB's marks and line breaks (it wraps them), and without the list of calling functions
    b = char(8);
    s = regexprep(s, ['\[' b '> In .*?\]' b ' ?\n?'], '');
    [w, rest] = regexp(s, ['\[' b '(Warning: .*?)\]' b ' ?'], 'tokens', 'split');
    s = rest{1};
    for i = 1:numel(w), s = [s regexprep(w{i}{1}, '\s+', ' ') rest{i+1}]; end %#ok<AGROW>
end

function message = run_dynare(name)
% the error of dynare() is caught here, inside evalc, which would lose the output otherwise
    global M_ oo_ options_ %#ok<GVMIS,NUSED>
    message = '';
    try
        dynare(name, 'noclearall', 'nolog', 'nograph');
    catch ME
        message = strtrim(regexprep(ME.message, '\s+', ' '));
    end
end

function numbers(name, fv)
    global M_ oo_ options_
    x = [oo_.exo_steady_state; oo_.exo_det_steady_state];
    ys0 = oo_.steady_state;
    if options_.logged_steady_state, ys0 = exp(ys0); end
    [~, ys, params, info] = evalc('evaluate_steady_state(ys0, x, M_, options_, ~options_.steadystate.nocheck)');
    if info(1), return, end
    rowe('ys', 'all', ys, fv, name);
    [~, T_order, T] = feval([M_.fname '.static_resid'], ys, x, params);
    J = full(feval([M_.fname '.static_g1'], ys, x, params, M_.static_g1_sparse_rowval, M_.static_g1_sparse_colval, M_.static_g1_sparse_colptr, T_order, T));
    g1 = full(feval([M_.fname '.dynamic_g1'], repmat(ys, 3, 1), x, params, ys, M_.dynamic_g1_sparse_rowval, M_.dynamic_g1_sparse_colval, M_.dynamic_g1_sparse_colptr));
    for s = {'static', J; 'dynamic', g1; 'contemporaneous', g1(:, M_.endo_nbr+(1:M_.endo_nbr))}'
        if ~all(isfinite(s{2}(:))), continue, end
        rowe(s{1}, 'rank', rank(s{2}), fv, name);
        rowe(s{1}, 'sv', svd(s{2}), fv, name);
    end
end

function rowe(object, var, value, fv, name)
    fx('row', fv, sprintf('%s,%s,%s', name, object, var), value);
end
