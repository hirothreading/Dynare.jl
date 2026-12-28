% Fixtures for the parity test of options of the estimation command (see README.md): the numerical gradients of csminwel, additional_optimizer_steps,
% silent_optimizer, cova_compute, huge_number, consider_only_observed, selected_variables_only, recursive estimation. Run it through
% run_matlab.sh. Uses MATLAB Dynare 7.2 routines only; no expected value is typed in here. ONLY=case1,case2: some cases (nothing else is then written).
%
% Two functions are replaced in the temporary folder by wrappers that call the original (renamed <name>_stock) and record: dsge_likelihood (each evaluation of
% a mode search) and dynare_minimize_objective (each search: optimizer, start, end).
%
%   gradients.csv     case,method,quantity,values: numgrad*.m on ../newrat/toy_objective.m, and csminwel1 with each method
%   toy_traces.csv    method,evaluation,info1,info4,value,x: the evaluations of these runs of csminwel1
%   searches.csv      case,search,quantity,values
%   traces.csv        case,search,evaluation,info1,info4,value,x
%   dliks.csv         case,search,evaluation,values: the fourth output of dsge_likelihood.m for the searches of newrat
%   values.csv        case,sample,path,rows,columns,values: fields of oo_ (sample: nobs or first_obs of a recursive estimation, 0 otherwise)
%   fields.csv        case,sample,path,names: the fields of a structure of oo_
stock = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock);
outdir = getenv('OUT_DIR');
only = getenv('ONLY');
global EO_SEARCHES EO_NOW EO_TRACE EO_DLIK TOY_TRACE
EO_NOW = 0;
root = fileparts(which('dynare'));
wrap('dsge_likelihood', fullfile(root, 'estimation'));
wrap('dynare_minimize_objective', fullfile(root, 'optimization'));
clear functions; rehash

if isempty(only)
    toy_section(outdir, stock);
end
files = struct();
for f = {'searches', 'csv'; 'traces', 'csv'; 'dliks', 'csv'; 'values', 'csv'; 'fields', 'csv'}'
    name = f{1};
    if ~isempty(only), name = ['only_' name]; end %#ok<AGROW>
    files.(f{1}) = fopen(fullfile(outdir, [name '.csv']), 'w');
    fx('header', files.(f{1}), ['Estimation options, cases of cases.txt: ' f{1} ' (columns: see make_fixtures.m).'], 'make_fixtures.m', stock);
end
lines = splitlines(fileread('cases.txt'));
for k = 1:numel(lines)
    l = strtrim(lines{k});
    if isempty(l) || l(1) == '#', continue, end
    c = strtrim(strsplit(l, '|'));
    if ~isempty(only) && ~any(strcmp([{'sw_mode'} strsplit(only, ',')], c{1})), continue, end
    run_case(files, c{:});
    if strcmp(c{1}, 'sw_mode')
        copyfile(fullfile('sw_mode', 'Output', 'sw_mode_mode.mat'), 'sw_few_mode.mat');
        if isempty(only), copyfile('sw_few_mode.mat', outdir); end
    end
end
fclose('all');
fprintf('make_fixtures: done\n');

function wrap(name, folder)
file = fullfile(pwd, [name '.m']);
if ~isfile(file), file = fullfile(folder, [name '.m']); end   % the stock copy in the current folder, else the installed file
src = fileread(file);
fid = fopen([name '_stock.m'], 'w'); fwrite(fid, src); fclose(fid);
copyfile([name '_recorder.m'], [name '.m'], 'f');
end

function toy_section(outdir, stock)
global TOY_TRACE
fid = fopen(fullfile(outdir, 'gradients.csv'), 'w');
fx('header', fid, 'The numerical gradients of csminwel1 on ../newrat/toy_objective.m: method,quantity,values.', 'make_fixtures.m', stock);
ft = fopen(fullfile(outdir, 'toy_traces.csv'), 'w');
fx('header', ft, 'The evaluations of csminwel1 on ../newrat/toy_objective.m: method,evaluation,info1,info4,value,x.', 'make_fixtures.m', stock);
x0 = [1; 0.5; 1];
f0 = penalty_objective_function(x0, @toy_objective, 1e8);
f = {@numgrad2, @numgrad3, @numgrad5, @numgrad3_, @numgrad5_};
methods = [2 3 5 13 15];
for k = 1:numel(methods)
    for h = [1e-6 0.3]
        % a step of 0.3 makes the differences between the formulas visible; at the second point a derivative is set to zero by numgrad3_ and numgrad5_
        for p = 1:2
            x = x0; if p == 2, x = [0; 0; 0]; end
            fx0 = penalty_objective_function(x, @toy_objective, 1e8);
            [g, badg] = f{k}(@toy_objective, fx0, x, 1e8, h);
            fx('row', fid, sprintf('%d,gradient_%d_%g', methods(k), p, h), [g; badg]);
        end
    end
    TOY_TRACE = [];
    rng(0, 'twister');
    [fh, xh, gh, H, itct, fcount, retcode] = csminwel1(@toy_objective_recorder, x0, 1e-4*eye(3), [], 1e-7, 8, methods(k), 1e-6, 0, 0);
    fx('row', fid, sprintf('%d,x', methods(k)), xh); fx('row', fid, sprintf('%d,g', methods(k)), gh); fx('row', fid, sprintf('%d,H', methods(k)), H(:));
    fx('row', fid, sprintf('%d,counts', methods(k)), [fh itct fcount retcode]);
    for e = 1:size(TOY_TRACE, 1), fx('row', ft, sprintf('%d,%d', methods(k), e), TOY_TRACE(e, :)); end
end
fclose(fid); fclose(ft);
end

function run_case(files, name, model, recorded, commands)
global M_ options_ oo_ estim_params_ bayestopt_ EO_SEARCHES EO_TRACE EO_DLIK oo_recursive_ %#ok<NUSED>
fx('clear');
EO_SEARCHES = {}; EO_TRACE = {}; EO_DLIK = {};
fid = fopen([name '.mod'], 'w');
fprintf(fid, '@#include "%s.inc"\n%s\n', model, commands);
fclose(fid);
% oo_recursive_ is a variable of the driver, in the workspace of the caller of dynare
evalin('base', 'clear oo_recursive_');
t0 = tic;
assignin('base', 'EO_NAME', name);
evalin('base', 'dynare(EO_NAME, ''noclearall'', ''nointeractive'')');
fprintf('CASE %s: %.1f s\n', name, toc(t0));
if any(recorded == 's')
    for s = 1:numel(EO_SEARCHES)
        S = EO_SEARCHES{s};
        for q = fieldnames(S)', fx('row', files.searches, sprintf('%s,%d,%s', name, s, q{1}), double(S.(q{1}))); end
        for e = 1:size(EO_TRACE{s}, 1), fx('row', files.traces, sprintf('%s,%d,%d', name, s, e), EO_TRACE{s}(e, :)); end
        if S.algorithm == 5
            for e = 1:numel(EO_DLIK{s}), fx('row', files.dliks, sprintf('%s,%d,%d', name, s, e), EO_DLIK{s}{e}); end
        end
    end
end
recursive = evalin('base', 'exist(''oo_recursive_'', ''var'') && ~isempty(oo_recursive_)');
if recursive
    r = evalin('base', 'oo_recursive_');
    for n = find(~cellfun(@isempty, r)), write_oo(files, name, n, r{n}, recorded); end
    fx('row', files.values, sprintf('%s,0,recursive_samples,1,%d', name, nnz(~cellfun(@isempty, r))), find(~cellfun(@isempty, r)));
    if isfield(oo_, 'RecursiveForecast'), dump(files, name, 0, 'RecursiveForecast', oo_.RecursiveForecast); end
else
    write_oo(files, name, 0, oo_, recorded);
end
fprintf(files.fields, '%s,0,varlist,%s\n', name, strjoin(options_.varlist(:)', ','));
mode_file = dir(fullfile(M_.dname, 'Output', [M_.fname '_mode.mat']));
if ~isempty(mode_file)
    v = who('-file', fullfile(mode_file.folder, mode_file.name));
    fprintf(files.fields, '%s,0,mode_file,%s\n', name, strjoin(sort(v(:))', ','));
end
end

function write_oo(files, name, n, oo, recorded)
fprintf(files.fields, '%s,%d,oo_,%s\n', name, n, strjoin(sort(fieldnames(oo))', ','));
groups = {'posterior_mode', 'posterior_std_at_mode', 'MarginalDensity', 'forecast'};
smoother = {'SmoothedVariables', 'UpdatedVariables', 'FilteredVariables', 'FilteredVariablesKStepAhead', 'FilteredVariablesKStepAheadVariances', ...
            'FilteredVariablesShockDecomposition', 'SmoothedShocks'};
if any(recorded == 'w'), groups = [groups smoother]; end
for f = groups
    if isfield(oo, f{1}), dump(files, name, n, f{1}, oo.(f{1})); end
end
if isfield(oo, 'posterior') && isfield(oo.posterior, 'optimization')
    o = oo.posterior.optimization;
    for f = {'mode', 'Variance', 'log_density'}, if isfield(o, f{1}), dump(files, name, n, ['optimization.' f{1}], o.(f{1})); end, end
    if isfield(o, 'optimization_info')
        fprintf(files.fields, '%s,%d,optimization_info,%s\n', name, n, strjoin(fieldnames(o.optimization_info)', ','));
        i = o.optimization_info;
        if ~isfield(i, 'iterations'), stages = fieldnames(i); else, stages = {''}; end
        for s = stages(:)'
            j = i; if ~isempty(s{1}), j = i.(s{1}); end
            fx('row', files.values, sprintf('%s,%d,optimization_info.%s,1,3', name, n, s{1}), [j.iterations j.funcCount j.exitflag]);
        end
    end
end
if isfield(oo, 'Smoother') && any(recorded == 'w')
    for f = {'Constant', 'Init_State', 'Init_State_Vector', 'Variance'}
        if isfield(oo.Smoother, f{1}), dump(files, name, n, ['Smoother.' f{1}], oo.Smoother.(f{1})); end
    end
end
end

function dump(files, name, n, path, s)
if isstruct(s)
    fprintf(files.fields, '%s,%d,%s,%s\n', name, n, path, strjoin(fieldnames(s)', ','));
    for f = fieldnames(s)', dump(files, name, n, [path '.' f{1}], s.(f{1})); end
elseif isnumeric(s) || islogical(s)
    if strncmp(path, 'Smoother.Variance', 17) || contains(path, 'KStepAheadVariances') || contains(path, 'Decomposition')
        % large arrays: the values of the first and the last periods and the size
        z = size(s);
        fx('row', files.values, sprintf('%s,%d,%s.size,1,%d', name, n, path, numel(z)), z);
        s = double(s);
        idx = repmat({':'}, 1, ndims(s) - 1);
        fx('row', files.values, sprintf('%s,%d,%s.last,%d,1', name, n, path, numel(s(idx{:}, z(end)))), reshape(s(idx{:}, z(end)), [], 1));
        return
    end
    fx('row', files.values, sprintf('%s,%d,%s,%d,%d', name, n, path, size(s, 1), numel(s)/max(size(s, 1), 1)), double(s(:)));
end
end
