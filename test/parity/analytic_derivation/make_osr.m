% MATLAB Dynare 7.2 reference fixtures for osr with analytic_derivation (README.md): the commands of osr_cases.txt, run by dynare() on the stock Dynare 7.2
% files, through run_matlab.sh, then +osr/objective.m called directly without and with the option. No expected value is typed in.
%
% Output (OUT_DIR): osr.csv, ragged rows without header (%.17g):
%   case,x,point,values           point 1: the start of the search; 2: the start times 1.05 and 0.97 in turn; 3: the optimum
%   case,loss,point,plain,analytic            the objective without and with the option
%   case,gradient,point,values                its derivatives (the option)
%   case,optimum,values / case,search,iterations,fcount,exitflag
stock = use_stock_dynare72();
outdir = getenv('OUT_DIR');
lines = strsplit(strtrim(fileread('osr_cases.txt')), newline);
fv = fopen(fullfile(outdir, 'osr.csv'), 'w');
fx('header', fv, 'osr with analytic_derivation, ragged rows without header.', 'make_osr.m', stock);
for k = 1:numel(lines)
    if startsWith(lines{k}, '#'), continue, end
    f = strtrim(strsplit(strtrim(lines{k}), '|', 'CollapseDelimiters', false));
    [name, model, defines, commands] = deal(f{:});
    text = '';
    for d = strsplit(defines), if ~isempty(d{1}), text = [text '@#define ' strrep(d{1}, '=', ' = ') newline]; end, end %#ok<AGROW>
    fid = fopen([name '_case.mod'], 'w');
    fwrite(fid, [text fileread([model '.mod']) newline commands newline]);
    fclose(fid);
    fx('clear');
    clear lyapunov_symm dyn_first_order_solver
    global M_ oo_ options_ %#ok<REDEFGL,TLEV>
    fprintf('\n##### %s\n', name);
    dynare([name '_case'], 'noclearall', 'nolog', 'nograph');
    start = initial_parameters([name '_case']);
    p = struct2cell(oo_.osr.optim_params);
    optimum = [p{:}];
    i_params = M_.osr.param_indices(:);
    x0 = start(i_params)';
    factors = repmat([1.05 0.97], 1, numel(x0));
    points = [x0; x0.*factors(1:numel(x0)); optimum];
    i_var = unique(M_.osr.variable_indices);
    W = M_.osr.variable_weights;
    for point = 1:3
        o = options_;
        o.analytic_derivation = false;
        arguments_ = {points(point, :)', M_, oo_, o, i_params, oo_.dr.inv_order_var(i_var), W(i_var, i_var)};
        [plain, info] = osr.objective(arguments_{:});
        assert(info(1) == 0);
        arguments_{4}.analytic_derivation = true;
        [analytic, info, ~, g] = osr.objective(arguments_{:});
        assert(info(1) == 0);
        fx('row', fv, sprintf('%s,x,%d', name, point), points(point, :));
        fx('row', fv, sprintf('%s,loss,%d', name, point), [plain analytic]);
        fx('row', fv, sprintf('%s,gradient,%d', name, point), g);
    end
    fx('row', fv, [name ',optimum'], optimum);
    i = oo_.osr.optimization_info;
    fx('row', fv, [name ',search'], [i.iterations i.funcCount i.exitflag]);
end
fclose(fv);
fprintf('make_osr: done\n');

% the parameters that the model file sets, before its osr command
function p = initial_parameters(name)
text = fileread(fullfile(['+' name], 'driver.m'));
p = [];
for t = regexp(text, 'M_\.params\((\d+)\) = ([^;]*);', 'tokens')
    p(str2double(t{1}{1}), 1) = str2double(t{1}{2}); %#ok<AGROW>
end
end
