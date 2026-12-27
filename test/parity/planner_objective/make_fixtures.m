% MATLAB Dynare 7.2 reference fixtures for evaluate_planner_objective and ramsey_policy (README.md). Run through
% run_matlab.sh, in a temporary folder, on the stock Dynare 7.2 files. Runs every case of cases.csv
% (case,modfile,defines) with dynare(); no expected value is typed in.
%
% Output (OUT_DIR):
%   fixtures.csv  ragged rows without header: case,object,name,v1,... (%.17g)
%                 welfare,<field>     oo_.planner_objective_value: unconditional; conditional (perfect foresight) or
%                                     conditional.steady_initial_multiplier, conditional.zero_initial_multiplier
%                 objective,U         the planner's objective at oo_.dr.ys and M_.params (the generated function)
%                 objective_g1,<var>  its derivatives (nonzeros of the pattern), objective_g2,<var1>:<var2> its second
%                                     derivatives (order 2; each pair once, as the generated function gives them)
%                 dr_ys,<var>         oo_.dr.ys (declaration order)
%                 param,<name>        M_.params
%                 exo_first,<shock>   first row of oo_.exo_simul (the shocks of period 1 that the command reads)
%                 endo_simul,<var>    oo_.endo_simul (perfect foresight cases)
%   info.csv      case,kind,value: failed (0/1); message (of the error); order (options_.order), hessian_eq_zero
%   printed.txt   what the command prints: '##### case', then its lines (a second call of evaluate_planner_objective
%                 with the state left by the .mod file)
stock = use_stock_dynare72();
outdir = getenv('OUT_DIR');
global M_ oo_ options_
lines = strsplit(strtrim(fileread('cases.csv')), newline);
only = getenv('ONLY');
fv = fopen(fullfile(outdir, 'fixtures.csv'), 'w');
fi = fopen(fullfile(outdir, 'info.csv'), 'w');
fp = fopen(fullfile(outdir, 'printed.txt'), 'w');
fx('header', fv, 'Welfare values of evaluate_planner_objective, ragged rows without header: case,object,name,values.', 'make_fixtures.m', stock);
fx('header', fi, 'Information on the evaluate_planner_objective runs: case,kind,value.', 'make_fixtures.m', stock);
fx('header', fp, 'What evaluate_planner_objective prints.', 'make_fixtures.m', stock);
for k = 2:numel(lines)
    f = strsplit(strtrim(lines{k}), ',', 'CollapseDelimiters', false);
    name = f{1};
    if ~isempty(only) && ~ismember(name, strsplit(only, ',')), continue, end
    if ~strcmp(f{2}, name), copyfile([f{2} '.mod'], [name '.mod']); end
    args = strsplit(strtrim(f{3}));
    args = args(~cellfun(@isempty, args));
    fx('clear');
    clear lyapunov_symm   % its persistent variables (the last solution is the next start)
    global M_ oo_ options_ %#ok<REDEFGL>
    rng(1);
    message = '';
    failed = 0;
    fprintf('\n##### case %s\n', name);
    try
        dynare(name, args{:}, 'noclearall', 'nolog', 'nograph');
    catch ME
        failed = 1;
        message = strtrim(regexprep(ME.message, '[\s,]+', ' '));
        fprintf('##### failed: %s\n', message);
    end
    fprintf(fi, '%s,failed,%d\n', name, failed);
    if failed
        fprintf(fi, '%s,message,%s\n', name, message);
    end
    if isempty(M_) || ~isfield(M_, 'endo_nbr')
        continue
    end
    fprintf(fi, '%s,order,%d\n', name, options_.order);
    if isfield(M_, 'hessian_eq_zero')   % not written for a nonlinear model at order 1
        fprintf(fi, '%s,hessian_eq_zero,%d\n', name, M_.hessian_eq_zero);
    end
    if isfield(oo_, 'dr') && isfield(oo_.dr, 'ys') && ~isempty(oo_.dr.ys)
        ys = oo_.dr.ys;
        x = zeros(1, M_.exo_nbr);
        [U, T_order, T] = feval([M_.fname '.objective.static_resid'], ys, x, M_.params);
        g1 = feval([M_.fname '.objective.static_g1'], ys, x, M_.params, M_.objective_g1_sparse_rowval, ...
                   M_.objective_g1_sparse_colval, M_.objective_g1_sparse_colptr, T_order, T);
        rowe('objective', 'U', U, fv, name);
        for i = unique(double(M_.objective_g1_sparse_colval(:)'))
            rowe('objective_g1', M_.endo_names{i}, full(g1(1, i)), fv, name);
        end
        if options_.order == 2
            g2 = feval([M_.fname '.objective.static_g2'], ys, x, M_.params, T_order, T);
            for i = 1:numel(g2)
                p = M_.objective_g2_sparse_indices(i, :);
                rowe('objective_g2', [M_.endo_names{p(2)} ':' M_.endo_names{p(3)}], g2(i), fv, name);
            end
        end
        for i = 1:M_.endo_nbr, rowe('dr_ys', M_.endo_names{i}, ys(i), fv, name); end
        for i = 1:M_.exo_nbr, rowe('exo_first', M_.exo_names{i}, oo_.exo_simul(1, i), fv, name); end
    elseif ~failed
        for i = 1:M_.endo_nbr, rowe('endo_simul', M_.endo_names{i}, oo_.endo_simul(i, :), fv, name); end
    end
    for i = 1:M_.param_nbr, rowe('param', M_.param_names{i}, M_.params(i), fv, name); end
    if failed, continue, end
    v = oo_.planner_objective_value;
    rowe('welfare', 'unconditional', v.unconditional, fv, name);
    if isstruct(v.conditional)
        rowe('welfare', 'conditional.steady_initial_multiplier', v.conditional.steady_initial_multiplier, fv, name);
        rowe('welfare', 'conditional.zero_initial_multiplier', v.conditional.zero_initial_multiplier, fv, name);
    else
        rowe('welfare', 'conditional', v.conditional, fv, name);
    end
    % (without the warning of a singular matrix, unit root at order 2: MATLAB prints it with the path of the caller)
    w = warning('off', 'MATLAB:singularMatrix');
    text = evalc('evaluate_planner_objective(M_, options_, oo_);');
    warning(w);
    text = regexprep(text, '\nans = .*$', '');
    fprintf(fp, '##### %s\n%s', name, text);
end
fclose(fv); fclose(fi); fclose(fp);
fprintf('make_fixtures: done\n');

function rowe(object, var, value, fv, name)
    if ~isreal(value)
        fx('row', fv, sprintf('%s,%s_imaginary,%s', name, object, var), imag(value));
        value = real(value);
    end
    fx('row', fv, sprintf('%s,%s,%s', name, object, var), value);
end
