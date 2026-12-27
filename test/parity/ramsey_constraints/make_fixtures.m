% MATLAB Dynare 7.2 reference fixtures for ramsey_constraints (README.md). Run through run_matlab.sh, in a temporary folder,
% on the stock Dynare 7.2 files. Runs every case of cases.csv (case,modfile,defines) with dynare(); no expected value is
% typed in.
%
% Output (OUT_DIR):
%   fixtures.csv  ragged rows without header: case,object,name,v1,... (%.17g)
%                 steady_state,<var>  oo_.steady_state (all the endogenous variables, multipliers included)
%                 endo_simul,<var>    oo_.endo_simul (perfect foresight cases)
%                 lower,<var> / upper,<var>  the finite bounds of dynamic_complementarity_conditions.m (first output, second)
%                 binds_low,<var> / binds_high,<var>  the simulation periods in which the variable is within 1e-6 of it
%                 error,max           oo_.deterministic_simulation.error
%                 dr_ys,<var>; ghx,<var>:<state>; ghu,<var>:<shock>  the decision rules (stoch_simul cases)
%                 param,<name>        M_.params
%                 welfare,<field>     oo_.planner_objective_value
%   info.csv      case,kind,value: failed (0/1); message (of the error); status, homotopy_iterations,
%                 homotopy_completion_share (oo_.deterministic_simulation); reordering (M_.dynamic_mcp_equations_reordering)
stock = use_stock_dynare72();
outdir = getenv('OUT_DIR');
global M_ oo_ options_
lines = strsplit(strtrim(fileread('cases.csv')), newline);
only = getenv('ONLY');
fv = fopen(fullfile(outdir, 'fixtures.csv'), 'w');
fi = fopen(fullfile(outdir, 'info.csv'), 'w');
fx('header', fv, 'ramsey_constraints with perfect foresight, ragged rows without header: case,object,name,values.', 'make_fixtures.m', stock);
fx('header', fi, 'Information on the ramsey_constraints runs: case,kind,value.', 'make_fixtures.m', stock);
for k = 2:numel(lines)
    f = strsplit(strtrim(lines{k}), ',', 'CollapseDelimiters', false);
    name = f{1};
    if ~isempty(only) && ~ismember(name, strsplit(only, ',')), continue, end
    if ~strcmp(f{2}, name), copyfile([f{2} '.mod'], [name '.mod']); end
    args = strsplit(strtrim(f{3}));
    args = args(~cellfun(@isempty, args));
    fx('clear');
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
    if isempty(M_) || ~isfield(M_, 'endo_nbr') || ~isfield(M_, 'dynamic_mcp_equations_reordering')
        continue
    end
    fprintf(fi, '%s,reordering,%s\n', name, strjoin(arrayfun(@(i) sprintf('%d', i), M_.dynamic_mcp_equations_reordering(:)', 'UniformOutput', false), ' '));
    for i = 1:M_.param_nbr, rowe('param', M_.param_names{i}, M_.params(i), fv, name); end
    if ~isempty(oo_.steady_state)
        for i = 1:M_.endo_nbr, rowe('steady_state', M_.endo_names{i}, oo_.steady_state(i), fv, name); end
    end
    if failed, continue, end
    if isfield(oo_, 'deterministic_simulation') && isfield(oo_.deterministic_simulation, 'status')
        d = oo_.deterministic_simulation;
        fprintf(fi, '%s,status,%d\n', name, d.status);
        if isfield(d, 'homotopy_iterations'), fprintf(fi, '%s,homotopy_iterations,%d\n', name, d.homotopy_iterations); end
        if isfield(d, 'homotopy_completion_share'), fprintf(fi, '%s,homotopy_completion_share,%.17g\n', name, d.homotopy_completion_share); end
        rowe('error', 'max', d.error, fv, name);
        for i = 1:M_.endo_nbr, rowe('endo_simul', M_.endo_names{i}, oo_.endo_simul(i, :), fv, name); end
        [lb, ub] = feval([M_.fname '.dynamic_complementarity_conditions'], M_.params);
        p = M_.maximum_lag+1:size(oo_.endo_simul, 2)-M_.maximum_lead;
        for i = 1:M_.endo_nbr
            if isfinite(lb(i))
                rowe('lower', M_.endo_names{i}, lb(i), fv, name);
                rowe('binds_low', M_.endo_names{i}, find(abs(oo_.endo_simul(i, p)-lb(i)) <= 1e-6), fv, name);
            end
            if isfinite(ub(i))
                rowe('upper', M_.endo_names{i}, ub(i), fv, name);
                rowe('binds_high', M_.endo_names{i}, find(abs(oo_.endo_simul(i, p)-ub(i)) <= 1e-6), fv, name);
            end
        end
    else
        states = M_.endo_names(oo_.dr.order_var(M_.nstatic+(1:M_.nspred)));
        for i = 1:M_.endo_nbr
            v = M_.endo_names{oo_.dr.order_var(i)};
            rowe('dr_ys', M_.endo_names{i}, oo_.dr.ys(i), fv, name);
            for j = 1:numel(states), rowe('ghx', [v ':' states{j}], oo_.dr.ghx(i, j), fv, name); end
            for j = 1:M_.exo_nbr, rowe('ghu', [v ':' M_.exo_names{j}], oo_.dr.ghu(i, j), fv, name); end
        end
    end
    if isfield(oo_, 'planner_objective_value')
        v = oo_.planner_objective_value;
        rowe('welfare', 'unconditional', v.unconditional, fv, name);
        if isstruct(v.conditional)
            rowe('welfare', 'conditional.steady_initial_multiplier', v.conditional.steady_initial_multiplier, fv, name);
            rowe('welfare', 'conditional.zero_initial_multiplier', v.conditional.zero_initial_multiplier, fv, name);
        else
            rowe('welfare', 'conditional', v.conditional, fv, name);
        end
    end
end
fclose(fv); fclose(fi);
fprintf('make_fixtures: done\n');

function rowe(object, var, value, fv, name)
    if ~isreal(value)
        fx('row', fv, sprintf('%s,%s_imaginary,%s', name, object, var), imag(value));
        value = real(value);
    end
    fx('row', fv, sprintf('%s,%s,%s', name, object, var), value);
end
