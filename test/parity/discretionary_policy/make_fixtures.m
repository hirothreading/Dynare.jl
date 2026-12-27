% MATLAB Dynare 7.2 reference fixtures for discretionary_policy (README.md). Run through run_matlab.sh, in a temporary
% folder, on the stock Dynare 7.2 files. Runs every case of cases.csv (case,modfile,defines) with dynare(); no expected
% value is typed in.
%
% Output (OUT_DIR):
%   fixtures.csv  ragged rows without header: case,object,name,v1,... (%.17g), the state left by the .mod file
%                 dr_ys,<var>              oo_.dr.ys
%                 steady,<var>             oo_.steady_state
%                 ghx,<var>:<state>        oo_.dr.ghx, ghu,<var>:<shock> oo_.dr.ghu, by name
%                 mean,<var>; var,<var>    oo_.mean, the rows of oo_.var (columns: oo_.var_list, listed in info.csv)
%                 vardec,<var>; condvardec,<var>:<step>; corr,<var>; autocorr<k>,<var>   when they are computed
%                 irf,<var>_<shock>        oo_.irfs
%                 welfare,<field>          oo_.planner_objective_value: unconditional, conditional
%                 param,<name>             M_.params
%                 exo_first,<shock>        first row of oo_.exo_simul (the shocks of period 1 that the welfare reads)
%                 exo_simul,<shock>; endo_simul,<var>    with periods > 0: the draws and the simulation
%   info.csv      case,kind,value: failed (0/1); message (of the error); order (options_.order); eq_nbr; endo_nbr; instruments;
%                 var_list; evaluate_message (evaluate_planner_objective called after the .mod file stops). Case initialization: messages of discretionary_policy_initialization.m that no .mod file reaches
%                 (the preprocessor stops before); order2_gap: largest difference of the rule when the command is called with
%                 options_.order = 2
%   printed.txt   what evaluate_planner_objective prints, called again with the state left by the .mod file: '##### case',
%                 then its lines
stock = use_stock_dynare72();
outdir = getenv('OUT_DIR');
global M_ oo_ options_
lines = strsplit(strtrim(fileread('cases.csv')), newline);
only = getenv('ONLY');
fv = fopen(fullfile(outdir, 'fixtures.csv'), 'w');
fi = fopen(fullfile(outdir, 'info.csv'), 'w');
fp = fopen(fullfile(outdir, 'printed.txt'), 'w');
fx('header', fv, 'Results of discretionary_policy, ragged rows without header: case,object,name,values.', 'make_fixtures.m', stock);
fx('header', fi, 'Information on the discretionary_policy runs: case,kind,value.', 'make_fixtures.m', stock);
fx('header', fp, 'What evaluate_planner_objective prints after discretionary_policy.', 'make_fixtures.m', stock);
for k = 2:numel(lines)
    f = strsplit(strtrim(lines{k}), ',', 'CollapseDelimiters', false);
    name = f{1};
    if ~isempty(only) && ~ismember(name, strsplit(only, ',')), continue, end
    if ~strcmp(f{2}, name), copyfile([f{2} '.mod'], [name '.mod']); end
    args = strsplit(strtrim(f{3}));
    args = args(~cellfun(@isempty, args));
    fx('clear');
    clear lyapunov_symm discretionary_policy_1   % their persistent variables (the last solution is the next start)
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
        continue
    end
    fprintf(fi, '%s,order,%d\n', name, options_.order);
    fprintf(fi, '%s,eq_nbr,%d\n', name, M_.eq_nbr);
    fprintf(fi, '%s,endo_nbr,%d\n', name, M_.endo_nbr);
    fprintf(fi, '%s,instruments,%s\n', name, strjoin(M_.endo_names(M_.instr_id)', ' '));
    fprintf(fi, '%s,var_list,%s\n', name, strjoin(oo_.var_list(:)', ' '));
    dr = oo_.dr;
    states = M_.endo_names(dr.order_var(M_.nstatic+(1:M_.nspred)));
    for i = 1:M_.endo_nbr
        rowe('dr_ys', M_.endo_names{i}, dr.ys(i), fv, name);
        rowe('steady', M_.endo_names{i}, oo_.steady_state(i), fv, name);
        for j = 1:M_.nspred, rowe('ghx', [M_.endo_names{i} ':' states{j}], dr.ghx(dr.inv_order_var(i), j), fv, name); end
        for j = 1:M_.exo_nbr, rowe('ghu', [M_.endo_names{i} ':' M_.exo_names{j}], dr.ghu(dr.inv_order_var(i), j), fv, name); end
    end
    for i = 1:M_.param_nbr, rowe('param', M_.param_names{i}, M_.params(i), fv, name); end
    vars = oo_.var_list;
    for i = 1:numel(vars)
        rowe('mean', vars{i}, oo_.mean(i), fv, name);
        rowe('var', vars{i}, oo_.var(i, :), fv, name);
        if isfield(oo_, 'variance_decomposition') && size(oo_.variance_decomposition, 1) == numel(vars)
            rowe('vardec', vars{i}, oo_.variance_decomposition(i, :), fv, name);
        end
        if isfield(oo_, 'conditional_variance_decomposition')
            c = oo_.conditional_variance_decomposition;
            for s = 1:size(c, 2), rowe('condvardec', sprintf('%s:%d', vars{i}, s), squeeze(c(i, s, :)), fv, name); end
        end
        if isfield(oo_, 'contemporaneous_correlation'), rowe('corr', vars{i}, oo_.contemporaneous_correlation(i, :), fv, name); end
        if isfield(oo_, 'autocorr') && options_.periods == 0
            for s = 1:numel(oo_.autocorr), rowe(sprintf('autocorr%d', s), vars{i}, oo_.autocorr{s}(i, :), fv, name); end
        end
    end
    if isfield(oo_, 'irfs') && isstruct(oo_.irfs)
        for g = fieldnames(oo_.irfs)', rowe('irf', g{1}, oo_.irfs.(g{1}), fv, name); end
    end
    for i = 1:M_.exo_nbr, rowe('exo_first', M_.exo_names{i}, oo_.exo_simul(1, i), fv, name); end
    if options_.periods > 0
        for i = 1:M_.exo_nbr, rowe('exo_simul', M_.exo_names{i}, oo_.exo_simul(:, i), fv, name); end
        for i = 1:M_.endo_nbr, rowe('endo_simul', M_.endo_names{i}, oo_.endo_simul(i, :), fv, name); end
    end
    v = oo_.planner_objective_value;
    rowe('welfare', 'unconditional', v.unconditional, fv, name);
    rowe('welfare', 'conditional', v.conditional, fv, name);
    options_.noprint = false;
    % (without the warnings of a singular matrix: MATLAB prints them with the path of the caller)
    w = warning('off', 'MATLAB:singularMatrix'); warning('off', 'MATLAB:nearlySingularMatrix');
    try
        text = evalc('evaluate_planner_objective(M_, options_, oo_);');
        text = regexprep(text, '\nans = .*$', '');
        fprintf(fp, '##### %s\n%s', name, text);
    catch ME   % a nonlinear model and options_.order = 2 (README.md)
        fprintf(fi, '%s,evaluate_message,%s\n', name, strtrim(regexprep(ME.message, '[\s,]+', ' ')));
    end
    warning(w); warning('on', 'MATLAB:nearlySingularMatrix');
    if strcmp(name, 'dennis')
        o = options_; o.loglinear = true;
        initialization_message('loglinear', M_, o, fi);
        o = options_; o.instruments = {'nope'};
        initialization_message('unknown_instrument', M_, o, fi);
        clear discretionary_policy_1
        o = options_; o.order = 2;
        [~, oo2, o2] = discretionary_policy(M_, o, oo_, {});
        fprintf(fi, 'initialization,order2_gap,%g\n', max(max(abs([oo2.dr.ghx oo2.dr.ghu] - [dr.ghx dr.ghu]))));
        fprintf(fi, 'initialization,order2_order_after,%d\n', o2.order);
    end
end
fclose(fv); fclose(fi); fclose(fp);
fprintf('make_fixtures: done\n');

function initialization_message(kind, M_, options_, fi)
    message = 'no error';
    try
        discretionary_policy_initialization(M_, options_);
    catch ME
        message = strtrim(regexprep(ME.message, '[\s,]+', ' '));
    end
    fprintf(fi, 'initialization,%s,%s\n', kind, message);
end

function rowe(object, var, value, fv, name)
    if ~isreal(value)
        fx('row', fv, sprintf('%s,%s_imaginary,%s', name, object, var), imag(value));
        value = real(value);
    end
    fx('row', fv, sprintf('%s,%s,%s', name, object, var), value);
end
