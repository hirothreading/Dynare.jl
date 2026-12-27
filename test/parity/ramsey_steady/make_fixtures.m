% MATLAB Dynare 7.2 reference fixtures for the steady state (and the first-order decision rules) of models with
% ramsey_model (README.md). Run through run_matlab.sh, in a temporary folder, on the stock Dynare 7.2 files. Runs
% every case of cases.csv (case,modfile,defines) with dynare(); no expected value is typed in.
%
% Output (OUT_DIR):
%   fixtures.csv  ragged rows without header: case,object,name,v1,... (%.17g)
%                 steady_state,<var>  oo_.steady_state at the end of the run (what steady computed; the values of
%                                     initval if there is no steady command)
%                 dr_ys,<var>         oo_.dr.ys: the steady state that stoch_simul computed again from it (resol.m)
%                 ghx,<var> / ghu,<var>  rows of oo_.dr.ghx (columns: the state variables, names in info.csv) and
%                                     oo_.dr.ghu
%                 param,<name>        M_.params
%   info.csv      case,kind,value: failed (0/1); message (of the error); info (the code of get_error_message.m whose
%                 text the message is); states (names of the state variables, separated by spaces); sizes
%                 (ramsey_orig_endo_nbr ramsey_orig_eq_nbr orig_endo_nbr endo_nbr); maxit (options_.steady.maxit
%                 options_.ramsey.maxit)
stock = use_stock_dynare72();
outdir = getenv('OUT_DIR');
global M_ oo_ options_
lines = strsplit(strtrim(fileread('cases.csv')), newline);
only = getenv('ONLY');
fv = fopen(fullfile(outdir, 'fixtures.csv'), 'w');
fi = fopen(fullfile(outdir, 'info.csv'), 'w');
fx('header', fv, 'Ramsey steady state and decision rules, ragged rows without header: case,object,name,values.', 'make_fixtures.m', stock);
fx('header', fi, 'Information on the Ramsey steady-state runs: case,kind,value.', 'make_fixtures.m', stock);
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
    if isempty(M_) || ~isfield(M_, 'endo_nbr')
        fprintf(fi, '%s,message,%s\n', name, message);
        continue
    end
    fprintf(fi, '%s,sizes,%d %d %d %d\n', name, M_.ramsey_orig_endo_nbr, M_.ramsey_orig_eq_nbr, M_.orig_endo_nbr, M_.endo_nbr);
    fprintf(fi, '%s,maxit,%d %d\n', name, options_.steady.maxit, options_.ramsey.maxit);
    if failed
        fprintf(fi, '%s,message,%s\n', name, message);
        code = NaN;
        for c = [19 21:25 81:87]
            if strcmp(message, strtrim(regexprep(get_error_message([c NaN], options_), '[\s,]+', ' '))), code = c; end
        end
        fprintf(fi, '%s,info,%d\n', name, code);
        continue
    end
    for i = 1:M_.endo_nbr
        fx('row', fv, sprintf('%s,steady_state,%s', name, M_.endo_names{i}), oo_.steady_state(i));
    end
    for i = 1:M_.param_nbr
        fx('row', fv, sprintf('%s,param,%s', name, M_.param_names{i}), M_.params(i));
    end
    if isfield(oo_, 'dr') && isfield(oo_.dr, 'ghx')
        fprintf(fi, '%s,states,%s\n', name, strjoin(M_.endo_names(oo_.dr.order_var(M_.nstatic + (1:M_.nspred)))', ' '));
        for i = 1:M_.endo_nbr
            fx('row', fv, sprintf('%s,dr_ys,%s', name, M_.endo_names{i}), oo_.dr.ys(i));
            fx('row', fv, sprintf('%s,ghx,%s', name, M_.endo_names{i}), oo_.dr.ghx(oo_.dr.inv_order_var(i), :));
            fx('row', fv, sprintf('%s,ghu,%s', name, M_.endo_names{i}), oo_.dr.ghu(oo_.dr.inv_order_var(i), :));
        end
    end
end
fclose(fv); fclose(fi);
fprintf('make_fixtures: done\n');
