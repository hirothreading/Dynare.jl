% What MATLAB Dynare 7.2 does with variations of the options of GMM's analytic derivatives at orders 2 and 3 (README.md; order 1: ../mom_analytic): writes matlab_behaviour.txt, one line for each variation of a
% small nonlinear model: the error message, or the estimates (mode), their standard errors (std), Q and the J statistic. Run it through run_matlab.sh make_behaviour. test_mom_analytic23.jl reads it.
% No value is typed in here but the models. Column 2 of the cases: the files of Dynare that run (corrected_moments.m). ONLY=name1,name2: some of the variations (make_behaviour_noise.m).
stock_status = use_stock_dynare72();
% one MATLAB process for each kind of files, FILES (run_matlab.sh)
append = ismember(getenv('FILES'), {'verbosity', 'corrected'});
mode = 'wa';
fid = fopen(fullfile(getenv('OUT_DIR'), 'matlab_behaviour.txt'), mode(1 + append));
if ~append, fx('header', fid, 'method_of_moments with analytic derivatives: variations of one model, one line each: name | files | outcome', 'make_behaviour.m', stock_status); end
% the data of the variations: no random numbers
t = (1:60)';
X = [sin(t) + 0.3*cos(2.1*t), cos(1.7*t) + 0.5*sin(t)];
f = fopen('b_data.csv', 'w'); fprintf(f, 'y,c\n'); fprintf(f, '%.10g,%.10g\n', X'); fclose(f);
copyfile('b_data.csv', fullfile(getenv('OUT_DIR'), 'behaviour_data.csv'));
estimated = 'estimated_params; rho, 0.8, 0, 0.99; stderr u, 1.5, 0, 10; end;';
shocks_only = 'estimated_params; stderr u, 1.5, 0, 10; stderr e, 1, 0, 10; end;';
three = 'estimated_params; rho, 0.8, 0, 0.99; stderr u, 1.5, 0, 10; corr e, v, 0.1, -1, 1; end;';
moments = 'matched_moments; y*y; c*c; y*c(-1); c; end;';
gmm = 'method_of_moments(mom_method = GMM, datafile = ''b_data.csv'', mode_compute = 0, nograph);';
option = @(command, s) strrep(command, 'nograph', ['nograph, ' s]);
% the searches: one stage, and smaller variances of u and v, with which the search ends in the interior (README.md)
small = 'shocks; var u; stderr 0.3; var v; stderr 0.2; end;';
interior = 'estimated_params; rho, 0.8, -0.95, 0.99; stderr e, 0.8, 0, 10; end;';
search = @(s) strrep(option(gmm, [s ', order = 2, weighting_matrix = [''IDENTITY_MATRIX'']']), 'mode_compute = 0, ', '');
none = '';
correlation = 'shocks; corr e, u = 0.3; end;';
% the steady state of c depends on both parameters; a block that sets a from rho
steady = 'steady_state_model; y = 0; x = 0; c = (a+rho+0.02)/0.5; end;';
sets_a = 'steady_state_model; a = 0.6*rho; y = 0; x = 0; c = (a+rho+0.02)/0.5; end;';
nonlinear = 'model; y = rho*y(-1)+e; c = a*exp(y)+0.3*c(-1)+0.2*(c(+1)+0.1*exp(y(+1)))+u+v+rho; x = 0.2*y; end;';
linear = 'model(linear); y = rho*y(-1)+e; c = a*(1+y)+0.3*c(-1)+0.2*(c(+1)+0.1*(1+y(+1)))+u+v+rho; x = 0.2*y; end;';
analytic = 'analytic_standard_errors';
estimated_a = strrep(estimated, 'end;', 'a, 0.5, 0, 1; end;');
cases = {
    'numerical', 'stock', nonlinear, steady, none, estimated, option(gmm, 'order = 2')
    'analytic', 'stock', nonlinear, steady, none, estimated, option(gmm, ['order = 2, ' analytic])
    'analytic_pruning', 'stock', nonlinear, steady, none, estimated, option(gmm, ['order = 2, pruning, ' analytic])
    'analytic_jacobian_no_search', 'stock', nonlinear, steady, none, estimated, option(gmm, 'order = 2, analytic_jacobian')
    'only_shocks', 'stock', nonlinear, steady, none, shocks_only, option(gmm, ['order = 2, ' analytic])
    'correlation', 'stock', nonlinear, steady, correlation, estimated, option(gmm, ['order = 2, ' analytic])
    'correlation_numerical', 'stock', nonlinear, steady, correlation, estimated, option(gmm, 'order = 2')
    'correlation_estimated', 'stock', nonlinear, steady, correlation, three, option(gmm, ['order = 2, ' analytic])
    'correlation_estimated_numerical', 'stock', nonlinear, steady, correlation, three, option(gmm, 'order = 2')
    'steady_state', 'stock', nonlinear, sets_a, none, estimated, option(gmm, ['order = 2, ' analytic])
    'steady_state_numerical', 'stock', nonlinear, sets_a, none, estimated, option(gmm, 'order = 2')
    'steady_state_estimated', 'stock', nonlinear, sets_a, none, estimated_a, option(gmm, ['order = 2, ' analytic])
    'k_order_solver', 'stock', nonlinear, steady, none, estimated, option(gmm, ['order = 2, k_order_solver, ' analytic])
    'order3_stock', 'stock', nonlinear, steady, none, estimated, option(gmm, ['order = 3, ' analytic])
    'order4', 'stock', nonlinear, steady, none, estimated, option(gmm, ['order = 4, ' analytic])
    'linear', 'stock', linear, steady, none, estimated, option(gmm, ['order = 2, ' analytic])
    'linear_order1', 'stock', linear, steady, none, estimated, option(gmm, analytic)
    'unit_root', 'stock', nonlinear, steady, none, strrep(estimated, 'rho, 0.8, 0, 0.99;', 'rho, 1, 0, 2;'), option(gmm, ['order = 2, qz_criterium = 1.000001, ' analytic])
    'measurement_error', 'stock', nonlinear, steady, none, strrep(estimated, 'end;', 'stderr y, 0.1, 0, 1; end;'), option(gmm, ['order = 2, ' analytic])
    'smm', 'stock', nonlinear, steady, none, estimated, option(strrep(gmm, 'GMM', 'SMM'), ['order = 2, ' analytic])
    'csminwel', 'stock', nonlinear, steady, small, interior, search('mode_compute = 4')
    'csminwel_analytic', 'stock', nonlinear, steady, small, interior, search('mode_compute = 4, analytic_jacobian, analytic_standard_errors')
    'csminwel_jacobian', 'stock', nonlinear, steady, small, interior, search('mode_compute = 4, analytic_jacobian')
    'csminwel_standard_errors', 'stock', nonlinear, steady, small, interior, search('mode_compute = 4, analytic_standard_errors')
    'newrat', 'stock', nonlinear, steady, small, interior, search('mode_compute = 5')
    'newrat_analytic', 'stock', nonlinear, steady, small, interior, search('mode_compute = 5, analytic_jacobian')
    'solvopt_analytic', 'stock', nonlinear, steady, small, interior, search('mode_compute = 101, analytic_jacobian')
    'k_order_solver_verbosity', 'verbosity', nonlinear, steady, none, estimated, option(gmm, ['order = 2, k_order_solver, ' analytic])
    'order3_verbosity', 'verbosity', nonlinear, steady, none, estimated, option(gmm, ['order = 3, ' analytic])
    'order3_numerical', 'verbosity', nonlinear, steady, none, estimated, option(gmm, 'order = 3')
    'order3_correlation_estimated_numerical', 'verbosity', nonlinear, steady, correlation, three, option(gmm, 'order = 3')
    'order3_steady_state_numerical', 'verbosity', nonlinear, sets_a, none, estimated, option(gmm, 'order = 3')
    'order3', 'corrected', nonlinear, steady, none, estimated, option(gmm, ['order = 3, ' analytic])
    'order3_correlation', 'corrected', nonlinear, steady, correlation, estimated, option(gmm, ['order = 3, ' analytic])
    'order3_correlation_estimated', 'corrected', nonlinear, steady, correlation, three, option(gmm, ['order = 3, ' analytic])
    'order3_steady_state', 'corrected', nonlinear, sets_a, none, estimated, option(gmm, ['order = 3, ' analytic])
    'linear_order3', 'corrected', linear, steady, none, estimated, option(gmm, ['order = 3, ' analytic])
    };
only = strsplit(getenv('ONLY'), ',');
for k = 1:size(cases, 1)
    if ~isempty(only{1}) && ~ismember(cases{k, 1}, only), continue, end
    if ~strcmp(cases{k, 2}, getenv('FILES')), continue, end
    name = ['b_' cases{k, 1}];
    f = fopen([name '.mod'], 'w');
    fprintf(f, 'var y c x; varexo e u v; parameters rho a;\nrho = 0.9; a = 0.5;\n%s\n', cases{k, 3});
    fprintf(f, 'shocks; var e = 1; var u; stderr 2; var v; stderr 0.7; end;\nvarobs y c;\n');
    fprintf(f, '%s\n%s\n%s\n%s\n%s\n', cases{k, 4:6}, moments, cases{k, 7});
    fclose(f);
    corrected_moments(cases{k, 2});
    clear global M_ oo_ options_ estim_params_ bayestopt_
    try
        text = evalc('dynare(name, ''noclearall'', ''nograph'')');
        folder = name;
        if ~isfile(fullfile(name, 'method_of_moments', [name '_mom_results.mat'])), folder = 'elsewhere'; end
        r = load(fullfile(folder, 'method_of_moments', [name '_mom_results.mat']), 'oo_', 'options_mom_');
        m = r.oo_.mom;
        kind = lower(r.options_mom_.mom.mom_method);
        outcome = sprintf('runs in %s: mode = %s; std = %s; Q = %.17g; J = %.17g; size of oo_.mom.model_moments_params_derivs = %s', strrep(folder, name, '<model>'), ...
                          flat(m.([kind '_mode'])), flat(m.([kind '_std_at_mode'])), m.Q, m.J_test.j_stat, mat2str(size(m.model_moments_params_derivs)));
        for message = {'dismissed', 'skipped', 'reset to -2', 'internally changes', 'using analytical Jacobian', 'standard errors: analytic'}
            if contains(text, message{1}), outcome = [outcome '; prints "' message{1} '"']; end %#ok<AGROW>
        end
    catch e
        outcome = ['error: ' strtrim(regexprep(e.message, '\s+', ' '))];
    end
    fprintf(fid, '%s | %s | %s\n', cases{k, 1:2}, outcome);
end
fclose(fid);
fprintf('make_behaviour: done\n');

function s = flat(m)
% the numbers of the fields of display_estimation_results_table.m, by name
s = '';
for f = {'shocks_std', 'shocks_corr', 'parameters'}
    if ~isfield(m, f{1}), continue, end
    for n = fieldnames(m.(f{1}))', s = [s ' ' f{1} '.' n{1} ' ' sprintf('%.17g', m.(f{1}).(n{1}))]; end %#ok<AGROW>
end
s = strtrim(s);
end
