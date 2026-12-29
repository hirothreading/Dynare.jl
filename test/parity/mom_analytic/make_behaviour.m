% What MATLAB Dynare 7.2 does with variations of the options of GMM's analytic derivatives (README.md): writes matlab_behaviour.txt, one line for each variation of a
% small linear model: the error message, or the estimates (mode), their standard errors (std), Q and the J statistic. Run it through run_matlab.sh make_behaviour.
% test_mom_analytic.jl reads it. No value is typed in here but the models. ONLY=name1,name2: some of the variations (make_behaviour_noise.m).
stock_status = use_stock_dynare72();
fid = fopen(fullfile(getenv('OUT_DIR'), 'matlab_behaviour.txt'), 'w');
fx('header', fid, 'method_of_moments with analytic derivatives: variations of one model, one line each: name | outcome', 'make_behaviour.m', stock_status);
% the data of the variations: no random numbers
t = (1:60)';
X = [sin(t) + 0.3*cos(2.1*t), cos(1.7*t) + 0.5*sin(t)];
f = fopen('b_data.csv', 'w'); fprintf(f, 'y,c\n'); fprintf(f, '%.10g,%.10g\n', X'); fclose(f);
copyfile('b_data.csv', fullfile(getenv('OUT_DIR'), 'behaviour_data.csv'));
estimated = 'estimated_params; rho, 0.8, 0, 0.99; stderr u, 1.5, 0, 10; end;';
three = 'estimated_params; rho, 0.8, 0, 0.99; stderr u, 1.5, 0, 10; corr e, v, 0.1, -1, 1; end;';
moments = 'matched_moments; y*y; c*c; y*c(-1); c; end;';
gmm = 'method_of_moments(mom_method = GMM, datafile = ''b_data.csv'', mode_compute = 0, nograph);';
option = @(command, s) strrep(command, 'nograph', ['nograph, ' s]);
% the searches: one stage, and smaller variances of u and v, with which the search ends in the interior (README.md)
small = 'shocks; var u; stderr 0.3; var v; stderr 0.2; end;';
interior = 'estimated_params; rho, 0.8, -0.95, 0.99; stderr e, 0.8, 0, 10; end;';
search = @(s) strrep(option(gmm, [s ', weighting_matrix = [''IDENTITY_MATRIX'']']), 'mode_compute = 0, ', '');
none = '';
correlation = 'shocks; corr e, u = 0.3; end;';
% (a steady_state_model block that sets a from rho; the steady state of c depends on both)
sets_a = 'steady_state_model; a = 0.6*rho; y = 0; x = 0; c = (a+rho)/(1-0.3); end;';
level = 'model(linear); y = rho*y(-1)+e; c = a*y+0.3*c(-1)+u+v+a+rho; x = 0.2*y; end;';
cases = {
    'numerical', none, estimated, moments, gmm
    'analytic', none, estimated, moments, option(gmm, 'analytic_standard_errors')
    'analytic_jacobian_no_search', none, estimated, moments, option(gmm, 'analytic_jacobian')
    'csminwel', small, interior, moments, search('mode_compute = 4')
    'csminwel_analytic', small, interior, moments, search('mode_compute = 4, analytic_jacobian, analytic_standard_errors')
    'newrat', small, interior, moments, search('mode_compute = 5')
    'newrat_analytic', small, interior, moments, search('mode_compute = 5, analytic_jacobian')
    'solvopt_analytic', small, interior, moments, search('mode_compute = 101, analytic_jacobian')
    'smm', none, estimated, moments, option(strrep(gmm, 'GMM', 'SMM'), 'analytic_standard_errors')
    'smm_jacobian', none, estimated, moments, option(strrep(gmm, 'GMM', 'SMM'), 'analytic_jacobian')
    'penalized_objective', none, estimated, moments, option(gmm, 'use_penalized_objective_for_hessian')
    'dirname', none, estimated, moments, option(gmm, 'dirname = ''elsewhere''')
    'only_shocks', none, 'estimated_params; stderr u, 1.5, 0, 10; stderr e, 1, 0, 10; end;', moments, option(gmm, 'analytic_standard_errors')
    'correlation', correlation, estimated, moments, option(gmm, 'analytic_standard_errors')
    'correlation_numerical', correlation, estimated, moments, gmm
    'correlation_estimated', correlation, three, moments, option(gmm, 'analytic_standard_errors')
    'correlation_estimated_numerical', correlation, three, moments, gmm
    'steady_state', sets_a, estimated, moments, option(gmm, 'analytic_standard_errors')
    'steady_state_numerical', sets_a, estimated, moments, gmm
    'steady_state_estimated', sets_a, strrep(estimated, 'end;', 'a, 0.5, 0, 1; end;'), moments, option(gmm, 'analytic_standard_errors')
    'steady_state_estimated_jacobian', sets_a, strrep(estimated, 'end;', 'a, 0.5, 0, 1; end;'), moments, search('mode_compute = 4, analytic_jacobian')
    'unit_root', none, strrep(estimated, 'rho, 0.8, 0, 0.99;', 'rho, 1, 0, 2;'), moments, option(gmm, 'analytic_standard_errors, qz_criterium = 1.000001')
    };
only = strsplit(getenv('ONLY'), ',');
for k = 1:size(cases, 1)
    if ~isempty(only{1}) && ~ismember(cases{k, 1}, only), continue, end
    name = ['b_' cases{k, 1}];
    f = fopen([name '.mod'], 'w');
    fprintf(f, 'var y c x; varexo e u v; parameters rho a;\nrho = 0.9; a = 0.5;\n%s\n', level);
    fprintf(f, 'shocks; var e = 1; var u; stderr 2; var v; stderr 0.7; end;\nvarobs y c;\n');
    if ~startsWith(cases{k, 2}, 'steady'), fprintf(f, 'steady_state_model; y = 0; x = 0; c = (a+rho)/(1-0.3); end;\n'); end
    fprintf(f, '%s\n%s\n%s\n%s\n', cases{k, 2:5});
    fclose(f);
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
    fprintf(fid, '%s | %s\n', cases{k, 1}, outcome);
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
