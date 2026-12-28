% What MATLAB Dynare 7.2 does where identification fails or gives a doubtful result, and in a few places where its behaviour isn't in the manual (README.md).
% Run it through run_matlab.sh make_behaviour. It writes matlab_behaviour.txt in OUT_DIR: for each case the options and MATLAB's error message, or what the
% command printed. No expected value is typed in: the test compares Dynare.jl with the decisions listed in the README.
stock = use_stock_dynare72();
fo = fopen(fullfile(getenv('OUT_DIR'), 'matlab_behaviour.txt'), 'w');
fx('header', fo, 'What identification does in MATLAB where it fails or is doubtful.', 'make_behaviour.m', stock);
one = ['var y x; varexo e; parameters rho mu; rho = 0.5; mu = 0.2;' newline 'model; y = rho*y(-1) + mu + e; x = y; end;' newline ...
       'steady_state_model; y = mu/(1-rho); x = y; end;' newline 'shocks; var e; stderr 0.1; end;' newline 'varobs y;' newline];
single = ['var y; varexo e; parameters rho mu; rho = 0.5; mu = 0.2;' newline 'model; y = rho*y(-1) + mu + e; end;' newline ...
          'steady_state_model; y = mu/(1-rho); end;' newline 'shocks; var e; stderr 0.1; end;' newline 'varobs y;' newline];
prior = @(p) ['estimated_params; ' p ' end;' newline];
% (names that are not those of parameters: the driver of a model assigns its parameters to variables of the workspace)
prior_rho = 'rho, beta_pdf, 0.5, 0.1;';
prior_unstable = 'rho, normal_pdf, 1.5, 0.01;';
cases = {
    'unit_root_in_a_observed_variable', fileread('ident_unit_root_levels.mod'), 'diffuse_filter, prior_trunc=0, no_identification_strength';
    'unit_root_without_diffuse_filter', fileread('ident_unit_root.mod'), 'prior_trunc=0, no_identification_strength';
    'unit_root_autocorrelations', fileread('ident_unit_root_levels.mod'), 'diffuse_filter, prior_trunc=0, no_identification_strength, useautocorr=1';
    'subsets_one_parameter', [one prior(prior_rho)], 'no_identification_strength, checks_via_subsets=1';
    'one_parameter', [one prior(prior_rho)], 'no_identification_strength, advanced=1';
    'two_parameters_advanced', [one prior([prior_rho 'mu, normal_pdf, 0.2, 0.1;'])], 'no_identification_strength, advanced=1, max_dim_cova_group=5';
    'one_endogenous_variable', [single prior(prior_rho)], 'no_identification_strength';
    'subsets_moments_skipped', fileread('fwd_varobs_x.mod'), 'no_identification_strength, checks_via_subsets=1, tol_rank=1e-9';
    'subsets_spectrum_robust', fileread('as2007_QT.mod'), 'no_identification_strength, checks_via_subsets=1, max_dim_subsets_groups=2, grid_nbr=100';
    'load_ident_files', [one prior(prior_rho)], 'no_identification_strength, load_ident_files=1';
    'no_solution_at_the_prior_mean', [one prior(prior_unstable)], 'no_identification_strength';
    'no_varobs', strrep([one prior(prior_rho)], 'varobs y;', ''), 'no_identification_strength';
    'measurement_error', [one prior([prior_rho 'stderr y, inv_gamma_pdf, 0.1, 0.01;'])], 'no_identification_strength';
    'tolerances', [one prior(prior_rho)], 'no_identification_strength, tol_deriv=0, tol_sv=1, tol_rank=1.23456789e-9';
    'moments_and_reducedform_switches', [one prior(prior_rho)], 'no_identification_moments, no_identification_reducedform, no_identification_minimal, no_identification_spectrum';
    };
for k = 1:size(cases, 1)
    [name, text, options] = deal(cases{k, :});
    before = '';
    if strcmp(name, 'load_ident_files'), before = ['identification(no_identification_strength);' newline]; end
    fid = fopen([name '.mod'], 'w');
    fwrite(fid, [text newline before 'verbatim;' newline 'options_ident = struct(); options_.nograph = 1; rng(1); fprintf(''\n#####\n'');' newline 'end;' newline 'identification(' options ');' newline]);
    fclose(fid);
    fx('clear');
    clear lyapunov_symm dyn_first_order_solver
    ME = [];
    out = evalc('try, dynare(name, ''noclearall'', ''nolog'', ''nograph'', ''params_derivs_order=1''); catch ME, end');
    out = regexprep(out, '[\x08]+', '');
    out = regexprep(out, 'Brute force collinearity for \d+ parameters\. +\d+% done', '');
    printed = regexp(out, '#####\n(.*)', 'tokens', 'once');
    if isempty(printed), printed = {''}; end
    fprintf(fo, '\n===== %s: identification(%s)\n', name, options);
    if ~isempty(ME)
        where = '';
        if ~isempty(ME.stack), where = sprintf(' [%s:%d]', ME.stack(1).name, ME.stack(1).line); end
        fprintf(fo, 'ERROR%s: %s\n', where, strtrim(regexprep(ME.message, '\s+', ' ')));
    end
    fprintf(fo, '%s\n', strtrim(regexprep(printed{1}, 'Total computing time.*|Note: .*', '')));
end
% the LaTeX table of the options tex and advanced, without its date
name = 'tex_table';
fid = fopen([name '.mod'], 'w');
fwrite(fid, [one prior([prior_rho 'mu, normal_pdf, 0.2, 0.1;']) 'identification(no_identification_strength, advanced=1, tex, nograph);' newline]);
fclose(fid);
fx('clear');
evalc('dynare(name, ''noclearall'', ''nolog'', ''nograph'', ''params_derivs_order=1'')');
table = fileread(fullfile(name, 'identification', [name '_collin_patterns_prior_mean_1.tex']));
fprintf(fo, '\n===== %s: identification(no_identification_strength, advanced=1, tex)\n%s', name, regexprep(table, '(?m)^% \d\d-\w+-\d+ .*?$', '% DATE'));
fclose(fo);
fprintf('make_behaviour: done\n');
