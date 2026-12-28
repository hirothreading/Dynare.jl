% What MATLAB Dynare 7.2 does with inputs that Dynare.jl rejects or treats otherwise (README.md): writes matlab_behaviour.txt, the error message (or the
% result) of small variations of one linear model. Run it through run_matlab.sh make_behaviour. test_gmm_smm.jl reads the messages.
stock_status = use_stock_dynare72();
fid = fopen(fullfile(getenv('OUT_DIR'), 'matlab_behaviour.txt'), 'w');
fx('header', fid, 'method_of_moments(mom_method = GMM or SMM): variations of one model, one line each: name | outcome', 'make_behaviour.m', stock_status);
% the data of the variations: no random numbers
t = (1:60)';
X = [sin(t) + 0.3*cos(2.1*t), cos(1.7*t) + 0.5*sin(t)];
f = fopen('b_data.csv', 'w'); fprintf(f, 'y,c\n'); fprintf(f, '%.10g,%.10g\n', X'); fclose(f);
weighting_matrix = eye(3); save('b_eye3.mat', 'weighting_matrix');
weighting_matrix = -eye(4); save('b_negative.mat', 'weighting_matrix');
other = 1; save('b_other.mat', 'other');
estimated = 'estimated_params; rho, 0.8, 0, 0.99; stderr u, 1.5, 0, 10; end;';
moments = 'matched_moments; y*y; c*c; y*c(-1); c; end;';
gmm = 'method_of_moments(mom_method = GMM, datafile = ''b_data.csv'', mode_compute = 0, nograph);';
smm = strrep(gmm, 'GMM', 'SMM');
option = @(command, s) strrep(command, 'nograph', ['nograph, ' s]);
prior = 'estimated_params; rho, 0.8, 0, 0.99, beta_pdf, 0.7, 0.1; stderr u, 1.5, 0, 10, gamma_pdf, 1.5, 0.5; end;';
cases = {
    'reference', estimated, moments, gmm
    'reference_smm', estimated, moments, smm
    'order2_linear', estimated, moments, option(gmm, 'order = 2, pruning')
    'order2_linear_smm', estimated, moments, option(smm, 'order = 2, pruning')
    'order3', estimated, moments, option(gmm, 'order = 3, pruning')
    'order4', estimated, moments, option(gmm, 'order = 4, pruning')
    'k_order_solver', estimated, moments, option(gmm, 'k_order_solver')
    'hp_filter', estimated, moments, option(gmm, 'hp_filter = 1600')
    'one_sided_hp_filter', estimated, moments, option(gmm, 'one_sided_hp_filter = 1600')
    'bandpass_filter', estimated, moments, option(gmm, 'bandpass_filter = [6, 32]')
    'bandpass_default', estimated, moments, option(smm, 'bandpass_filter')
    'two_filters', estimated, moments, option(smm, 'hp_filter = 1600, one_sided_hp_filter = 1600')
    'no_matched_moments', estimated, '', gmm
    'not_observed', estimated, strrep(moments, 'c; end;', 'x; end;'), gmm
    'third_moment', estimated, strrep(moments, 'y*y;', 'y^3;'), gmm
    'mixed_priors', strrep(estimated, 'stderr u, 1.5, 0, 10;', 'stderr u, 1.5, 0, 10, gamma_pdf, 1.5, 0.5;'), moments, gmm
    'measurement_error', strrep(estimated, 'end;', 'stderr y, 0.1, 0, 1; end;'), moments, gmm
    'calibrated_measurement_error', ['shocks; var y; stderr 0.5; end; ' estimated], moments, gmm
    'not_initialized', strrep(estimated, 'rho, 0.8, 0, 0.99;', 'rho, , 0, 0.99;'), moments, gmm
    'outside_bounds', strrep(estimated, 'rho, 0.8, 0, 0.99;', 'rho, 0.995, 0, 0.99;'), moments, gmm
    'few_moments', estimated, 'matched_moments; y*y; end;', gmm
    'two_blocks', estimated, [moments ' matched_moments; y*y; c*c; c*c(-1); end;'], gmm
    'just_identified', estimated, 'matched_moments; y*y; c*c; end;', gmm
    'nobs_vector', estimated, moments, option(gmm, 'nobs = [40:50]')
    'nobs_too_large', estimated, moments, option(gmm, 'nobs = 100')
    'no_datafile', estimated, moments, strrep(gmm, 'datafile = ''b_data.csv'', ', '')
    'weights_size', estimated, moments, option(gmm, 'weighting_matrix = [''b_eye3.mat'']')
    'weights_negative', estimated, moments, option(gmm, 'weighting_matrix = [''b_negative.mat'']')
    'weights_name', estimated, moments, option(gmm, 'weighting_matrix = [''b_other.mat'']')
    'bad_start', strrep(estimated, 'rho, 0.8, 0, 0.99;', 'rho, 1.2, 0, 2;'), moments, gmm
    'penalized_no_prior', estimated, moments, option(gmm, 'penalized_estimator')
    'prior', prior, moments, gmm
    'prior_mh_replic', prior, moments, option(gmm, 'mh_replic = 100')
    'mh_replic', estimated, moments, option(gmm, 'mh_replic = 100')
    'search', estimated, moments, strrep(gmm, 'mode_compute = 0', 'mode_compute = 4, additional_optimizer_steps = [5]')
    'smm_correlation_bounds', strrep(estimated, 'end;', 'corr e, u, 0.1, -3, 3; end;'), moments, smm
    };
for k = 1:size(cases, 1)
    name = ['b_' cases{k, 1}];
    f = fopen([name '.mod'], 'w');
    fprintf(f, 'var y c x; varexo e u; parameters rho a;\nrho = 0.9; a = 0.5;\nmodel(linear); y = rho*y(-1)+e; c = a*y+0.3*c(-1)+u; x = 0.2*y; end;\n');
    fprintf(f, 'shocks; var e = 1; var u; stderr 2; end;\nvarobs y c;\n%s\n%s\n%s\n', cases{k, 2:4});
    fclose(f);
    clear global M_ oo_ options_ estim_params_ bayestopt_
    try
        evalc('dynare(name, ''noclearall'', ''nograph'')');
        r = load(fullfile(name, 'method_of_moments', [name '_mom_results.mat']), 'oo_', 'options_mom_');
        m = r.oo_.mom;
        J = 'none';
        if ~isempty(m.J_test), J = sprintf('%.17g', m.J_test.j_stat); end
        outcome = sprintf('runs: data = %s; Q = %.17g; J = %s; model = %s', mat2str(m.data_moments', 17), m.Q, J, mat2str(m.model_moments', 17));
    catch e
        outcome = ['error: ' strtrim(regexprep(e.message, '\s+', ' '))];
    end
    fprintf(fid, '%s | %s\n', cases{k, 1}, outcome);
end
copyfile('b_data.csv', fullfile(getenv('OUT_DIR'), 'behaviour_data.csv'));
fclose(fid);
fprintf('make_behaviour: done\n');
