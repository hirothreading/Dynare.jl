% Records what MATLAB Dynare 7.2 does in cases that Dynare.jl does not replicate (README.md): a
% correlation of measurement errors with a variable that is not observed (#418), a measurement error on a
% variable that is not observed, and calib_smoother(parameter_set=prior_mode) with a uniform prior (#983).
% Run it through run_matlab.sh record_behaviour. Output (OUT_DIR): behaviour.txt (plain text).
addpath(pwd);
outdir = getenv('OUT_DIR');
assert(~isempty(outdir), 'OUT_DIR is not set');
global M_ options_ oo_ estim_params_ bayestopt_
f = fopen(fullfile(outdir, 'behaviour.txt'), 'w');
fprintf(f, 'Written by record_behaviour.m; do not edit.\n');
fprintf(f, 'Dynare %s, MATLAB %s, %s, %s\n', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));

% #418 and the measurement error on an unobserved variable
for c = {'ps_me_unobs2', 'ps_me_unobs1', 'ps_me_unobs12', 'ps_me_stderr_unobs'}
    vname = c{1};
    fprintf(f, '\n== %s\n', vname);
    try
        dynare(vname, 'noclearall', 'nograph');
        options_.datafile = 'usmodel_data.csv';
        options_.first_obs = 1;
        options_.mode_compute = 0;
        if isempty(oo_.steady_state), oo_.steady_state = zeros(M_.endo_nbr, 1); end
        if isempty(oo_.exo_steady_state), oo_.exo_steady_state = zeros(M_.exo_nbr, 1); end
        [dataset_, dataset_info, xparam1, ~, M0, options0, oo0, ep0, bt0, bounds] = ...
            dynare_estimation_init({}, M_.fname, [], M_, options_, oo_, estim_params_, bayestopt_);
        options0 = select_qz_criterium_value(options0);
        options0.riccati_tol = -1;
        fprintf(f, 'estim_params_.corrn = %s\n', mat2str(ep0.corrn));
        if isfield(ep0, 'corrn_observable_correspondence')
            fprintf(f, 'corrn_observable_correspondence = %s\n', mat2str(ep0.corrn_observable_correspondence));
        end
        fprintf(f, 'parameter names: %s\n', strjoin(bt0.name(1:min(end, 9))', ' | '));
        fprintf(f, 'H before set_all_parameters (calibration): %s\n', mat2str(M0.H, 17));
        M1 = set_all_parameters(xparam1, ep0, M0);
        fprintf(f, 'H after set_all_parameters at the initial values: %s\n', mat2str(M1.H, 17));
        fprintf(f, 'Correlation_matrix_ME after set_all_parameters: %s\n', mat2str(M1.Correlation_matrix_ME, 17));
        [fval, info] = dsge_likelihood(xparam1, dataset_, dataset_info, options0, M0, ep0, bt0, bounds, ...
                                       oo0.dr, oo0.steady_state, oo0.exo_steady_state, oo0.exo_det_steady_state);
        fprintf(f, 'dsge_likelihood at the initial values: info %d, minus log posterior %.17g\n', info(1), fval);
    catch e
        fprintf(f, 'ERROR (%s): %s\n', e.identifier, e.message);
        for k = 1:min(3, numel(e.stack))
            fprintf(f, '   at %s line %d\n', e.stack(k).name, e.stack(k).line);
        end
    end
end

% #983: calib_smoother(parameter_set=prior_mode) with a uniform prior (crhoms)
fprintf(f, '\n== ps_uniform: calib_smoother(datafile=usmodel_data.csv, first_obs=1, parameter_set=prior_mode) y\n');
try
    dynare('ps_uniform', 'noclearall', 'nograph');
    k = find(strcmp(bayestopt_.name, 'crhoms'));
    fprintf(f, 'bayestopt_.p5 (prior mode) of crhoms: %.17g; pshape %d, p6 %.17g, p7 %.17g\n', bayestopt_.p5(k), ...
            bayestopt_.pshape(k), bayestopt_.p6(k), bayestopt_.p7(k));
    fprintf(f, 'number of NaN in bayestopt_.p5: %d of %d\n', sum(isnan(bayestopt_.p5)), numel(bayestopt_.p5));
    fprintf(f, 'M_.params(crhoms) after the command: %.17g\n', M_.params(strcmp(M_.param_names, 'crhoms')));
    if isfield(oo_, 'SmoothedVariables') && isfield(oo_.SmoothedVariables, 'y')
        y = oo_.SmoothedVariables.y;
        fprintf(f, 'oo_.SmoothedVariables.y: %d values, %d NaN, first %.17g, last %.17g\n', numel(y), sum(isnan(y)), y(1), y(end));
    else
        fprintf(f, 'oo_.SmoothedVariables.y: absent\n');
    end
catch e
    fprintf(f, 'ERROR (%s): %s\n', e.identifier, e.message);
    for k = 1:min(4, numel(e.stack))
        fprintf(f, '   at %s line %d\n', e.stack(k).name, e.stack(k).line);
    end
end
fclose(f);
