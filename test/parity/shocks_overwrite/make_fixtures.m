% MATLAB Dynare 7.2 reference fixtures for shocks(overwrite) and mshocks(overwrite) (README.md): the matrices the
% shocks blocks leave (M_.Sigma_e, M_.Correlation_matrix, M_.H, M_.Correlation_matrix_ME, M_.sigma_e_is_diagonal,
% M_.det_shocks) and one downstream object per case: the theoretical moments and conditional variance
% decomposition of stoch_simul (small model), and the log likelihood at fixed parameters (Smets and Wouters
% (2007) with measurement errors: dynare_estimation_init, set_all_parameters and dsge_likelihood with
% riccati_tol = -1 at the calibration and at the initial values of estimated_params, as
% ../priors_shocks/make_fixtures.m). No OccBin, no MCMC: the stock-7.2 switch (../_common/use_stock_dynare72.m)
% is not needed. Run it through run_matlab.sh. Uses MATLAB Dynare 7.2 routines only; no expected value is typed in.
%
% Output (OUT_DIR): fixtures.csv (run,point,quantity,name,name2,value; %.17g). point is empty for what the shocks
% blocks leave and for stoch_simul's results; det_shock rows: name = the exogenous variable, name2 =
% 'type:periods', value = the value.
addpath(pwd);
outdir = getenv('OUT_DIR');
assert(~isempty(outdir), 'OUT_DIR is not set');
global M_ options_ oo_ estim_params_ bayestopt_
f = fopen(fullfile(outdir, 'fixtures.csv'), 'w');
fprintf(f, '# shocks(overwrite) (test/parity/shocks_overwrite/README.md): written by make_fixtures.m\n');
fprintf(f, '# Dynare %s, MATLAB %s, %s, %s\n', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
fprintf(f, 'run,point,quantity,name,name2,value\n');
runs = {'so_noow', 'so_ow', 'so_ow_det', 'so_mshocks', 'so_sw_noow', 'so_sw_ow', 'so_ow_partial', 'so_mccandless'};
for ir = 1:numel(runs)
    name = runs{ir};
    evalin('base', 'clear global M_ oo_ options_ estim_params_ bayestopt_');
    global M_ options_ oo_ estim_params_ bayestopt_ %#ok<REDEFGL>
    dynare(name, 'noclearall', 'nograph');
    exo = M_.exo_names;
    vo = {}; if isfield(options_, 'varobs'), vo = options_.varobs; end
    for i = 1:M_.exo_nbr
        for j = 1:M_.exo_nbr
            row(f, name, '', 'Sigma_e', exo{i}, exo{j}, M_.Sigma_e(i, j));
            row(f, name, '', 'Correlation_matrix', exo{i}, exo{j}, M_.Correlation_matrix(i, j));
        end
    end
    % a shocks(overwrite) block without measurement-error statements leaves M_.H = 0 and
    % M_.Correlation_matrix_ME = 1 (1 x 1): their entries are written as they are, with their sizes
    row(f, name, '', 'H_size', '', '', size(M_.H, 1));
    row(f, name, '', 'Correlation_matrix_ME_size', '', '', size(M_.Correlation_matrix_ME, 1));
    for i = 1:min(numel(vo), size(M_.H, 1))
        for j = 1:min(numel(vo), size(M_.H, 2))
            row(f, name, '', 'H', vo{i}, vo{j}, M_.H(i, j));
        end
    end
    for i = 1:min(numel(vo), size(M_.Correlation_matrix_ME, 1))
        for j = 1:min(numel(vo), size(M_.Correlation_matrix_ME, 2))
            row(f, name, '', 'Correlation_matrix_ME', vo{i}, vo{j}, M_.Correlation_matrix_ME(i, j));
        end
    end
    row(f, name, '', 'sigma_e_is_diagonal', '', '', double(M_.sigma_e_is_diagonal));
    row(f, name, '', 'det_shocks_nbr', '', '', numel(M_.det_shocks));
    for k = 1:numel(M_.det_shocks)
        s = M_.det_shocks(k);
        row(f, name, '', 'det_shock', exo{s.exo_id}, sprintf('%s:%s', s.type, num2str(s.periods)), s.value);
    end
    if isfield(oo_, 'var') && ~isempty(oo_.var)
        en = M_.endo_names(1:M_.orig_endo_nbr);
        for i = 1:numel(en)
            for j = 1:numel(en)
                row(f, name, '', 'var', en{i}, en{j}, oo_.var(i, j));
            end
        end
        C = oo_.conditional_variance_decomposition;   % variables x steps x shocks (of the last stoch_simul)
        for i = 1:numel(en)
            for h = 1:size(C, 2)
                for s = 1:size(C, 3)
                    row(f, name, '', 'cvd', en{i}, sprintf('%s:%d', exo{s}, h), C(i, h, s));
                end
            end
        end
    end
    if ~startsWith(name, 'so_sw'), continue, end
    % the log likelihood at fixed parameters (as ../priors_shocks/make_fixtures.m)
    options_.datafile = 'usmodel_data.csv';
    options_.first_obs = 1;
    options_.mode_compute = 0;
    [dataset_, dataset_info, xparam1, ~, M0, options0, oo0, ep0, bt0, bounds] = ...
        dynare_estimation_init({}, M_.fname, [], M_, options_, oo_, estim_params_, bayestopt_);
    options0 = select_qz_criterium_value(options0);
    options_full = options0;
    options_full.riccati_tol = -1;
    names = bt0.name(:);
    x_calib = get_all_parameters(ep0, M0);
    points = {'calibration', x_calib(:); 'initial', xparam1(:)};
    for ip = 1:size(points, 1)
        pname = points{ip, 1};
        x = points{ip, 2};
        for i = 1:numel(names), row(f, name, pname, 'param', names{i}, '', x(i)); end
        M1 = set_all_parameters(x, ep0, M0);
        for i = 1:M_.exo_nbr
            for j = 1:M_.exo_nbr
                row(f, name, pname, 'Sigma_e', exo{i}, exo{j}, M1.Sigma_e(i, j));
            end
        end
        for i = 1:numel(vo)
            for j = 1:numel(vo)
                row(f, name, pname, 'H', vo{i}, vo{j}, M1.H(i, j));
            end
        end
        lprior = priordens(x, bt0.pshape, bt0.p6, bt0.p7, bt0.p3, bt0.p4);
        [fval, info] = dsge_likelihood(x, dataset_, dataset_info, options_full, M0, ep0, bt0, bounds, ...
                                       oo0.dr, oo0.steady_state, oo0.exo_steady_state, oo0.exo_det_steady_state);
        row(f, name, pname, 'info', '', '', info(1));
        if info(1) == 0
            row(f, name, pname, 'loglik', '', '', -fval - lprior);
        end
        fprintf('POINT %s %s: info %d, log likelihood %.17g\n', name, pname, info(1), -fval - lprior);
    end
end
fclose(f);
disp('make_fixtures: done');

function row(f, run, point, quantity, name, name2, value)
fprintf(f, '%s,%s,%s,"%s","%s",%.17g\n', run, point, quantity, name, name2, value);
end
