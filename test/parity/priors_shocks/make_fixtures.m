% MATLAB Dynare 7.2 reference fixtures for the Weibull prior and for the shock and measurement-error
% covariance matrices built when the parameters are set (README.md). Run it through
% run_matlab.sh make_fixtures. Uses MATLAB Dynare 7.2 routines only; no expected value is typed in here.
%
% For each variant (a copy of the Smets and Wouters (2007) model without an estimation command):
%   - dynare_estimation_init with datafile usmodel_data.csv (nkm_data.csv, nobs = 120 for ps_nkm; set_prior, check_for_calibrated_covariances,
%     the bounds of the estimation), as the estimation command does it;
%   - the prior of each estimated parameter (bayestopt_.pshape, p1 to p7, prior_bounds with prior_trunc = 0,
%     and the bounds of the estimation);
%   - at four points (prior_mean, initial = the initial values of estimated_params, calibration = the values
%     of the .mod file, get_all_parameters, perturbed = their average; for ps_nkm, whose initial values and
%     calibration are its prior means, perturbed = p1 + 0.5*p2.*sin(1:np)): M_.Sigma_e and M_.H after
%     set_all_parameters, the log prior density of each parameter and in total (priordens), and the log
%     likelihood and log posterior kernel of dsge_likelihood with riccati_tol = -1 (the full Kalman filter
%     in every period, as Dynare.jl), with the info code of dsge_likelihood (ps_nkm: the OccBin piecewise
%     Kalman filter that occbin_setup selects).
% Then weibull_specification at a grid of expectations, standard deviations and lower bounds.
%
% Output (OUT_DIR): fixtures.csv (variant,point,quantity,name,name2,value; %.17g).
% Runs stock Dynare 7.2 (../_common/use_stock_dynare72.m: the .orig-72 copies of the locally patched files of the install,
% PORTING_STATUS.md, "Local patches in the Dynare 7.2 installs"); the status text goes into the header of each fixture.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
addpath(pwd);
outdir = getenv('OUT_DIR');
assert(~isempty(outdir), 'OUT_DIR is not set');
global M_ options_ oo_ estim_params_ bayestopt_
t_total = tic;

f = fopen(fullfile(outdir, 'fixtures.csv'), 'w');
fprintf(f, '# Weibull priors and shock/measurement-error covariances (test/parity/priors_shocks/README.md): written by make_fixtures.m\n');
fprintf(f, '# Dynare %s, MATLAB %s, %s, %s\n', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
fprintf(f, '# Dynare files: %s\n', stock_status);
fprintf(f, 'variant,point,quantity,name,name2,value\n');

% variant, datafile, nobs (NaN: all observations)
variants = {'ps_weibull', 'usmodel_data.csv', NaN; 'ps_corr_calib', 'usmodel_data.csv', NaN;
            'ps_cov_calib', 'usmodel_data.csv', NaN; 'ps_corr_first', 'usmodel_data.csv', NaN;
            'ps_me', 'usmodel_data.csv', NaN; 'ps_nkm', 'nkm_data.csv', 120};
for iv = 1:size(variants, 1)
    vname = variants{iv, 1};
    t0 = tic;
    dynare(vname, 'noclearall', 'nograph');
    options_.datafile = variants{iv, 2};
    options_.first_obs = 1;
    if ~isnan(variants{iv, 3}), options_.nobs = variants{iv, 3}; end
    options_.mode_compute = 0;
    if isempty(oo_.steady_state), oo_.steady_state = zeros(M_.endo_nbr, 1); end
    if isempty(oo_.exo_steady_state), oo_.exo_steady_state = zeros(M_.exo_nbr, 1); end
    [dataset_, dataset_info, xparam1, ~, M0, options0, oo0, ep0, bt0, bounds] = ...
        dynare_estimation_init({}, M_.fname, [], M_, options_, oo_, estim_params_, bayestopt_);
    options0 = select_qz_criterium_value(options0);
    options_full = options0;
    options_full.riccati_tol = -1;
    names = bt0.name(:);
    np = numel(names);
    % the prior
    b0 = prior_bounds(bt0, 0);
    for i = 1:np
        row(f, vname, '', 'pshape', names{i}, '', bt0.pshape(i));
        row(f, vname, '', 'p1', names{i}, '', bt0.p1(i));
        row(f, vname, '', 'p2', names{i}, '', bt0.p2(i));
        row(f, vname, '', 'p3', names{i}, '', bt0.p3(i));
        row(f, vname, '', 'p4', names{i}, '', bt0.p4(i));
        row(f, vname, '', 'p5', names{i}, '', bt0.p5(i));
        row(f, vname, '', 'p6', names{i}, '', bt0.p6(i));
        row(f, vname, '', 'p7', names{i}, '', bt0.p7(i));
        row(f, vname, '', 'prior_lb', names{i}, '', b0.lb(i));
        row(f, vname, '', 'prior_ub', names{i}, '', b0.ub(i));
        row(f, vname, '', 'lb', names{i}, '', bounds.lb(i));
        row(f, vname, '', 'ub', names{i}, '', bounds.ub(i));
    end
    row(f, vname, '', 'nvx', '', '', ep0.nvx);
    row(f, vname, '', 'nvn', '', '', ep0.nvn);
    row(f, vname, '', 'ncx', '', '', ep0.ncx);
    row(f, vname, '', 'ncn', '', '', ep0.ncn);
    row(f, vname, '', 'calibrated_covariances', '', '', double(isfield(ep0, 'calibrated_covariances')));
    row(f, vname, '', 'calibrated_covariances_ME', '', '', double(isfield(ep0, 'calibrated_covariances_ME')));
    % the points
    x_calib = get_all_parameters(ep0, M0);
    assert(~any(isnan(x_calib)), '%s: a parameter has no calibrated value', vname);
    perturbed = 0.5 * (xparam1(:) + x_calib(:));
    if strcmp(vname, 'ps_nkm')
        % NKM's calibration and initial values are its prior means: move away from them by half a prior
        % standard deviation
        perturbed = bt0.p1(:) + 0.5 * bt0.p2(:) .* sin((1:np)');
    end
    points = {'prior_mean', bt0.p1(:); 'initial', xparam1(:); 'calibration', x_calib(:); 'perturbed', perturbed};
    for ip = 1:size(points, 1)
        pname = points{ip, 1};
        x = points{ip, 2};
        for i = 1:np
            row(f, vname, pname, 'param', names{i}, '', x(i));
            row(f, vname, pname, 'lpdf', names{i}, '', ...
                priordens(x(i), bt0.pshape(i), bt0.p6(i), bt0.p7(i), bt0.p3(i), bt0.p4(i)));
        end
        M1 = set_all_parameters(x, ep0, M0);
        for i = 1:M_.exo_nbr
            for j = 1:M_.exo_nbr
                row(f, vname, pname, 'Sigma_e', M_.exo_names{i}, M_.exo_names{j}, M1.Sigma_e(i, j));
            end
        end
        if ~isequal(M1.H, 0)
            for i = 1:numel(options0.varobs)
                for j = 1:numel(options0.varobs)
                    row(f, vname, pname, 'H', options0.varobs{i}, options0.varobs{j}, M1.H(i, j));
                end
            end
        end
        lprior = priordens(x, bt0.pshape, bt0.p6, bt0.p7, bt0.p3, bt0.p4);
        [fval, info] = dsge_likelihood(x, dataset_, dataset_info, options_full, M0, ep0, bt0, bounds, ...
                                       oo0.dr, oo0.steady_state, oo0.exo_steady_state, oo0.exo_det_steady_state);
        row(f, vname, pname, 'info', '', '', info(1));
        row(f, vname, pname, 'logprior', '', '', lprior);
        if info(1) == 0
            row(f, vname, pname, 'loglik', '', '', -fval - lprior);
            row(f, vname, pname, 'logpost', '', '', -fval);
        end
        fprintf('POINT %s %s: info %d, log prior %.17g, log posterior %.17g\n', vname, pname, info(1), lprior, -fval);
    end
    fprintf('TIMING: %s %.1f s\n', vname, toc(t0));
end

% weibull_specification(mu, sigma2, lb) at a grid; case = expectation, standard deviation, lower bound
grid = [1 0.5 0; 1 0.2 0; 1 0.04 0; 1 0.02 0; 1 0.0128 0; 1 0.012 0; 1 0.01 0; 1 0.005 0; 1 1e-4 0; 1 1e-8 0;
        1 1 0; 1 2 0; 1 5 0; 4 1.5 0; 0.3 0.2 0; 2 0.75 0.25; 1.5 0.25 1.0; 1.25 0.125 1.0; 0.5 0.1 1.0];
for k = 1:size(grid, 1)
    c = sprintf('%.17g;%.17g;%.17g', grid(k, 1), grid(k, 2), grid(k, 3));
    try
        [shape, scale] = weibull_specification(grid(k, 1), grid(k, 2)^2, grid(k, 3), 'x');
        row(f, 'weibull_specification', c, 'shape', '', '', shape);
        row(f, 'weibull_specification', c, 'scale', '', '', scale);
        fprintf('WEIBULL %s: shape %.17g, scale %.17g\n', c, shape, scale);
    catch e
        row(f, 'weibull_specification', c, 'error', strrep(e.message, '"', ''''), '', NaN);
        fprintf('WEIBULL %s: error %s\n', c, e.message);
    end
end
fclose(f);
fprintf('TIMING: total %.1f s\n', toc(t_total));

function row(f, variant, point, quantity, name, name2, value)
fprintf(f, '%s,%s,%s,"%s","%s",%.17g\n', variant, point, quantity, name, name2, value);
end
