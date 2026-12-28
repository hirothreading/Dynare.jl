% Where the analytic derivatives of the likelihood of Dynare 7.2 (stock files) are wrong or fail: each against the finite differences of MATLAB's own
% likelihood (two-sided, Richardson's extrapolation of steps h and h/2, h = 1e-4*max(|x|, 1e-2)). Writes checks.txt. Run through run_matlab.sh.
stock = use_stock_dynare72();
fid = fopen(fullfile(getenv('OUT_DIR'), 'checks.txt'), 'w');
fx('header', fid, 'Faults of the analytic derivatives of Dynare 7.2''s likelihood.', 'check_faults.m', stock);
%  what, model, macro variables, options of the estimation command, changes of options_ (evaluated with the structure o)
T = {'reference: everything estimated', 'fs2000', '', 'nobs=100', '';
     'calibrated correlation of the measurement errors, estimated standard deviations (the likelihood keeps the covariance)', 'fs2000', 'NO_CORR_ME=1', 'nobs=100', '';
     'reference: presample = 4 without the steady-state filter', 'fs2000', '', 'nobs=100, presample=4', 'o.riccati_tol = -1;';
     'presample = 60, longer than the convergence of the filter (riccati_tol = 1e-3)', 'fs2000', '', 'nobs=100, presample=60', 'o.riccati_tol = 1e-3;';
     'presample = 60 without the steady-state filter', 'fs2000', '', 'nobs=100, presample=60', 'o.riccati_tol = -1;';
     'lik_init = 5', 'fs2000', '', 'nobs=100, lik_init=5', '';
     'lik_init = 4', 'fs2000', '', 'nobs=100, lik_init=4', '';
     'analytic_derivation_mode = -1 with measurement errors', 'fs2000', '', 'nobs=100', 'o.analytic_derivation_mode = -1;';
     'analytic_derivation_mode = -1 without measurement errors', 'fs2000', 'NO_ME=1', 'nobs=100', 'o.analytic_derivation_mode = -1;';
     'the steady state changes parameters, analytic_derivation_mode = 0', 'nkm', '', 'nobs=100', 'o.analytic_derivation_mode = 0;';
     'the steady state changes parameters, analytic_derivation_mode = -2 (the default there)', 'nkm', '', 'nobs=100', '';
     'missing observations, multivariate filter', 'fs2000', '', 'kalman_algo=1, nobs=100', 'missing'};
for k = 1:size(T, 1)
    [what, model, defines, options, change] = deal(T{k, :});
    data = 'fs2000_data.csv';
    if strcmp(model, 'nkm'), data = 'nkm_data.csv'; end
    if strcmp(change, 'missing'), data = 'fs2000_missing_data.csv'; change = ''; end
    text = '';
    for d = strsplit(defines), if ~isempty(d{1}), text = [text '@#define ' strrep(d{1}, '=', ' = ') newline]; end, end %#ok<AGROW>
    name = sprintf('fault%d', k);
    f = fopen([name '.mod'], 'w');
    fwrite(f, [text fileread([model '.mod']) newline 'estimation(order=1, datafile=''' data ''', mode_compute=0, mh_replic=0, plot_priors=0, nograph, analytic_derivation, ' options ');' newline]);
    fclose(f);
    fx('clear');
    clear lyapunov_symm dyn_first_order_solver
    global M_ oo_ options_ estim_params_ bayestopt_ %#ok<REDEFGL,TLEV>
    dynare(name, 'noclearall', 'nolog', 'nograph');
    [dataset_, dataset_info] = makedataset(options_);
    o = select_qz_criterium_value(options_);
    o.analytic_derivation = true;
    eval(change);
    bounds = prior_bounds(bayestopt_, o.prior_trunc);
    x = set_prior(estim_params_, M_, o);
    x(isnan(x)) = bayestopt_.p1(isnan(x));
    plain = o;
    plain.analytic_derivation = false;
    value = @(y) dsge_likelihood(y, dataset_, dataset_info, plain, M_, estim_params_, bayestopt_, bounds, oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);
    try
        [~, info, ~, g] = dsge_likelihood(x, dataset_, dataset_info, o, M_, estim_params_, bayestopt_, bounds, oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);
        assert(info(1) == 0);
        r = zeros(numel(x), 1);
        for j = 1:numel(x)
            h = 1e-4*max(abs(x(j)), 1e-2);
            e = zeros(numel(x), 1); e(j) = 1;
            D = @(h) (value(x + h*e) - value(x - h*e))/(2*h);
            r(j) = (4*D(h/2) - D(h))/3;
        end
        gap = abs(g(:) - r)./max(1, abs(r));
        [worst, j] = max(gap);
        fprintf(fid, '%s: largest relative gap of the gradient to finite differences %.1e (%s: analytic %.8g, finite differences %.8g)\n', what, worst, bayestopt_.name{j}, g(j), r(j));
    catch ME
        fprintf(fid, '%s: MATLAB stops: %s\n', what, strtrim(regexprep(ME.message, '\s+', ' ')));
    end
end
% osr: the preprocessor writes no second derivatives of the model for osr(order=1, analytic_derivation), which the option needs
for linear = [1 0]
    name = sprintf('fault_osr%d', linear);
    f = fopen([name '.mod'], 'w');
    fwrite(f, sprintf('@#define NL = %d\n%s\noptim_weights; inflation 1; y 1; end;\nosr_params gammax0 gammac0;\nosr(order=1, irf=0, analytic_derivation, silent_optimizer);\n', ...
                      ~linear, fileread('osr_example.mod')));
    fclose(f);
    fx('clear');
    what = {'model', 'model(linear)'};
    try
        dynare(name, 'noclearall', 'nolog', 'nograph');
        fprintf(fid, 'osr(order=1, analytic_derivation) with %s;: runs\n', what{linear + 1});
    catch ME
        fprintf(fid, 'osr(order=1, analytic_derivation) with %s;: MATLAB stops: %s\n', what{linear + 1}, strtrim(regexprep(ME.message, '\s+', ' ')));
    end
end
fclose(fid);
fprintf('check_faults: done\n');
