% MATLAB Dynare 7.2 reference fixtures for the `forecast` command and the `forecast` option of `estimation` (README.md).
% Run through run_matlab.sh. Uses MATLAB Dynare 7.2 routines only; no expected value is typed in.
%
% Output (OUT_DIR):
%   fixtures_forecast.csv         ragged rows without header: run,object,variable,v1..vT  (object = Mean, HPDinf, HPDsup, HPDinf_ME,
%                                 HPDsup_ME, Exogenous: fields of oo_.forecast; values %.17g; T = forecast periods)
%   fixtures_forecast_info.csv    run,kind,name,value : steady state used (ys), initial values (histval), options, H, errors
%   fixtures_forecast_draws.csv   the standard normal draws of the order>1 runs (simulation bands), run,replication,v1..: randn(nxs,horizon), column-major
%   forecast_checks.txt           replay checks (the bands recomputed from the stored draws) and the fields of oo_.MeanForecast/PointForecast of the MH run
% Runs stock Dynare 7.2 (../_common/use_stock_dynare72.m: the .orig-72 copies of the locally patched files of the install,
% PORTING_STATUS.md, "Local patches in the Dynare 7.2 installs"); the status text goes into the header of each fixture.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
addpath(pwd);
outdir = getenv('OUT_DIR');
global M_ oo_ options_ estim_params_ bayestopt_
t_total = tic;
runs = {'fs_fc', 'fs_fc_list', 'fs_fc_histval', 'fs_fc_me', 'fs_fc_order2', 'fs_fc_order2_me', 'sw_fc', 'fs_est_fc', 'fs_est_fc_conf', ...
        'fs_est_fc_nosmoother', 'sw_est_fc_default', 'sw_est_fc_original', 'fs_est_fc_mh', 'small_det', 'small_initval'};
if ~isempty(getenv('ONLY')), runs = strsplit(getenv('ONLY'), ','); end
fv = fopen(fullfile(outdir, 'fixtures_forecast.csv'), 'w');
fi = fopen(fullfile(outdir, 'fixtures_forecast_info.csv'), 'w');
fd = fopen(fullfile(outdir, 'fixtures_forecast_draws.csv'), 'w');
fc = fopen(fullfile(outdir, 'forecast_checks.txt'), 'w');
fx('header', fv, 'oo_.forecast of the forecast fixtures, ragged rows without header: run,object,variable,values for the forecast periods 1..T.', 'make_fixtures.m', stock_status);
fx('header', fi, 'Information on the forecast fixtures: run,kind,name,value (kinds: ys, histval, option, H, field, error).', 'make_fixtures.m', stock_status);
fprintf(fi, 'run,kind,name,value\n');
fx('header', fd, 'Standard normal draws randn(nxs,horizon) (column-major) of the simulated bands of order>1 forecasts, one row per replication: run,replication,values. Seed: set_dynare_seed(11) in the .mod.', 'make_fixtures.m', stock_status);
fx('header', fc, 'Checks of the forecast fixtures: replay of the simulated bands from the stored draws; fields of the MH forecast objects.', 'make_fixtures.m', stock_status);
for r = 1:numel(runs)
    name = runs{r};
    fx('clear');
    global M_ oo_ options_ estim_params_ bayestopt_ %#ok<REDEFGL>
    t0 = tic;
    try
        dynare(name, 'noclearall', 'nograph');
    catch ME
        msg = strrep(strrep(ME.message, newline, ' '), ',', ';');
        fprintf(fi, '%s,error,dynare,%s\n', name, msg); fprintf(fc, '%s: ERROR %s\n', name, msg);
        continue
    end
    el = toc(t0);
    nm = cellstr(M_.endo_names);
    if isfield(oo_, 'dr') && isfield(oo_.dr, 'ys'), ys = oo_.dr.ys; else, ys = oo_.steady_state; end
    for i = 1:numel(nm), fprintf(fi, '%s,ys,%s,%.17g\n', name, nm{i}, ys(i)); end
    if ~isempty(M_.endo_histval)
        for i = 1:numel(nm), fprintf(fi, '%s,histval,%s,%s\n', name, nm{i}, strtrim(sprintf('%.17g ', M_.endo_histval(i, :)))); end
    end
    fprintf(fi, '%s,option,conf_sig,%.17g\n%s,option,forecast,%d\n%s,option,periods,%d\n%s,option,order,%d\n', name, options_.forecasts.conf_sig, name, options_.forecast, name, options_.periods, name, options_.order);
    fprintf(fi, '%s,option,forecast_replic,%d\n%s,option,nobs,%s\n', name, options_.forecast_replic, name, strtrim(sprintf('%d ', options_.nobs)));
    if ~isequal(M_.H, 0), fprintf(fi, '%s,H,diag,%s\n', name, strtrim(sprintf('%.17g ', diag(M_.H)))); end
    fprintf(fi, '%s,option,seconds,%.2f\n', name, el);
    if isfield(oo_, 'MeanForecast') || isfield(oo_, 'PointForecast')
        for f = {'MeanForecast', 'PointForecast'}
            if isfield(oo_, f{1})
                s = oo_.(f{1}); mm = fieldnames(s);
                for a = 1:numel(mm)
                    vn = fieldnames(s.(mm{a}));
                    fprintf(fc, '%s oo_.%s.%s: variables %s; size of %s: %s\n', name, f{1}, mm{a}, strjoin(vn', ' '), vn{1}, mat2str(size(s.(mm{a}).(vn{1}))));
                end
            end
        end
    end
    if ~isfield(oo_, 'forecast')
        fprintf(fi, '%s,error,forecast,no oo_.forecast\n', name); continue
    end
    F = oo_.forecast; mom = fieldnames(F);
    for a = 1:numel(mom)
        vn = fieldnames(F.(mom{a}));
        for b = 1:numel(vn)
            fx('row', fv, sprintf('%s,%s,%s', name, mom{a}, vn{b}), F.(mom{a}).(vn{b}));
        end
        fprintf(fi, '%s,field,%s,%s\n', name, mom{a}, strjoin(vn', ' '));
    end
    % replay of the simulated bands (order > 1)
    if options_.order > 1 && isequal(name(1:min(end,2)), 'fs')
        horizon = options_.periods; if horizon == 0, horizon = 5; end
        set_dynare_seed(11);
        i_exo_var = setdiff(1:M_.exo_nbr, find(diag(M_.Sigma_e) == 0)); nxs = numel(i_exo_var);
        chol_S = chol(M_.Sigma_e(i_exo_var, i_exo_var));
        y0 = repmat(oo_.dr.ys, 1, M_.maximum_lag);
        rep = options_.forecast_replic; ysim = NaN(M_.endo_nbr, 1 + horizon, rep);
        for k = 1:rep
            z = randn(nxs, horizon);
            fx('row', fd, sprintf('%s,%d', name, k), z(:));
            exo = zeros(horizon, M_.exo_nbr); exo(:, i_exo_var) = z' * chol_S;
            ysim(:, :, k) = simult_(M_, options_, y0, oo_.dr, exo, options_.order);
        end
        q = [(1-options_.forecasts.conf_sig)/2, 1-(1-options_.forecasts.conf_sig)/2];
        dmax = 0;
        vn = fieldnames(F.HPDinf);
        for b = 1:numel(vn)
            i = find(strcmp(vn{b}, nm));
            ci = quantile(ysim(i, :, :), q, 3);
            dmax = max([dmax, max(abs(ci(1, 2:end, 1)' - F.HPDinf.(vn{b}))), max(abs(ci(1, 2:end, 2)' - F.HPDsup.(vn{b})))]);
        end
        fprintf(fc, '%s: bands recomputed from the stored draws (%d replications x %d x %d): max |difference| to oo_.forecast.HPDinf/HPDsup = %.3g\n', name, rep, nxs, horizon, dmax);
    end
end
fprintf(fc, 'total time %.1f s\n', toc(t_total));
fclose(fv); fclose(fi); fclose(fd); fclose(fc);
fprintf('make_fixtures: done\n');
