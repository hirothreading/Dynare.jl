% Fixtures of test/parity/estimation_side_effects (README.md), MATLAB Dynare 7.2. Run it through
% run_matlab.sh. Uses MATLAB Dynare 7.2 routines only; no expected value is typed in here.
%
% 1. start_*: the estimation command from an infeasible starting point (mode_compute = 4 and 5).
%    fixtures_start.csv: whether the run stopped with an error, the error identifier and message,
%    and whether "Error in computing likelihood for initial parameter values"
%    (initial_estimation_checks.m) was printed; and the objective at the starting point
%    (dsge_likelihood: fval and info(1)).
% 2. se_*: estimation at the mode file's point, then a command that takes parameter_set (or the
%    forecast command), then stoch_simul (se_<command>) or forecast (se_<command>_fc; se_fc_only:
%    forecast right after the estimation). fixtures_side_effects.csv: M_.params, diag(M_.Sigma_e),
%    oo_.irfs and oo_.forecast after the run; fixtures_side_effects_status.csv: whether the run worked.
% Runs stock Dynare 7.2 (../_common/use_stock_dynare72.m: the .orig-72 copies of the locally patched files of the install,
% PORTING_STATUS.md, "Local patches in the Dynare 7.2 installs"); the status text goes into the header of each fixture.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
outdir = getenv('OUT_DIR');
assert(~isempty(outdir), 'OUT_DIR must be set');
only = getenv('ONLY');

%% 1. infeasible starts
fid = fopen(fullfile(outdir, 'fixtures_start.csv'), 'w');
fprintf(fid, '# The estimation command from an infeasible starting point (README.md). Written by make_fixtures.m; do not edit.\n');
fprintf(fid, '# Dynare %s, MATLAB %s, %s, %s\n', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
fprintf(fid, '# Dynare files: %s\n', stock_status);
fprintf(fid, 'run,status,initial_check_message,start_fval,start_info,identifier,message\n');
runs = {'start_bk_mc4', 'start_bk_mc5', 'start_priorinf_mc4', 'start_priorinf_mc5', 'start_bounds_mc4', 'start_bounds_mc5', ...
        'start_indet_mc4', 'start_indet_mc5', 'start_nkm_indet_mc5'};
for k = 1:numel(runs)
    if ~isempty(only) && ~contains(only, runs{k}), continue, end
    evalin('base', 'clear global M_ oo_ options_ estim_params_ bayestopt_ dataset_ dataset_info estimation_info');
    global M_ oo_ options_ estim_params_ bayestopt_ %#ok<TLEV>
    status = 'ok'; ident = ''; msg = '';
    try
        dynare(runs{k}, 'noclearall', 'nograph');
    catch e
        status = 'error'; ident = e.identifier; msg = e.message;
    end
    console = fileread([runs{k} '.log']);   % the log that dynare writes
    % the objective at the starting point (dsge_likelihood, as initial_estimation_checks.m)
    fval = NaN; info1 = NaN;
    try
        [xparam1, ~, ~, lb, ub] = set_prior(estim_params_, M_, options_);
        [dataset_, dataset_info] = makedataset(options_);
        options_ = select_qz_criterium_value(options_);
        bounds = prior_bounds(bayestopt_, options_.prior_trunc);
        bounds.lb = max(bounds.lb, lb); bounds.ub = min(bounds.ub, ub);
        M_ = set_all_parameters(xparam1, estim_params_, M_);
        [fval, info] = dsge_likelihood(xparam1, dataset_, dataset_info, options_, M_, estim_params_, bayestopt_, bounds, ...
                                       oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);
        info1 = info(1);
    catch e2
        fprintf('%s: objective at the start not evaluated: %s\n', runs{k}, e2.message);
    end
    printed = double(contains(console, 'Error in computing likelihood for initial parameter values'));
    msg = strrep(strrep(msg, newline, ' '), '"', '''');
    fprintf(fid, '%s,%s,%d,%.17g,%d,"%s","%s"\n', runs{k}, status, printed, fval, info1, ident, msg);
    fprintf('%s: %s | %s\n', runs{k}, status, msg);
end
fclose(fid);

%% 2. parameter_set commands between the estimation and stoch_simul
fid = fopen(fullfile(outdir, 'fixtures_side_effects.csv'), 'w');
fprintf(fid, '# M_.params, diag(M_.Sigma_e) and oo_.irfs at the end of each se_*.mod run (README.md). Written by make_fixtures.m; do not edit.\n');
fprintf(fid, '# Dynare %s, MATLAB %s, %s, %s\n', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
fprintf(fid, '# Dynare files: %s\n', stock_status);
fprintf(fid, 'run,quantity,name,index,value\n');
fid2 = fopen(fullfile(outdir, 'fixtures_side_effects_status.csv'), 'w');
fprintf(fid2, '# Whether each se_*.mod run worked (README.md). Written by make_fixtures.m; do not edit.\n');
fprintf(fid2, '# Dynare %s, MATLAB %s, %s, %s\n', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
fprintf(fid2, '# Dynare files: %s\n', stock_status);
fprintf(fid2, 'run,status,message\n');
runs = {'se_ref', 'se_cf', 'se_sd', 'se_rsd', 'se_icd', 'se_cs', 'se_fc', 'se_fc_only', 'se_cf_fc', 'se_sd_fc', 'se_cs_fc'};
for k = 1:numel(runs)
    if ~isempty(only) && ~contains(only, runs{k}), continue, end
    evalin('base', 'clear global M_ oo_ options_ estim_params_ bayestopt_ dataset_ dataset_info estimation_info');
    global M_ oo_ options_ estim_params_ bayestopt_ %#ok<TLEV>
    status = 'ok'; msg = '';
    try
        dynare(runs{k}, 'noclearall', 'nograph');
    catch e
        status = 'error'; msg = strrep(strrep(e.message, newline, ' '), '"', '''');
    end
    fprintf(fid2, '%s,%s,"%s"\n', runs{k}, status, msg);
    fprintf('%s: %s %s\n', runs{k}, status, msg);
    if ~strcmp(status, 'ok'), continue, end
    for i = 1:M_.param_nbr
        fprintf(fid, '%s,param,%s,%d,%.17g\n', runs{k}, M_.param_names{i}, 1, M_.params(i));
    end
    for i = 1:M_.exo_nbr
        fprintf(fid, '%s,Sigma_e,%s,%d,%.17g\n', runs{k}, M_.exo_names{i}, 1, M_.Sigma_e(i, i));
    end
    if isfield(oo_, 'irfs')
        f = fieldnames(oo_.irfs);
        for j = 1:numel(f)
            v = oo_.irfs.(f{j});
            for t = 1:numel(v)
                fprintf(fid, '%s,irf,%s,%d,%.17g\n', runs{k}, f{j}, t, v(t));
            end
        end
    end
    % the forecast command's results (runs ending with forecast)
    if endsWith(runs{k}, '_fc') || endsWith(runs{k}, '_fc_only')
        for what = {'Mean', 'HPDinf', 'HPDsup'}
            f = fieldnames(oo_.forecast.(what{1}));
            for j = 1:numel(f)
                v = oo_.forecast.(what{1}).(f{j});
                for t = 1:numel(v)
                    fprintf(fid, '%s,forecast_%s,%s,%d,%.17g\n', runs{k}, what{1}, f{j}, t, v(t));
                end
            end
        end
    end
end
fclose(fid);
fclose(fid2);
fprintf('make_fixtures: done\n');
