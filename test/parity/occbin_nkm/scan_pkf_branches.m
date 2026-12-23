% Scans parameter draws from the prior for PKF evaluations that reach branches of the OccBin
% filter which the two fixture points don't exercise (see README.md). Writes pkf_branch_scan.csv:
% one row per draw with its parameters, objective, and which branches ran (from MATLAB's
% profiler; line numbers of Dynare 7.2's +occbin/kalman_update_engine.m and
% kalman_update_algo_1.m), and MATLAB's own numerical sensitivity at the draw: the change in the
% objective when the Lyapunov equation of the initial state covariance is solved by doubling
% (lyapunov=doubling) instead of the default Schur method, and when the first parameter is
% multiplied by 1 + 1e-12. Run it through run_matlab.sh scan_pkf_branches.

n_draws = 200;
outfile = fullfile(getenv('OUT_DIR'), 'pkf_branch_scan.csv');
% Runs stock Dynare 7.2 (../_common/use_stock_dynare72.m: the .orig-72 copies of the locally
% patched files of the install, PORTING_STATUS.md, "Local patches in the Dynare 7.2 installs").
stock_status = use_stock_dynare72();
dynare('nkm_pkf', 'noclearall', 'nograph')
[dataset_, dataset_info] = makedataset(options_);
options_ = select_qz_criterium_value(options_);
bounds = prior_bounds(bayestopt_, options_.prior_trunc);
call = @(x) dsge_likelihood(x, dataset_, dataset_info, options_, M_, estim_params_, bayestopt_, bounds, ...
                            oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);
% branch => {routine, executable lines that only run in that branch}
branches = {'second_attempt_new_regime', 'kalman_update_engine', 117;
            'second_attempt_better', 'kalman_update_engine', 121:143;
            'brute_force_guess', 'kalman_update_engine', 260:436;
            'loss_function_guess', 'kalman_update_engine', 439:491;
            'mixture', 'kalman_update_engine', 495;
            'update_error', 'kalman_update_algo_1', [168 237];
            'solver_retry', 'kalman_update_algo_1', [198 261];
            'solver_error', 'kalman_update_algo_1', [203 265];
            'periodic_fix', 'kalman_update_algo_1', 280:318;
            'max_iterations_331', 'kalman_update_algo_1', 326};
rng(20261219, 'twister');
prior_draw(bayestopt_, options_.prior_trunc);
fid = fopen(outfile, 'w');
fprintf(fid, '# PKF branch scan of nkm_pkf.mod over %d prior draws. Written by scan_pkf_branches.m; do not edit.\n', n_draws);
fprintf(fid, '# Dynare %s, MATLAB %s, %s, %s\n', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
fprintf(fid, '# Dynare files: %s\n', stock_status);
fprintf(fid, 'draw,%s,objective,%s,sensitivity_doubling,sensitivity_parameter\n', strjoin(bayestopt_.name', ','), strjoin(branches(:, 1)', ','));
options_db = options_;
options_db.lyapunov_db = true;
for d = 1:n_draws
    x = prior_draw();
    x = x(:);
    profile clear
    profile on
    fval = call(x);
    profile off
    info = profile('info');
    ran = false(size(branches, 1), 1);
    for k = 1:numel(info.FunctionTable)
        ft = info.FunctionTable(k);
        [~, base] = fileparts(ft.FileName);
        for b = 1:size(branches, 1)
            if strcmp(base, branches{b, 2}) && ~isempty(ft.ExecutedLines)
                ran(b) = ran(b) || any(ismember(ft.ExecutedLines(:, 1), branches{b, 3}));
            end
        end
    end
    fval_db = dsge_likelihood(x, dataset_, dataset_info, options_db, M_, estim_params_, bayestopt_, bounds, ...
                              oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);
    xp = x;
    xp(1) = xp(1) * (1 + 1e-12);
    fval_p = call(xp);
    fprintf(fid, '%d,%s,%.17g,%s,%.17g,%.17g\n', d, strjoin(arrayfun(@(v) sprintf('%.17g', v), x', 'UniformOutput', false), ','), ...
            fval, strjoin(arrayfun(@(v) sprintf('%d', v), ran', 'UniformOutput', false), ','), fval_db - fval, fval_p - fval);
end
fclose(fid);
fprintf('scan_pkf_branches: done\n');
