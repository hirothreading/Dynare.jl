% Fixtures of the parity test of the graphs that the shock decompositions draw through the smoother
% (test/parity/shock_decomposition_graphs, README.md): shock_decomposition, realtime_shock_decomposition and
% initial_condition_decomposition call matlab/kalman/evaluate_smoother.m (Dynare 7.2), which goes through
% dynare_estimation_init.m (prior densities) and plot_classical_smoother_results.m, and with OccBin through
% +occbin/DSGE_smoother.m (the "OccBin smoothed shocks" figures). Run it through run_matlab.sh. Uses MATLAB
% Dynare 7.2 routines only; no expected value is typed in here. Output format: ../occbin_smoother_plots/osp_run_cases.m.
outdir = getenv('OUT_DIR');
assert(~isempty(outdir), 'OUT_DIR is not set');
cases = {
 'sdg_sw_sd',       'sdg_sw_sd',       false
 'sdg_sw_sd_calib', 'sdg_sw_sd_calib', false
 'sdg_sw_sd_est',   'sdg_sw_sd_est',   false
 'sdg_sw_rt',       'sdg_sw_rt',       false
 'sdg_sw_icd',      'sdg_sw_icd',      false
 'sdg_nkm_sd',      'sdg_nkm_sd',      false
 'sdg_nkm_rt',      'sdg_nkm_rt',      false
 'sdg_nkm_icd',     'sdg_nkm_icd',     false
};
if ~isempty(getenv('ONLY')), cases = cases(ismember(cases(:, 1), strsplit(getenv('ONLY'), ',')), :); end
osp_run_cases(cases, outdir, 'test/parity/shock_decomposition_graphs', 'smoothedshocks_occbin');
fprintf('make_fixtures: done\n');
