% Fixtures of the parity test of the OccBin smoother's own plots (test/parity/occbin_smoother_plots,
% README.md): the figures "OccBin smoothed shocks" of matlab/+occbin/DSGE_smoother.m (Dynare 7.2) after
% calib_smoother and estimation on NKM.mod. Run it through run_matlab.sh. Uses MATLAB Dynare 7.2 routines
% only; no expected value is typed in here. See osp_run_cases.m for the output format.
outdir = getenv('OUT_DIR');
assert(~isempty(outdir), 'OUT_DIR is not set');
cases = {
 % case,          model,           MATLAB's parallel sampler switched off before estimation
 'osp_cs',        'osp_cs',        false
 'osp_cs_ng',     'osp_cs_ng',     false
 'osp_cs_pdf',    'osp_cs_pdf',    false
 'osp_cs_ivf',    'osp_cs_ivf',    false
 'osp_cs_debug',  'osp_cs_debug',  false
 'osp_cs_noplot', 'osp_cs_noplot', false
 'osp_cs_err322', 'osp_cs_err322', false
 'osp_cs_warn320', 'osp_cs_warn320', false
 'osp_cs_warn322', 'osp_cs_warn322', false
 'osp_est_mf',    'osp_est_mf',    false
 'osp_est_pdf',   'osp_est_pdf',   false
 'osp_est0',      'osp_est0',      false
 'osp_mcmc',      'osp_mcmc',      true
 'osp_mcmc_nosm', 'osp_mcmc_nosm', true
};
if ~isempty(getenv('ONLY')), cases = cases(ismember(cases(:, 1), strsplit(getenv('ONLY'), ',')), :); end
osp_run_cases(cases, outdir, 'test/parity/occbin_smoother_plots', 'smoothedshocks_occbin');
fprintf('make_fixtures: done\n');
