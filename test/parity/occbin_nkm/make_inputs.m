% Converts the Dynare 7.2 test inputs (dataobsfile.mat, NKM_mh_mode_saved.mat; see README.md for
% where to get them and their sha256) into nkm_data.csv and nkm_mode_file_point.csv, and checks
% that the clean models nkm_pkf.mod / nkm_ivf.mod compute the same thing as the original test.
% Run it through run_matlab.sh make_inputs, with the two .mat files in SOURCE_DIR. Uses MATLAB
% Dynare 7.2 routines only; no values are typed in here.

% Runs stock Dynare 7.2 (../_common/use_stock_dynare72.m: the .orig-72 copies of the locally patched files of the install,
% PORTING_STATUS.md, "Local patches in the Dynare 7.2 installs"); the status text goes into the header of each fixture.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
outdir = getenv('OUT_DIR');
assert(~isempty(outdir), 'OUT_DIR is not set');

%% 1. Data: the three observables, written with 17 significant digits, and read back exactly
d = load('dataobsfile.mat');
obs = {'yg', 'inom', 'pi'};
X = [d.yg(:), d.inom(:), d.pi(:)];
assert(isequal(size(X), [120 3]) && all(isfinite(X(:))));
fid = fopen(fullfile(outdir, 'nkm_data.csv'), 'w');
fprintf(fid, '%s,%s,%s\n', obs{:});
fprintf(fid, '%.17g,%.17g,%.17g\n', X');
fclose(fid);
copyfile(fullfile(outdir, 'nkm_data.csv'), 'nkm_data.csv');
assert(isequal(readmatrix('nkm_data.csv'), X), 'nkm_data.csv does not reproduce the .mat data');

%% 2. Mode-file point: the parameter vector stored in the test's mode file
m = load('NKM_mh_mode_saved.mat');
fid = fopen(fullfile(outdir, 'nkm_mode_file_point.csv'), 'w');
fprintf(fid, 'name,value\n');
for i = 1:numel(m.xparam1)
    fprintf(fid, '%s,%.17g\n', m.parameter_names{i}, m.xparam1(i));
end
fclose(fid);
copyfile(fullfile(outdir, 'nkm_mode_file_point.csv'), 'nkm_mode_file_point.csv');

%% 3. Check the clean models against the original test, for each filter:
%%    (a) the original test's estimation command (.mat data, mode file, smoother and forecast
%%        options) and the same command without the smoother and forecast options give the same
%%        Laplace approximation and the same log likelihood at the mode-file point;
%%    (b) the clean model (CSV data) gives the same log likelihood at that point.
setups = {'pkf', 'likelihood_piecewise_kalman_filter';
          'ivf', 'likelihood_inversion_filter,smoother_inversion_filter'};
original_opts = ['datafile=dataobsfile, mode_file=NKM_mh_mode_saved, mode_compute=0, nobs=120, ' ...
                 'first_obs=1, mh_replic=0, plot_priors=0'];
extra_opts = ', smoother, consider_all_endogenous, filter_step_ahead=[1:8], smoothed_state_uncertainty';
fid_chk = fopen(fullfile(outdir, 'make_inputs_check.txt'), 'w');
fprintf(fid_chk, '# Dynare files: %s\n', stock_status);
for s = 1:size(setups, 1)
    f = setups{s, 1};
    variants = {['orig_' f], [original_opts extra_opts];
                ['stripped_' f], original_opts};
    laplace = zeros(2, 1); llik = zeros(3, 1);
    for v = 1:2
        fid = fopen([variants{v, 1} '.mod'], 'w');
        fprintf(fid, '@#include "NKM_common.inc"\noccbin_setup(%s);\nestimation(%s);\n', setups{s, 2}, variants{v, 2});
        fclose(fid);
        dynare(variants{v, 1}, 'noclearall', 'nograph')
        laplace(v) = oo_.MarginalDensity.LaplaceApproximation;
        clear evaluate_likelihood
        llik(v) = evaluate_likelihood(m.xparam1, M_, estim_params_, oo_, options_, bayestopt_);
    end
    dynare(['nkm_' f], 'noclearall', 'nograph')
    [ds, ~] = makedataset(options_);
    assert(isequal(ds.data, X), 'the clean model does not load the same data');
    assert(isequal(bayestopt_.name(:), m.parameter_names(:)), 'parameter order differs from the mode file');
    clear evaluate_likelihood
    llik(3) = evaluate_likelihood(m.xparam1, M_, estim_params_, oo_, options_, bayestopt_);
    fprintf(fid_chk, '%s: Laplace original %.10f, stripped %.10f; log likelihood at mode-file point: original %.17g, stripped %.17g, clean %.17g\n', ...
            f, laplace(1), laplace(2), llik(1), llik(2), llik(3));
    assert(laplace(1) == laplace(2), 'stripping the smoother options changed the Laplace approximation (%s)', f);
    assert(llik(1) == llik(2) && llik(2) == llik(3), 'log likelihood differs between versions (%s)', f);
end
fclose(fid_chk);
fprintf('make_inputs: all checks passed\n');
