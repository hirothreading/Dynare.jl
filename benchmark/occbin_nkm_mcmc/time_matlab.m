% MATLAB timing of the MCMC of the estimation command on the NKM model with the OccBin PKF
% (CLAUDE.md §7): random-walk Metropolis-Hastings, 2 chains of 2000 draws, run one after the other
% (MATLAB's parallel sampler switched off), from MATLAB's newrat end point with the proposal
% covariance from the prior variances and mh_jscale = 0.05 (the settings of
% test/parity/mcmc/nkm_pkf_mcmc.mod). Run through run_matlab.sh.
%
% Timed: the sampling stage only, posterior_sampler (the function dynare_estimation_1.m calls),
% called directly after an estimation run that set everything up; one warm-up call of 2 chains of
% 50 draws excluded, then 3 timed calls. Writes matlab_timings.csv.

% Runs stock Dynare 7.2 (../../test/parity/_common/use_stock_dynare72.m: the .orig-72 copies of the locally patched
% files of the install, PORTING_STATUS.md, "Local patches in the Dynare 7.2 installs"); the status goes into the header.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
outdir = getenv('OUT_DIR');
t = readtable('fixtures_mode.csv', 'CommentStyle', '#', 'TextType', 'string');
t = t(t.point == "newrat_end" & t.quantity == "param", :);
xparam1 = t.value;
parameter_names = cellstr(t.name);
hh = eye(numel(xparam1));
save('nkm_mcmc_mode.mat', 'xparam1', 'hh', 'parameter_names');
src = fileread('nkm_pkf_mcmc.mod');
src = strrep(src, 'mh_replic=500', 'mh_replic=50');
src = strrep(src, 'estimation(', sprintf('verbatim;\noptions_.parallel_info.use_pct.estimation.sampler = false;\nend;\nestimation('));
fid = fopen('nkm_bench.mod', 'w'); fwrite(fid, src); fclose(fid);
dynare('nkm_bench', 'noclearall', 'nograph')   % also the warm-up (2 chains of 50 draws)
[dataset_, dataset_info] = makedataset(options_);
options_ = select_qz_criterium_value(options_);
bounds = prior_bounds(bayestopt_, options_.prior_trunc);
posterior_sampler_options = options_.posterior_sampler_options.current_options;
options_.mh_replic = 2000;
n_runs = 3;
times = zeros(n_runs, 1);
acc = zeros(n_runs, 2);
for k = 1:n_runs
    tic;
    posterior_sampler(@dsge_likelihood, posterior_sampler_options.proposal_distribution, xparam1, posterior_sampler_options, ...
                      bounds, dataset_, dataset_info, options_, M_, estim_params_, bayestopt_, oo_, 'bench');
    times(k) = toc;
    record = load_last_mh_history_file(fullfile(M_.dname, 'metropolis'), M_.fname);
    acc(k, :) = record.AcceptanceRatio;
end
fid = fopen(fullfile(outdir, 'matlab_timings.csv'), 'w');
fprintf(fid, '# Written by time_matlab.m. Dynare %s, MATLAB %s, %s, maxNumCompThreads %d, %s\n', dynare_version(), version, computer, maxNumCompThreads, char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm')));
fprintf(fid, '# Dynare files: %s\n', stock_status);
fprintf(fid, 'run,draws_per_chain,chains,seconds,acceptance_1,acceptance_2\n');
for k = 1:n_runs
    fprintf(fid, '%d,%d,%d,%.4f,%.4f,%.4f\n', k, options_.mh_replic, options_.mh_nblck, times(k), acc(k, 1), acc(k, 2));
end
fclose(fid);
fprintf('time_matlab: done, median %.1f s\n', median(times));
