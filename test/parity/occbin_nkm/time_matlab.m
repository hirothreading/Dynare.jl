% MATLAB timing baseline for OccBin estimation (CLAUDE.md §7): time of one evaluation of the
% estimation objective (minus log posterior) for the NKM model, with the piecewise Kalman filter
% (dsge_likelihood) and the inversion filter (occbin.IVF_posterior), at the prior mean and at the
% mode-file point. The objective is set up as matlab/estimation/evaluate_likelihood.m does
% (Dynare 7.2) and called directly, so the timings exclude evaluate_likelihood's own overhead.
% Run it through run_matlab.sh time_matlab.

% Optional: MATLAB_THREADS=<n> sets maxNumCompThreads (default: MATLAB's, one per core).
% Runs stock Dynare 7.2 (../_common/use_stock_dynare72.m: the .orig-72 copies of the locally patched files of the install,
% PORTING_STATUS.md, "Local patches in the Dynare 7.2 installs"); the status text goes into the header of each fixture.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
if ~isempty(getenv('MATLAB_THREADS'))
    maxNumCompThreads(str2double(getenv('MATLAB_THREADS')));
end
n_warmup = 5;
n_timed = 50;
outfile = fullfile(getenv('BENCH_DIR'), 'matlab_timings.csv');
t = readtable('nkm_mode_file_point.csv', 'TextType', 'string');
rows = {};
for f = ["pkf", "ivf"]
    dynare(char("nkm_" + f), 'noclearall', 'nograph')
    [dataset_, dataset_info] = makedataset(options_);
    options_ = select_qz_criterium_value(options_);
    bounds = prior_bounds(bayestopt_, options_.prior_trunc);
    if f == "pkf"
        objective = @dsge_likelihood;
    else
        objective = @occbin.IVF_posterior;
    end
    points = {'prior_mean', bayestopt_.p1; 'mode_file_point', t.value};
    for p = 1:size(points, 1)
        x = points{p, 2};
        call = @() objective(x, dataset_, dataset_info, options_, M_, estim_params_, bayestopt_, bounds, ...
                             oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);
        for k = 1:n_warmup
            fval = call();
        end
        times = zeros(n_timed, 1);
        for k = 1:n_timed
            tic; fval = call(); times(k) = toc;
        end
        q = quantile(times, [0.25 0.5 0.75]);
        rows(end+1, :) = {char(f), points{p, 1}, fval, n_timed, min(times), q(1), q(2), q(3), max(times)};
        fprintf('%s %s: fval %.10f, median %.6f s\n', f, points{p, 1}, fval, q(2));
    end
end
fid = fopen(outfile, 'w');
fprintf(fid, '# Written by test/parity/occbin_nkm/time_matlab.m. Dynare %s, MATLAB %s, %s, %s\n', ...
        dynare_version(), version, computer, char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm')));
fprintf(fid, '# maxNumCompThreads %d, %d warm-up calls excluded\n', maxNumCompThreads, n_warmup);
fprintf(fid, '# Dynare files: %s\n', stock_status);
fprintf(fid, 'filter,point,objective,n,min_s,q25_s,median_s,q75_s,max_s\n');
for r = 1:size(rows, 1)
    fprintf(fid, '%s,%s,%.17g,%d,%.6g,%.6g,%.6g,%.6g,%.6g\n', rows{r, :});
end
fclose(fid);
fprintf('wrote %s\n', outfile);
