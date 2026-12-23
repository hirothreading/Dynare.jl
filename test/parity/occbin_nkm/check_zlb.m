% Checks that the ZLB constraint actually binds in the evaluations behind fixtures.csv and the
% timing baseline (see README.md). Writes check_zlb.txt. Run it through run_matlab.sh check_zlb.
% - IVF: periods in which the constraint binds in the regime history of occbin.IVF_posterior.
% - PKF: log likelihood with OccBin against the plain linear Kalman filter at the same point
%   (options_.occbin.likelihood.status switched off; riccati_tol = -1, the full filter).

% Runs stock Dynare 7.2 (../_common/use_stock_dynare72.m: the .orig-72 copies of the locally patched files of the install,
% PORTING_STATUS.md, "Local patches in the Dynare 7.2 installs"); the status text goes into the header of each fixture.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
out = fullfile(getenv('OUT_DIR'), 'check_zlb.txt');
fid = fopen(out, 'w');
fprintf(fid, '# Dynare files: %s\n', stock_status);
t = readtable('nkm_mode_file_point.csv', 'TextType', 'string');
for f = ["ivf", "pkf"]
    dynare(char("nkm_" + f), 'noclearall', 'nograph')
    assert(options_.occbin.likelihood.status, 'OccBin likelihood is not switched on');
    fprintf(fid, '%s: options_.occbin.likelihood.status = %d, inversion_filter = %d\n', f, ...
            options_.occbin.likelihood.status, options_.occbin.likelihood.inversion_filter);
    [dataset_, dataset_info] = makedataset(options_);
    options_ = select_qz_criterium_value(options_);
    bounds = prior_bounds(bayestopt_, options_.prior_trunc);
    points = {'prior_mean', bayestopt_.p1; 'mode_file_point', t.value};
    for p = 1:size(points, 1)
        x = points{p, 2};
        args = {x, dataset_, dataset_info, options_, M_, estim_params_, bayestopt_, bounds, ...
                oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state};
        if f == "ivf"
            [fval, ~, ~, ~, ~, ~, ~, ~, ~, ~, ~, rh] = occbin.IVF_posterior(args{:});
            binding = arrayfun(@(r) r.regime(1) == 1 && r.regimestart(1) == 1, rh);
            fprintf(fid, '  %s: objective %.10f; ZLB binds in %d of %d periods (first %d, last %d)\n', ...
                    points{p, 1}, fval, nnz(binding), numel(rh), find(binding, 1), find(binding, 1, 'last'));
        else
            fval_occbin = dsge_likelihood(args{:});
            opt_lin = options_;
            opt_lin.occbin.likelihood.status = false;
            opt_lin.riccati_tol = -1;
            args{4} = opt_lin;
            fval_linear = dsge_likelihood(args{:});
            fprintf(fid, '  %s: objective with OccBin %.10f, linear Kalman filter %.10f, difference %.6g\n', ...
                    points{p, 1}, fval_occbin, fval_linear, fval_occbin - fval_linear);
        end
    end
end
fclose(fid);
fprintf('wrote %s\n', out);
