% Fixtures for the parity test of the OccBin inversion filter (IVF) likelihood (see README.md).
% Run it through run_matlab.sh. Uses MATLAB Dynare 7.2 routines only; no values are typed in here.
%
% The NKM model with occbin_setup(likelihood_inversion_filter) (../occbin_nkm/nkm_ivf.mod). At
% each point, occbin.IVF_posterior (the objective MATLAB's estimation minimizes with the IVF):
% - fixtures.csv: the objective (minus log posterior), its error code, and the log likelihood
%   (the objective minus the log prior, sign changed) at four named points (the prior mean, the
%   mode-file point, MATLAB's and Dynare.jl's newrat end points with the PKF) and at the 200 prior
%   draws of ../occbin_nkm/pkf_branch_scan.csv;
% - trace.csv: for the named points, per period, the filtered shocks and the regime of the
%   period's OccBin solution (binding now, number of regime segments, start of the last one).

% Runs stock Dynare 7.2 (../_common/use_stock_dynare72.m: the .orig-72 copies of the locally patched files of the install,
% PORTING_STATUS.md, "Local patches in the Dynare 7.2 installs"); the status text goes into the header of each fixture.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
outdir = getenv('OUT_DIR');
if strcmp(getenv('IVF_MISSING'), '1')
    % IVF_MISSING=1: only the case with missing observations (nkm_ivf_missing.mod, gaps in 7
    % entries of the data; fixtures_missing.csv, same quantities as fixtures.csv for the prior mean,
    % the mode-file point and the 200 prior draws)
    dynare('nkm_ivf_missing', 'noclearall', 'nograph')
    [dataset_, dataset_info] = makedataset(options_);
    options_ = select_qz_criterium_value(options_);
    assert(nnz(isnan(dataset_.data)) == 7, 'expected 7 missing observations');
    bounds = prior_bounds(bayestopt_, options_.prior_trunc);
    names = bayestopt_.name(:);
    mfp = readtable('nkm_mode_file_point.csv', 'TextType', 'string');
    scan = readtable('pkf_branch_scan.csv', 'CommentStyle', '#');
    points = {'prior_mean', bayestopt_.p1; 'mode_file_point', mfp.value};
    for k = 1:height(scan)
        points(end+1, :) = {sprintf('draw_%d', scan.draw(k)), cellfun(@(n) scan.(n)(k), names)};
    end
    fid = fopen(fullfile(outdir, 'fixtures_missing.csv'), 'w');
    fprintf(fid, '# OccBin IVF parity fixtures with missing observations (NKM). Written by make_fixtures.m; do not edit.\n');
    fprintf(fid, '# Dynare %s, MATLAB %s, %s, %s\n', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
    fprintf(fid, '# Dynare files: %s\n', stock_status);
    fprintf(fid, 'point,quantity,name,value\n');
    for p = 1:size(points, 1)
        x = points{p, 2};
        [fval, info] = occbin.IVF_posterior(x, dataset_, dataset_info, options_, M_, estim_params_, bayestopt_, bounds, ...
                                            oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);
        lnprior = priordens(x, bayestopt_.pshape, bayestopt_.p6, bayestopt_.p7, bayestopt_.p3, bayestopt_.p4);
        for i = 1:numel(names)
            fprintf(fid, '%s,param,%s,%.17g\n', points{p, 1}, names{i}, x(i));
        end
        fprintf(fid, '%s,objective,,%.17g\n', points{p, 1}, fval);
        fprintf(fid, '%s,info,,%d\n', points{p, 1}, info(1));
        fprintf(fid, '%s,loglik,,%.17g\n', points{p, 1}, -(fval + lnprior));
    end
    fclose(fid);
    fprintf('make_fixtures: done (missing observations)\n');
    return
end
dynare('nkm_ivf', 'noclearall', 'nograph')
[dataset_, dataset_info] = makedataset(options_);
options_ = select_qz_criterium_value(options_);
bounds = prior_bounds(bayestopt_, options_.prior_trunc);
names = bayestopt_.name(:);
mfp = readtable('nkm_mode_file_point.csv', 'TextType', 'string');
assert(isequal(string(names), mfp.name), 'parameter order');
fm = readtable('fixtures_mode.csv', 'CommentStyle', '#', 'TextType', 'string');
fm = fm(fm.point == "newrat_end" & fm.quantity == "param", :);
assert(isequal(string(names), fm.name), 'parameter order');
pe = readtable('points_to_evaluate.csv', 'TextType', 'string');
pe = pe(pe.point == "julia_newrat_end", :);
scan = readtable('pkf_branch_scan.csv', 'CommentStyle', '#');
points = {'prior_mean', bayestopt_.p1; 'mode_file_point', mfp.value; 'matlab_newrat_end', fm.value; ...
          'julia_newrat_end', cellfun(@(n) pe.(n), names)};
for k = 1:height(scan)
    points(end+1, :) = {sprintf('draw_%d', scan.draw(k)), cellfun(@(n) scan.(n)(k), names)};
end

fid = fopen(fullfile(outdir, 'fixtures.csv'), 'w');
fprintf(fid, '# OccBin IVF parity fixtures (NKM). Written by make_fixtures.m; do not edit.\n');
fprintf(fid, '# Dynare %s, MATLAB %s, %s, %s\n', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
fprintf(fid, '# Dynare files: %s\n', stock_status);
fprintf(fid, 'point,quantity,name,value\n');
ftr = fopen(fullfile(outdir, 'trace.csv'), 'w');
fprintf(ftr, '# OccBin IVF per-period trace (NKM): filtered shocks and regimes. Written by make_fixtures.m; do not edit.\n');
fprintf(ftr, '# Dynare files: %s\n', stock_status);
fprintf(ftr, 'point,period,%s,binding,n_segments,last_start\n', strjoin(M_.exo_names', ','));
for p = 1:size(points, 1)
    x = points{p, 2};
    [fval, info, ~, ~, ~, ~, ~, ~, ~, ~, innov, regime_history] = occbin.IVF_posterior(x, dataset_, dataset_info, options_, M_, ...
        estim_params_, bayestopt_, bounds, oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);
    lnprior = priordens(x, bayestopt_.pshape, bayestopt_.p6, bayestopt_.p7, bayestopt_.p3, bayestopt_.p4);
    for i = 1:numel(names)
        fprintf(fid, '%s,param,%s,%.17g\n', points{p, 1}, names{i}, x(i));
    end
    fprintf(fid, '%s,objective,,%.17g\n', points{p, 1}, fval);
    fprintf(fid, '%s,info,,%d\n', points{p, 1}, info(1));
    fprintf(fid, '%s,loglik,,%.17g\n', points{p, 1}, -(fval + lnprior));
    if p <= 4 && info(1) == 0
        for t = 1:size(innov, 2)
            r = regime_history(t);
            fprintf(ftr, '%s,%d,%s,%d,%d,%d\n', points{p, 1}, t, ...
                    strjoin(arrayfun(@(v) sprintf('%.17g', v), innov(:, t)', 'UniformOutput', false), ','), ...
                    r.regime(1), numel(r.regime), r.regimestart(end));
        end
    end
end
fclose(fid);
fclose(ftr);
fprintf('make_fixtures: done\n');
