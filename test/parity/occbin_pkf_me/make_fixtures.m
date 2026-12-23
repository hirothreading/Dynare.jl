% Fixtures for the parity test of the OccBin PKF with measurement errors (see README.md). Run it
% through run_matlab.sh. Uses MATLAB Dynare 7.2 routines only; no values are typed in here.
%
% nkm_pkf_me.mod: the NKM model with calibrated measurement errors on yg and pi. At the prior
% mean, the mode-file point and the 200 prior draws of ../occbin_nkm/pkf_branch_scan.csv, MATLAB's
% estimation objective (dsge_likelihood with the PKF), its error code, and the log likelihood
% (the objective minus the log prior, sign changed).

% Runs stock Dynare 7.2 (../_common/use_stock_dynare72.m: the .orig-72 copies of the locally patched files of the install,
% PORTING_STATUS.md, "Local patches in the Dynare 7.2 installs"); the status text goes into the header of each fixture.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
outdir = getenv('OUT_DIR');
if strcmp(getenv('PKF_ME_ESTIMATED'), '1')
    % PKF_ME_ESTIMATED=1: only the case with an estimated measurement error (nkm_pkf_me_est.mod:
    % stderr yg estimated; fixtures_estimated.csv). Points: the prior mean; the mode-file point
    % with the measurement error at 0.0005, 0.002 and 0.004; the 200 prior draws of
    % ../occbin_nkm/pkf_branch_scan.csv with the measurement error at its prior mean.
    dynare('nkm_pkf_me_est', 'noclearall', 'nograph')
    [dataset_, dataset_info] = makedataset(options_);
    options_ = select_qz_criterium_value(options_);
    bounds = prior_bounds(bayestopt_, options_.prior_trunc);
    names = bayestopt_.name(:);
    assert(estim_params_.nvn == 1 && numel(names) == 10, 'one estimated measurement error, first in xparam1');
    mfp = readtable('nkm_mode_file_point.csv', 'TextType', 'string');
    assert(isequal(string(names(2:end)), mfp.name), 'parameter order');
    scan = readtable('pkf_branch_scan.csv', 'CommentStyle', '#');
    points = {'prior_mean', bayestopt_.p1};
    for se = [0.0005, 0.002, 0.004]
        points(end+1, :) = {sprintf('mode_file_point_se_%g', se), [se; mfp.value]};
    end
    for k = 1:height(scan)
        points(end+1, :) = {sprintf('draw_%d', scan.draw(k)), [bayestopt_.p1(1); cellfun(@(n) scan.(n)(k), names(2:end))]};
    end
    fid = fopen(fullfile(outdir, 'fixtures_estimated.csv'), 'w');
    fprintf(fid, '# OccBin PKF with an estimated measurement error, parity fixtures (NKM). Written by make_fixtures.m; do not edit.\n');
    fprintf(fid, '# Dynare %s, MATLAB %s, %s, %s; parameters in the order of xparam1 (index), the measurement error first\n', ...
            dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
    fprintf(fid, '# Dynare files: %s\n', stock_status);
    fprintf(fid, 'point,quantity,index,value\n');
    for p = 1:size(points, 1)
        x = points{p, 2};
        [fval, info] = dsge_likelihood(x, dataset_, dataset_info, options_, M_, estim_params_, bayestopt_, bounds, ...
                                       oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);
        lnprior = priordens(x, bayestopt_.pshape, bayestopt_.p6, bayestopt_.p7, bayestopt_.p3, bayestopt_.p4);
        for i = 1:numel(names)
            fprintf(fid, '%s,param,%d,%.17g\n', points{p, 1}, i, x(i));
        end
        fprintf(fid, '%s,objective,0,%.17g\n', points{p, 1}, fval);
        fprintf(fid, '%s,info,0,%d\n', points{p, 1}, info(1));
        fprintf(fid, '%s,logprior,0,%.17g\n', points{p, 1}, lnprior);
        fprintf(fid, '%s,loglik,0,%.17g\n', points{p, 1}, -(fval + lnprior));
    end
    fclose(fid);
    fprintf('make_fixtures: done (estimated measurement error)\n');
    return
end
dynare('nkm_pkf_me', 'noclearall', 'nograph')
[dataset_, dataset_info] = makedataset(options_);
options_ = select_qz_criterium_value(options_);
bounds = prior_bounds(bayestopt_, options_.prior_trunc);
names = bayestopt_.name(:);
mfp = readtable('nkm_mode_file_point.csv', 'TextType', 'string');
assert(isequal(string(names), mfp.name), 'parameter order');
scan = readtable('pkf_branch_scan.csv', 'CommentStyle', '#');
points = {'prior_mean', bayestopt_.p1; 'mode_file_point', mfp.value};
for k = 1:height(scan)
    points(end+1, :) = {sprintf('draw_%d', scan.draw(k)), cellfun(@(n) scan.(n)(k), names)};
end
fid = fopen(fullfile(outdir, 'fixtures.csv'), 'w');
fprintf(fid, '# OccBin PKF with measurement errors, parity fixtures (NKM). Written by make_fixtures.m; do not edit.\n');
fprintf(fid, '# Dynare %s, MATLAB %s, %s, %s; H = diag(%s)\n', dynare_version(), version, computer, ...
        char(datetime('today', 'Format', 'yyyy-MM-dd')), num2str(diag(M_.H)', '%g '));
fprintf(fid, '# Dynare files: %s\n', stock_status);
fprintf(fid, 'point,quantity,name,value\n');
for p = 1:size(points, 1)
    x = points{p, 2};
    [fval, info] = dsge_likelihood(x, dataset_, dataset_info, options_, M_, estim_params_, bayestopt_, bounds, ...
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
fprintf('make_fixtures: done\n');
