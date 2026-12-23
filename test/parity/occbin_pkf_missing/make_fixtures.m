% Fixtures for the parity test of the OccBin PKF with missing observations (see README.md). Run
% it through run_matlab.sh. Uses MATLAB Dynare 7.2 routines only; no values are typed in here.
%
% nkm_pkf_missing.mod: the NKM model with gaps in the data (nkm_data_missing.csv). At the prior
% mean, the mode-file point and the 200 prior draws of ../occbin_nkm/pkf_branch_scan.csv, MATLAB's
% estimation objective (dsge_likelihood with the PKF), its error code, and the log likelihood
% (the objective minus the log prior, sign changed).

% Runs stock Dynare 7.2 (../_common/use_stock_dynare72.m: the .orig-72 copies of the locally patched files of the install,
% PORTING_STATUS.md, "Local patches in the Dynare 7.2 installs"); the status text goes into the header of each fixture.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
outdir = getenv('OUT_DIR');
dynare('nkm_pkf_missing', 'noclearall', 'nograph')
[dataset_, dataset_info] = makedataset(options_);
% the gaps of the data file must reach the filter as NaN
[tt, jj] = find(isnan(dataset_.data));
assert(numel(tt) == 10, 'expected 10 missing observations');
missing_list = strjoin(arrayfun(@(k) sprintf('%d:%s', tt(k), options_.varobs{jj(k)}), 1:numel(tt), 'UniformOutput', false), ' ');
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
fprintf(fid, '# OccBin PKF with missing observations, parity fixtures (NKM). Written by make_fixtures.m; do not edit.\n');
fprintf(fid, '# Dynare %s, MATLAB %s, %s, %s; missing (period:variable): %s\n', dynare_version(), version, computer, ...
        char(datetime('today', 'Format', 'yyyy-MM-dd')), missing_list);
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
