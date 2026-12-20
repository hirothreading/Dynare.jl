% Fixtures for the parity test of the OccBin PKF with measurement errors (see README.md). Run it
% through run_matlab.sh. Uses MATLAB Dynare 7.2 routines only; no values are typed in here.
%
% nkm_pkf_me.mod: the NKM model with calibrated measurement errors on yg and pi. At the prior
% mean, the mode-file point and the 200 prior draws of ../occbin_nkm/pkf_branch_scan.csv, MATLAB's
% estimation objective (dsge_likelihood with the PKF), its error code, and the log likelihood
% (the objective minus the log prior, sign changed).

outdir = getenv('OUT_DIR');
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
