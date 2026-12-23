% MATLAB Dynare 7.2's PKF objective (minus log posterior), log likelihood and own sensitivity at the
% parameter vectors in points_to_evaluate.csv (columns: point, then one column per estimated
% parameter), e.g. the end point of Dynare.jl's mode search. Writes fixtures_points.csv. Run it
% through run_matlab.sh evaluate_points. No expected values are typed in here; the parameter
% vectors are inputs.

% Runs stock Dynare 7.2 (../_common/use_stock_dynare72.m: the .orig-72 copies of the locally patched files of the install,
% PORTING_STATUS.md, "Local patches in the Dynare 7.2 installs"); the status text goes into the header of each fixture.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
outfile = fullfile(getenv('OUT_DIR'), 'fixtures_points.csv');
dynare('nkm_pkf', 'noclearall', 'nograph')
[dataset_, dataset_info] = makedataset(options_);
options_ = select_qz_criterium_value(options_);
bounds = prior_bounds(bayestopt_, options_.prior_trunc);
objective = @(x, opt_) dsge_likelihood(x, dataset_, dataset_info, opt_, M_, estim_params_, bayestopt_, bounds, ...
                                       oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);
options_db = options_;
options_db.lyapunov_db = true;
pts = readtable('points_to_evaluate.csv', 'TextType', 'string');
fid = fopen(outfile, 'w');
fprintf(fid, '# MATLAB PKF objective at given points. Written by evaluate_points.m; do not edit.\n');
fprintf(fid, '# Dynare %s, MATLAB %s, %s, %s\n', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
fprintf(fid, '# Dynare files: %s\n', stock_status);
fprintf(fid, 'point,quantity,name,value\n');
for p = 1:height(pts)
    x = pts{p, bayestopt_.name'}';
    f = objective(x, options_);
    xp = x;
    xp(1) = xp(1) * (1 + 1e-12);
    clear evaluate_likelihood
    loglik = evaluate_likelihood(x, M_, estim_params_, oo_, options_, bayestopt_);
    pt = char(pts.point(p));
    for i = 1:numel(x)
        fprintf(fid, '%s,param,%s,%.17g\n', pt, bayestopt_.name{i}, x(i));
    end
    fprintf(fid, '%s,objective,,%.17g\n', pt, f);
    fprintf(fid, '%s,loglik,,%.17g\n', pt, loglik);
    fprintf(fid, '%s,sensitivity_doubling,,%.17g\n', pt, objective(x, options_db) - f);
    fprintf(fid, '%s,sensitivity_parameter,,%.17g\n', pt, objective(xp, options_) - f);
end
fclose(fid);
fprintf('evaluate_points: done\n');
