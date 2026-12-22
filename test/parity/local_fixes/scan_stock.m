% Looks for parameter points of nkm_pkf.mod (NKM with the PKF likelihood) where stock Dynare 7.2's
% dsge_likelihood returns a finite objective of size above 1e7 with info = 0 (what the local patch
% of dsge_likelihood.m rejects), or raises an error (e.g. "NaN values cannot be converted to
% logicals", what the local patch of +occbin/solver.m prevents). Runs the stock files
% (use_stock_dynare72). Draws uniformly in a wide box inside the prior support (fixed seed), for at
% most 8 minutes. Writes scan_stock.csv (every draw that is finite and above 1e7 in size with
% info 0, or that errors) and scan_stock.txt (counts by info code). Run it through
% run_matlab.sh scan_stock. No expected values are typed in here.

stock = use_stock_dynare72();
outdir = getenv('OUT_DIR');
dynare('nkm_pkf', 'noclearall', 'nograph')
[dataset_, dataset_info] = makedataset(options_);
options_ = select_qz_criterium_value(options_);
bounds = prior_bounds(bayestopt_, options_.prior_trunc);
call = @(x) dsge_likelihood(x, dataset_, dataset_info, options_, M_, estim_params_, bayestopt_, bounds, ...
                            oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);
% the box: varphip phipi phiy h rhos rhoi sigz sigs sigi (bayestopt_.name order, checked)
assert(isequal(bayestopt_.name', {'varphip','phipi','phiy','h','rhos','rhoi','sigz','sigs','sigi'}));
lo = [1; 0.5; 0; 0.01; 0.01; 0.01; 1e-4; 1e-4; 1e-4];
hi = [300; 5; 3; 0.99; 0.99; 0.99; 0.05; 0.05; 0.05];
lo = max(lo, bounds.lb);
hi = min(hi, bounds.ub);
rng(20261222, 'twister');
fid = fopen(fullfile(outdir, 'scan_stock.csv'), 'w');
fx('header', fid, ['Stock Dynare 7.2 dsge_likelihood (PKF) of nkm_pkf.mod at uniform draws in a box; rows: finite |fval| > 1e7 with info 0, or an error. Run with ' stock], 'scan_stock.m');
fprintf(fid, 'draw,%s,fval,info1,info2,info4,exit_flag,error\n', strjoin(bayestopt_.name', ','));
codes = containers.Map('KeyType', 'double', 'ValueType', 'double');
nerr = 0; nbig = 0; d = 0;
t0 = tic;
while toc(t0) < 480
    d = d + 1;
    x = lo + rand(9, 1) .* (hi - lo);
    err = '';
    try
        [fval, info, exit_flag] = call(x);
        info = [info(:)' zeros(1, 4)];
    catch ME
        fval = NaN; info = NaN(1, 4); exit_flag = NaN;
        err = strrep([ME.identifier ' ' ME.message], ',', ';');
        err = strrep(err, newline, ' ');
    end
    if isempty(err)
        k = info(1);
    else
        k = -1;
    end
    if isKey(codes, k), codes(k) = codes(k) + 1; else, codes(k) = 1; end
    big = isempty(err) && info(1) == 0 && isfinite(fval) && abs(fval) > 1e7;
    nbig = nbig + big; nerr = nerr + ~isempty(err);
    if big || ~isempty(err)
        fprintf(fid, '%d,%s,%.17g,%.17g,%.17g,%.17g,%.17g,%s\n', d, strjoin(arrayfun(@(v) sprintf('%.17g', v), x', 'UniformOutput', false), ','), ...
                fval, info(1), info(2), info(4), exit_flag, err);
    end
end
fclose(fid);
fid = fopen(fullfile(outdir, 'scan_stock.txt'), 'w');
fprintf(fid, 'scan_stock.m: %d draws in %.0f s (%s); Dynare %s, MATLAB %s, %s\n', d, toc(t0), stock, dynare_version(), version, computer);
fprintf(fid, 'finite |fval| > 1e7 with info 0: %d; errors: %d\n', nbig, nerr);
fprintf(fid, 'count by info(1) (-1: an error):\n');
ks = cell2mat(keys(codes));
for k = ks
    fprintf(fid, '  %d: %d\n', k, codes(k));
end
fclose(fid);
fprintf('scan_stock: done\n');
