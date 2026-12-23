% MATLAB Dynare 7.2 reference fixtures for the small commands resid, dsample, set_dynare_seed, histval, histval_file,
% estimated_params_bounds and estimated_params_remove (README.md). Run through run_matlab.sh.
% Uses MATLAB Dynare 7.2 only; no expected value is typed in (the histval_file input files are written here from simple input
% numbers and kept in the folder as inputs). Output (OUT_DIR):
%   fixtures_small.csv       ragged rows, no header: run,object,name,v1..  (%.17g)
%   fixtures_small_info.csv  run,kind,name,value : options, sizes, errors, warnings
%   resid_output.txt         the text printed by resid (evalc capture of the dynare run, from the line "Residuals of the static equations")
%   small_checks.txt         comparisons (seed forms, reset, histval variants) and input description
% Runs stock Dynare 7.2 (../_common/use_stock_dynare72.m: the .orig-72 copies of the locally patched files of the install,
% PORTING_STATUS.md, "Local patches in the Dynare 7.2 installs"); the status text goes into the header of each fixture.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
addpath(pwd);
outdir = getenv('OUT_DIR');
global M_ oo_ options_ estim_params_ bayestopt_
t_total = tic;
fv = fopen(fullfile(outdir, 'fixtures_small.csv'), 'w');
fi = fopen(fullfile(outdir, 'fixtures_small_info.csv'), 'w');
fr = fopen(fullfile(outdir, 'resid_output.txt'), 'w');
fc = fopen(fullfile(outdir, 'small_checks.txt'), 'w');
fx('header', fv, 'Reference values of the small commands, ragged rows without header: run,object,name,values.', 'make_fixtures.m', stock_status);
fx('header', fi, 'Information on the small commands fixtures: run,kind,name,value.', 'make_fixtures.m', stock_status);
fprintf(fi, 'run,kind,name,value\n');
fprintf(fr, '# Text printed by resid in MATLAB Dynare 7.2 (R2026a, MACA64, 2026-12-20), captured with evalc around dynare(run); written by make_fixtures.m\n');
fx('header', fc, 'Checks of the small commands fixtures.', 'make_fixtures.m', stock_status);

% ---- input files of histval_file (written by MATLAB from input numbers; kept in the folder) ----
x = [0.1; -0.2; 0.3; -0.4; 0.5]; c = [0.01; 0.02; 0.03; 0.04; 0.05]; e = [0; 0.1; 0.2; 0.3; 0.4];
T = table(x, c, e);
writetable(T, 'hv_nodates.csv');
fid = fopen('hv_dates.csv', 'w'); fprintf(fid, 'date,x,c,e\n'); for i = 1:5, fprintf(fid, '2000Q%d,%.17g,%.17g,%.17g\n', i, x(i), c(i), e(i)); end; fclose(fid);
writetable(T(1:2, :), 'hv_two.csv');
writetable(T(:, {'x', 'e'}), 'hv_missing.csv');
fid = fopen('hv.m', 'w'); fprintf(fid, 'x = [%s];\nc = [%s];\ne = [%s];\n', sprintf('%.17g ', x), sprintf('%.17g ', c), sprintf('%.17g ', e)); fclose(fid);
save('hv.mat', 'x', 'c', 'e');
writetable(T, 'hv.xlsx');
for f = {'hv_nodates.csv', 'hv_dates.csv', 'hv_two.csv', 'hv_missing.csv', 'hv.m', 'hv.mat', 'hv.xlsx'}
    copyfile(f{1}, fullfile(outdir, f{1}));
end
fprintf(fc, 'inputs written: hv_nodates.csv, hv_dates.csv (dates 2000Q1..2000Q5), hv_two.csv (2 rows), hv_missing.csv (no column c), hv.m, hv.mat, hv.xlsx; x=[%s], c=[%s], e=[%s]\n', sprintf('%g ', x), sprintf('%g ', c), sprintf('%g ', e));

% ---- NKM: dseries .mat written by smoother2histval(outfile=...) ----
fx('clear'); global M_ oo_ options_ estim_params_ bayestopt_ %#ok<REDEFGL>
try
    evalc('dynare(''nkm_pkf_smoother_histval_outfile'', ''noclearall'', ''nograph'')');
    fl = dir('nkm_histval_42*'); for f = fl', copyfile(f.name, fullfile(outdir, f.name)); fprintf(fc, 'nkm_make_mat: wrote %s (%d bytes)\n', f.name, f.bytes); end
catch ME
    fprintf(fc, 'nkm_make_mat: ERROR %s\n', ME.message);
end

runs = {};
d = dir('*.mod');
names = sort(cellfun(@(s) s(1:end-4), {d.name}, 'UniformOutput', false));
names = names(~strcmp(names, 'nkm_pkf_smoother_histval_outfile') & ~startsWith(names, 's2h_'));   % s2h_*.mod: make_s2h_fixtures.m
if ~isempty(getenv('ONLY')), names = intersect(names, strsplit(getenv('ONLY'), ','), 'stable'); end
SEED = struct();
KEEP = struct();
for r = 1:numel(names)
    name = names{r};
    fx('clear'); global M_ oo_ options_ estim_params_ bayestopt_ %#ok<REDEFGL>
    t0 = tic; out = '';
    lastwarn('');
    try
        out = evalc('dynare(name, ''noclearall'', ''nograph'');');
    catch ME
        msg = strrep(strrep(ME.message, newline, ' '), ',', ';');
        fprintf(fi, '%s,error,dynare,%s\n', name, msg); fprintf(fc, '%s: ERROR %s\n', name, msg);
        continue
    end
    fprintf(fi, '%s,option,seconds,%.2f\n', name, toc(t0));
    [lw, lid] = lastwarn(); if ~isempty(lw), fprintf(fi, '%s,warning,%s,%s\n', name, lid, strrep(strrep(lw, newline, ' '), ',', ';')); end
    nm = cellstr(M_.endo_names);
    if startsWith(name, 'resid') || strcmp(name, 'fs_resid')
        k = strfind(out, 'Residuals of the static equations');
        fprintf(fr, '\n==== %s ====\n', name);
        if isempty(k), fprintf(fr, '(no residual output)\n'); else, fprintf(fr, '%s\n', out(k(1):end)); end
        z = display_static_residuals(M_, options_, oo_);
        fx('row', fv, sprintf('%s,resid_z,all_equations', name), z);
        fx('row', fv, sprintf('%s,steady_state,all_endo_declaration_order', name), oo_.steady_state);
        fprintf(fi, '%s,option,solve_tolf,%.17g\n%s,option,steady_non_zero,%d\n', name, options_.solve_tolf, name, options_.steady.non_zero);
        fprintf(fi, '%s,option,number_of_printed_residual_lines,%d\n', name, numel(strfind(out, 'Equation number')));
    elseif startsWith(name, 'dsample')
        fprintf(fi, '%s,option,periods,%d\n', name, options_.periods);
        fx('row', fv, sprintf('%s,options_.smpl,value', name), options_.smpl(:)');
        xs = dyn2vec(M_, oo_, options_, 'x');
        fx('row', fv, sprintf('%s,dyn2vec,x', name), xs(:)');
        fx('row', fv, sprintf('%s,endo_simul,x_full', name), oo_.endo_simul(1, :));
        fprintf(fi, '%s,size,endo_simul,%dx%d\n', name, size(oo_.endo_simul));
    elseif startsWith(name, 'seed_')
        fprintf(fi, '%s,option,algo,%s\n%s,option,seed,%.17g\n', name, options_.DynareRandomStreams.algo, name, options_.DynareRandomStreams.seed);
        if ~strcmp(name, 'seed_clock')
            a = randn(1, 5); b = rand(1, 5);
            fx('row', fv, sprintf('%s,randn5,after', name), a); fx('row', fv, sprintf('%s,rand5,after', name), b);
            SEED.(name) = [a b];
        else
            fprintf(fi, '%s,info,clock_seed,not reproducible: seed = %.17g\n', name, options_.DynareRandomStreams.seed);
        end
        if isfield(oo_, 'endo_simul') && any(strcmp(name, {'seed_5_sim', 'seed_mrg32k3a_sim'}))
            fx('row', fv, sprintf('%s,endo_simul,x', name), oo_.endo_simul(1, :));
            fx('row', fv, sprintf('%s,exo_simul,e', name), oo_.exo_simul(:, 1)');
        end
    elseif startsWith(name, 'hv_') || startsWith(name, 'hvf_')
        fprintf(fi, '%s,option,maximum_lag,%d\n%s,option,orig_maximum_lag,%d\n', name, M_.maximum_lag, name, M_.orig_maximum_lag);
        fprintf(fi, '%s,size,endo_histval,%dx%d\n%s,size,exo_histval,%dx%d\n', name, size(M_.endo_histval), name, size(M_.exo_histval));
        for i = 1:size(M_.endo_histval, 1), fx('row', fv, sprintf('%s,endo_histval,%s', name, nm{i}), M_.endo_histval(i, :)); end
        for i = 1:size(M_.exo_histval, 1), fx('row', fv, sprintf('%s,exo_histval,%s', name, M_.exo_names{i}), M_.exo_histval(i, :)); end
        if isfield(M_, 'exo_det_histval') && ~isempty(M_.exo_det_histval), fx('row', fv, sprintf('%s,exo_det_histval,all', name), M_.exo_det_histval(:)'); end
        if isfield(M_, 'histval_dseries') && ~isempty(M_.histval_dseries)
            fprintf(fi, '%s,field,histval_dseries_names,%s\n', name, strjoin(M_.histval_dseries.name', ' '));
        end
        if isfield(oo_, 'forecast') && ~isempty(oo_.forecast)
            for i = 1:min(2, numel(nm)), fx('row', fv, sprintf('%s,forecast.Mean,%s', name, nm{i}), oo_.forecast.Mean.(nm{i})'); end
        end
        if isfield(oo_, 'endo_simul') && (strcmp(name, 'hv_sim') || endsWith(name, '_pf'))
            for i = 1:size(oo_.endo_simul, 1), fx('row', fv, sprintf('%s,endo_simul,%s', name, nm{i}), oo_.endo_simul(i, :)); end
            fx('row', fv, sprintf('%s,exo_simul,e', name), oo_.exo_simul(:, 1)');
        end
        KEEP.(name) = M_.endo_histval;
    elseif startsWith(name, 'ep_')
        fns = {'var_exo', 'var_endo', 'corrx', 'corrn', 'param_vals', 'skew_exo'};
        for q = 1:numel(fns)
            if isfield(estim_params_, fns{q}) && ~isempty(estim_params_.(fns{q}))
                A = estim_params_.(fns{q});
                for i = 1:size(A, 1), fx('row', fv, sprintf('%s,estim_params_.%s,row%d', name, fns{q}, i), A(i, :)); end
            else
                fprintf(fi, '%s,empty,estim_params_.%s,\n', name, fns{q});
            end
        end
        fprintf(fi, '%s,field,estim_params_,%s\n', name, strjoin(fieldnames(estim_params_)', ' '));
        fx('row', fv, sprintf('%s,nvx_nvn_np,counts', name), [estim_params_.nvx estim_params_.nvn estim_params_.np estim_params_.ncx estim_params_.ncn]);
        bf = {'lb', 'ub', 'p1', 'p2', 'p3', 'p4', 'p5', 'p6', 'p7', 'pshape', 'jscale', 'mode', 'mean', 'variance'};
        for q = 1:numel(bf)
            if isfield(bayestopt_, bf{q}), fx('row', fv, sprintf('%s,bayestopt_.%s,all', name, bf{q}), bayestopt_.(bf{q})(:)'); end
        end
        if isfield(bayestopt_, 'name'), fprintf(fi, '%s,field,bayestopt_.name,%s\n', name, strjoin(bayestopt_.name(:)', ' ')); end
        if isfield(oo_, 'posterior') && isfield(oo_.posterior, 'optimization')
            po = oo_.posterior.optimization; pf = fieldnames(po);
            fprintf(fi, '%s,field,oo_.posterior.optimization,%s\n', name, strjoin(pf', ' '));
            for q = 1:numel(pf)
                if isnumeric(po.(pf{q})) && numel(po.(pf{q})) <= 200, fx('row', fv, sprintf('%s,posterior.optimization.%s,all', name, pf{q}), po.(pf{q})(:)'); end
            end
        end
        % log prior and minus log posterior kernel at the starting point (xparam1 of the code: prior mean / initial values)
        try
            opt0 = select_qz_criterium_value(options_);
            xp = set_prior(estim_params_, M_, opt0); xp = xp(:);   % starting values: initial values of estimated_params, prior mean where NaN
            lp = priordens(xp, bayestopt_.pshape, bayestopt_.p6, bayestopt_.p7, bayestopt_.p3, bayestopt_.p4);
            [dataset_, dataset_info] = makedataset(options_);
            opt = select_qz_criterium_value(options_);
            [~, ~, ~, lb, ub] = set_prior(estim_params_, M_, opt);
            bounds = prior_bounds(bayestopt_, opt.prior_trunc); bounds.lb = max(bounds.lb, lb); bounds.ub = min(bounds.ub, ub);
            fval = dsge_likelihood(xp, dataset_, dataset_info, opt, M_, estim_params_, bayestopt_, bounds, oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);
            fx('row', fv, sprintf('%s,point,xparam1', name), xp'); fx('row', fv, sprintf('%s,point,log_prior', name), lp); fx('row', fv, sprintf('%s,point,minus_log_posterior_kernel', name), fval);
            fx('row', fv, sprintf('%s,point,prior_bounds_lb_ub_used', name), [bounds.lb(:)' bounds.ub(:)']);
        catch ME
            fprintf(fi, '%s,error,point_evaluation,%s\n', name, strrep(strrep(ME.message, newline, ' '), ',', ';'));
        end
    end
end
% ---- comparisons ----
fn = fieldnames(SEED);
if isfield(SEED, 'seed_5') && isfield(SEED, 'seed_after_reset')
    fprintf(fc, 'seed_after_reset (seed 5, stoch_simul, then ''reset'') draws equal the seed_5 draws: max |difference| = %g\n', max(abs(SEED.seed_5 - SEED.seed_after_reset)));
end
if isfield(SEED, 'seed_default') && isfield(SEED, 'seed_none')
    fprintf(fc, 'seed_default equals no set_dynare_seed (default stream seed 0, mt19937ar): max |difference| = %g\n', max(abs(SEED.seed_default - SEED.seed_none)));
end
if isfield(SEED, 'seed_default') && isfield(SEED, 'seed_mt19937ar')
    fprintf(fc, 'seed_mt19937ar (seed 7) differs from seed_default: max |difference| = %g\n', max(abs(SEED.seed_default - SEED.seed_mt19937ar)));
end
if isfield(SEED, 'seed_5') && isfield(SEED, 'seed_5_sim'), fprintf(fc, 'seeds stored: %s\n', strjoin(fn', ' ')); end
H = fieldnames(KEEP);
base = {'hvf_csv_nodates', 'hvf_csv_dates', 'hvf_m', 'hvf_mat', 'hvf_xlsx', 'hvf_filename', 'hvf_first_sim'};
for q = 1:numel(base)
    if isfield(KEEP, base{q}) && isfield(KEEP, 'hvf_csv_nodates')
        fprintf(fc, '%s: M_.endo_histval equals that of hvf_csv_nodates: max |difference| = %g\n', base{q}, max(abs(KEEP.(base{q})(:) - KEEP.hvf_csv_nodates(:))));
    end
end
if isfield(KEEP, 'hv_a') && isfield(KEEP, 'hv_c'), fprintf(fc, 'hv_c (adds c(0)=5, a control) vs hv_a: max |difference| in M_.endo_histval = %g\n', max(abs(KEEP.hv_a(:) - KEEP.hv_c(:)))); end
fprintf(fc, 'total time %.1f s\n', toc(t_total));
fclose(fv); fclose(fi); fclose(fr); fclose(fc);
fprintf('make_fixtures: done\n');
