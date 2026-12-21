% MATLAB Dynare 7.2 reference fixtures for models with deterministic exogenous variables (varexo_det):
% the decision rule of stoch_simul at order 1 (oo_.dr.ghud, a cell per lead, and oo_.dr.exo_det_length), the
% deterministic path oo_.exo_det_simul built by forecasts.run (make_ex_.m) and oo_.forecast (README.md).
% Run through run_matlab.sh:  ./run_matlab.sh make_fixtures_exodet
% Uses MATLAB Dynare 7.2 routines only; no expected value is typed in.
%
% Output (OUT_DIR):
%   fixtures_exodet_dr.csv             run,object,index,values: order_var, state_var, ys, counts (nstatic npred nboth nfwrd),
%                                      eigval_abs (sorted moduli of oo_.dr.eigval),
%                                      ghx and ghu (one row per decision-rule row, index = row), exo_det_length,
%                                      ghud_<k> (k = 1..numel(oo_.dr.ghud), one row per decision-rule row),
%                                      exo_det_steady_state, exo_steady_state,
%                                      var (oo_.var, one row per index), mean (oo_.mean); values %.17g
%                                      (oo_.exo_det_simul stays empty: forecasts.run builds it on its local copy of oo_;
%                                      oo_.forecast.Exogenous has the path)
%   fixtures_forecast_exodet.csv       oo_.forecast, same format as fixtures_forecast.csv (run,object,variable,values)
%   fixtures_forecast_exodet_info.csv  same format as fixtures_forecast_info.csv (run,kind,name,value), plus kind 'names'
addpath(pwd);
outdir = getenv('OUT_DIR');
global M_ oo_ options_
runs = {'small_det', 'det2', 'det2_short', 'det2_noperiods', 'det_xshock', 'det_fwd', 'det_bwd'};
if ~isempty(getenv('ONLY')), runs = strsplit(getenv('ONLY'), ','); end
fr = fopen(fullfile(outdir, 'fixtures_exodet_dr.csv'), 'w');
fv = fopen(fullfile(outdir, 'fixtures_forecast_exodet.csv'), 'w');
fi = fopen(fullfile(outdir, 'fixtures_forecast_exodet_info.csv'), 'w');
fx('header', fr, 'Decision rule with varexo_det (oo_.dr in decision-rule order): run,object,index,values.', 'make_fixtures_exodet.m');
fx('header', fv, 'oo_.forecast of the varexo_det fixtures, ragged rows without header: run,object,variable,values for the forecast periods 1..T.', 'make_fixtures_exodet.m');
fx('header', fi, 'Information on the varexo_det forecast fixtures: run,kind,name,value (kinds: ys, option, field, names, error).', 'make_fixtures_exodet.m');
fprintf(fi, 'run,kind,name,value\n');
for r = 1:numel(runs)
    name = runs{r};
    fx('clear');
    global M_ oo_ options_ %#ok<REDEFGL>
    try
        dynare(name, 'noclearall', 'nograph');
    catch ME
        msg = strrep(strrep(ME.message, newline, ' '), ',', ';');
        fprintf(fi, '%s,error,dynare,%s\n', name, msg);
        continue
    end
    nm = cellstr(M_.endo_names);
    dr = oo_.dr;
    fprintf(fi, '%s,names,endo,%s\n', name, strjoin(nm', ' '));
    fprintf(fi, '%s,names,exo_det,%s\n', name, strjoin(cellstr(M_.exo_det_names)', ' '));
    fprintf(fi, '%s,names,orig_endo,%s\n', name, strjoin(nm(1:M_.orig_endo_nbr)', ' '));
    for i = 1:numel(nm), fprintf(fi, '%s,ys,%s,%.17g\n', name, nm{i}, dr.ys(i)); end
    fprintf(fi, '%s,option,conf_sig,%.17g\n%s,option,periods,%d\n%s,option,order,%d\n', name, options_.forecasts.conf_sig, name, options_.periods, name, options_.order);
    fprintf(fi, '%s,option,maximum_lag,%d\n%s,option,maximum_lead,%d\n', name, M_.maximum_lag, name, M_.maximum_lead);
    fx('row', fr, sprintf('%s,order_var,0', name), dr.order_var);
    fx('row', fr, sprintf('%s,state_var,0', name), dr.state_var);
    fx('row', fr, sprintf('%s,ys,0', name), dr.ys);
    fx('row', fr, sprintf('%s,counts,0', name), [M_.nstatic, M_.npred, M_.nboth, M_.nfwrd]);
    fx('row', fr, sprintf('%s,eigval_abs,0', name), sort(abs(dr.eigval)));
    for i = 1:size(dr.ghx, 1), fx('row', fr, sprintf('%s,ghx,%d', name, i), dr.ghx(i, :)); end
    for i = 1:size(dr.ghu, 1), fx('row', fr, sprintf('%s,ghu,%d', name, i), dr.ghu(i, :)); end
    fx('row', fr, sprintf('%s,exo_det_length,0', name), dr.exo_det_length);
    for k = 1:numel(dr.ghud)
        for i = 1:size(dr.ghud{k}, 1), fx('row', fr, sprintf('%s,ghud_%d,%d', name, k, i), dr.ghud{k}(i, :)); end
    end
    fx('row', fr, sprintf('%s,exo_det_steady_state,0', name), oo_.exo_det_steady_state);
    fx('row', fr, sprintf('%s,exo_steady_state,0', name), oo_.exo_steady_state);
    if isfield(oo_, 'var')
        for i = 1:size(oo_.var, 1), fx('row', fr, sprintf('%s,var,%d', name, i), oo_.var(i, :)); end
        fx('row', fr, sprintf('%s,mean,0', name), oo_.mean);
    end
    if strcmp(name, 'small_det'), continue, end   % its oo_.forecast is in fixtures_forecast.csv (make_fixtures.m)
    if ~isfield(oo_, 'forecast')
        fprintf(fi, '%s,error,forecast,no oo_.forecast\n', name); continue
    end
    F = oo_.forecast; mom = fieldnames(F);
    for a = 1:numel(mom)
        vn = fieldnames(F.(mom{a}));
        for b = 1:numel(vn)
            fx('row', fv, sprintf('%s,%s,%s', name, mom{a}, vn{b}), F.(mom{a}).(vn{b}));
        end
        fprintf(fi, '%s,field,%s,%s\n', name, mom{a}, strjoin(vn', ' '));
    end
end
fclose(fr); fclose(fv); fclose(fi);
disp('make_fixtures_exodet: done');
