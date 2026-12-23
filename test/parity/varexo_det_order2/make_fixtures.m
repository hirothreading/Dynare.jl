% MATLAB Dynare 7.2 reference fixtures for deterministic exogenous variables (varexo_det) at order 2:
% the decision rule of stoch_simul (oo_.dr: ghx, ghu, ghxx, ghxu, ghuu, ghs2, and the varexo_det terms
% ghud{k}, ghxud{k}, ghuud{k}, ghudud{j,i} of stochastic_solvers.m), the theoretical moments, the forecast
% (oo_.forecast, simulate_varexo_det_order_2 of simult_varexo_det.m) with the standard normal draws of its
% simulated bands, and MATLAB's errors (pruning, order 3, k_order_solver, the linear-model fallback).
% No OccBin, no MCMC: the stock-7.2 switch (../_common/use_stock_dynare72.m) is not needed.
% Run through run_matlab.sh. Uses MATLAB Dynare 7.2 routines only; no expected value is typed in.
%
% Output (OUT_DIR):
%   fixtures_dr.csv        run,object,index,values: order_var, ys, counts (nstatic npred nboth nfwrd), exo_det_length,
%                          ghx, ghu, ghxx, ghxu, ghuu (one row per decision-rule row, index = row), ghs2 (index 0),
%                          ghud_<k>, ghxud_<k>, ghuud_<k> (k = 1..numel), ghudud_<j>_<i> (the non-empty cells, j <= i),
%                          one row per decision-rule row; exo_det_steady_state; var (oo_.var, one row per index),
%                          mean (oo_.mean); %.17g
%   fixtures_forecast.csv  oo_.forecast: run,object,variable,values (periods 1..horizon)
%   fixtures_info.csv      run,kind,name,value: names, option (order, periods, conf_sig, pruning, horizon,
%                          sim_horizon = number of simulated periods, nxs), field (variables per object),
%                          error (stage stoch_simul or forecast: MATLAB's message), warning (lastwarn)
%   fixtures_draws.csv     run,replication,values: the draws randn(nxs, sim_horizon) of the simulated bands
%                          (column-major), regenerated after set_dynare_seed(11) as simult_varexo_det.m draws them
%   forecast_checks.txt    replay check: after set_dynare_seed(11), simult_varexo_det called again with the arguments
%                          of forecasts.run gives oo_.forecast's bands (max |difference|)
addpath(pwd);
outdir = getenv('OUT_DIR');
global M_ oo_ options_
runs = {'o2_det1', 'o2_det1_list', 'o2_det1_short', 'o2_det1_pruning', 'o2_det2', 'o2_aux', ...
        'o2_det1_o3', 'o2_det1_korder', 'small_det_o2', 'small_det_o3', 'o2_det1_o1_korder', 'o2_noshock'};
if ~isempty(getenv('ONLY')), runs = strsplit(getenv('ONLY'), ','); end
fr = fopen(fullfile(outdir, 'fixtures_dr.csv'), 'w');
fv = fopen(fullfile(outdir, 'fixtures_forecast.csv'), 'w');
fi = fopen(fullfile(outdir, 'fixtures_info.csv'), 'w');
fd = fopen(fullfile(outdir, 'fixtures_draws.csv'), 'w');
fx('header', fr, 'Decision rule of stoch_simul with varexo_det at order 2 (oo_.dr, decision-rule order): run,object,index,values.', 'make_fixtures.m');
fx('header', fv, 'oo_.forecast with varexo_det at order 2, ragged rows: run,object,variable,values for the forecast periods 1..T.', 'make_fixtures.m');
fx('header', fi, 'Information on the varexo_det order-2 fixtures: run,kind,name,value.', 'make_fixtures.m');
fx('header', fd, 'Standard normal draws randn(nxs,sim_horizon) (column-major) of the simulated forecast bands, one row per replication: run,replication,values. Seed: set_dynare_seed(11) before forecast.', 'make_fixtures.m');
fprintf(fi, 'run,kind,name,value\n');
fc = fopen(fullfile(outdir, 'forecast_checks.txt'), 'w');
fx('header', fc, 'Replay checks of the simulated bands of the varexo_det order-2 forecasts.', 'make_fixtures.m');
for r = 1:numel(runs)
    name = runs{r};
    fx('clear');
    global M_ oo_ options_ %#ok<REDEFGL>
    lastwarn('');
    stage = '';
    try
        dynare(name, 'noclearall', 'nograph');
    catch ME
        msg = strrep(strrep(ME.message, newline, ' '), ',', ';');
        if isfield(oo_, 'dr') && isstruct(oo_.dr) && isfield(oo_.dr, 'ghx') && ~isempty(oo_.dr.ghx), stage = 'forecast'; else, stage = 'stoch_simul'; end
        fprintf(fi, '%s,error,%s,%s\n', name, stage, msg);
    end
    w = lastwarn();
    if ~isempty(w), fprintf(fi, '%s,warning,lastwarn,%s\n', name, strrep(strrep(w, newline, ' '), ',', ';')); end
    if strcmp(stage, 'stoch_simul'), continue, end
    nm = cellstr(M_.endo_names);
    dr = oo_.dr;
    fprintf(fi, '%s,names,endo,%s\n', name, strjoin(nm', ' '));
    fprintf(fi, '%s,names,exo_det,%s\n', name, strjoin(cellstr(M_.exo_det_names)', ' '));
    fprintf(fi, '%s,option,order,%d\n%s,option,pruning,%d\n', name, options_.order, name, options_.pruning);
    fprintf(fi, '%s,option,periods,%d\n%s,option,conf_sig,%.17g\n', name, options_.periods, name, options_.forecasts.conf_sig);
    fprintf(fi, '%s,option,maximum_lag,%d\n%s,option,maximum_lead,%d\n', name, M_.maximum_lag, name, M_.maximum_lead);
    fx('row', fr, sprintf('%s,order_var,0', name), dr.order_var);
    fx('row', fr, sprintf('%s,ys,0', name), dr.ys);
    fx('row', fr, sprintf('%s,counts,0', name), [M_.nstatic, M_.npred, M_.nboth, M_.nfwrd]);
    fx('row', fr, sprintf('%s,exo_det_length,0', name), dr.exo_det_length);
    fx('row', fr, sprintf('%s,exo_det_steady_state,0', name), oo_.exo_det_steady_state);
    mats = {'ghx', 'ghu', 'ghxx', 'ghxu', 'ghuu'};
    for m = 1:numel(mats)
        if isfield(dr, mats{m})
            A = dr.(mats{m});
            for i = 1:size(A, 1), fx('row', fr, sprintf('%s,%s,%d', name, mats{m}, i), A(i, :)); end
        end
    end
    if isfield(dr, 'ghs2'), fx('row', fr, sprintf('%s,ghs2,0', name), dr.ghs2); end
    cells = {'ghud', 'ghxud', 'ghuud'};
    for m = 1:numel(cells)
        if isfield(dr, cells{m})
            C = dr.(cells{m});
            fprintf(fi, '%s,option,numel_%s,%d\n', name, cells{m}, numel(C));
            for k = 1:numel(C)
                for i = 1:size(C{k}, 1), fx('row', fr, sprintf('%s,%s_%d,%d', name, cells{m}, k, i), C{k}(i, :)); end
            end
        end
    end
    if isfield(dr, 'ghudud')
        C = dr.ghudud;
        fprintf(fi, '%s,option,size_ghudud,%d %d\n', name, size(C, 1), size(C, 2));
        for j = 1:size(C, 1)
            for i = 1:size(C, 2)
                if isempty(C{j, i}), continue, end
                for row = 1:size(C{j, i}, 1), fx('row', fr, sprintf('%s,ghudud_%d_%d,%d', name, j, i, row), C{j, i}(row, :)); end
            end
        end
    end
    if isfield(oo_, 'var') && ~isempty(oo_.var)
        for i = 1:size(oo_.var, 1), fx('row', fr, sprintf('%s,var,%d', name, i), oo_.var(i, :)); end
        fx('row', fr, sprintf('%s,mean,0', name), oo_.mean);
    end
    if ~isfield(oo_, 'forecast'), continue, end
    F = oo_.forecast; mom = fieldnames(F);
    for a = 1:numel(mom)
        vn = fieldnames(F.(mom{a}));
        for b = 1:numel(vn)
            fx('row', fv, sprintf('%s,%s,%s', name, mom{a}, vn{b}), F.(mom{a}).(vn{b}));
        end
        fprintf(fi, '%s,field,%s,%s\n', name, mom{a}, strjoin(vn', ' '));
    end
    % the draws of the simulated bands: forecasts.run builds the path (make_ex_), simulates over
    % max(horizon, rows of the path - maximum_lag) periods; simult_varexo_det.m draws randn(nxs, that) per
    % replication, nothing else is drawn between set_dynare_seed and that loop
    horizon = options_.periods; if horizon == 0, horizon = 5; end
    oo2 = make_ex_(M_, options_, oo_);
    sim_horizon = max(horizon, size(oo2.exo_det_simul, 1) - M_.maximum_lag);
    i_exo_var = setdiff(1:M_.exo_nbr, find(diag(M_.Sigma_e) == 0));
    nxs = length(i_exo_var);
    fprintf(fi, '%s,option,horizon,%d\n%s,option,sim_horizon,%d\n%s,option,nxs,%d\n%s,option,forecast_replic,%d\n', ...
            name, horizon, name, sim_horizon, name, nxs, name, options_.forecast_replic);
    set_dynare_seed(11);
    for b = 1:options_.forecast_replic
        z = randn(nxs, sim_horizon);
        fx('row', fd, sprintf('%s,%d', name, b), z(:));
    end
    % replay: the same call as forecasts.run (y0 = steady state: no histval in these runs)
    vl = fieldnames(F.Mean);
    if horizon > size(oo2.exo_det_simul, 1) - M_.maximum_lag
        oo2.exo_det_simul = [oo2.exo_det_simul; repmat(oo2.exo_det_steady_state', horizon - (size(oo2.exo_det_simul, 1) - M_.maximum_lag), 1)];
    end
    set_dynare_seed(11);
    [~, yf_CI] = simult_varexo_det(repmat(oo_.dr.ys, 1, M_.maximum_lag), zeros(sim_horizon, M_.exo_nbr), oo2.exo_det_simul, ...
                                   options_.order, vl, M_, oo_.dr, oo_.exo_det_steady_state, options_);
    g = 0;
    for b = 1:numel(vl)
        g = max(g, max(abs(yf_CI(b, M_.maximum_lag+(1:horizon), 1)' - F.HPDinf.(vl{b}))));
        g = max(g, max(abs(yf_CI(b, M_.maximum_lag+(1:horizon), 2)' - F.HPDsup.(vl{b}))));
    end
    fprintf(fc, '%s: replay of HPDinf/HPDsup with simult_varexo_det after set_dynare_seed(11): max |difference| = %g\n', name, g);
end
fclose(fr); fclose(fv); fclose(fi); fclose(fd); fclose(fc);
disp('make_fixtures: done');
