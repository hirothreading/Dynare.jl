function make_fixtures_options()
% More fixtures of the parity test of the forecasts per posterior draw with OccBin constraints: diffuse_filter, lik_init = 5,
% presample and smoothed_state_uncertainty (README.md, "Options of the filter and random initial states"). Run through
% run_matlab_options.sh. Uses MATLAB Dynare 7.2 only; nothing is typed in.
%
% As make_fixtures.m (its corrections of prior_posterior_statistics_core.m, the same recording of the parameter and shock
% draws), on nkm_forecast_mcmc_options.mod: each case runs twice with the same seed, stock (stock_<case>.csv: the posterior
% means, or the error that stops it) and corrected (<case>.csv). With smoothed_state_uncertainty the random initial state of
% each draw is recorded too (../occbin_filter_options/record_initial_state72.m; <case>_initial.csv); with diffuse_filter as
% well, the corrected run also has the N_1 line of missing_DiffuseKalmanSmootherH3_Z.m corrected
% (../_common/use_fixed_diffuse_smoother72.m). checks_options.txt: the forecasts against direct calls of occbin.solver, and
% what lik_init = 4 does on this machine.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
outdir = getenv('OUT_DIR');
nl = newline;
core = 'estimation/prior_posterior_statistics_core.m';
% the corrections of make_fixtures.m
call1 = '                    [~, error_flag, yf] = occbin.forecast(options_,M_,oo_.dr,oo_.steady_state,oo_.exo_steady_state,oo_.exo_det_steady_state,8);';
call2 = '                    [~, error_flag, yf1] = occbin.forecast(options_,M_,oo_.dr,oo_.steady_state,oo_.exo_steady_state,oo_.exo_det_steady_state,8);';
hist = '                    M_.endo_histval=yyyy(oo_.dr.inv_order_var);';
add1 = '                    yf = yf+repmat(SteadyState'',horizon+maxlag,1);';
add2 = '                    yf1 = yf1 + repmat(SteadyState'',[horizon+maxlag,1,1]);';
corrections = {call1, strrep(call1, ',8);', ',horizon);'); ...
               call2, strrep(call2, ',8);', ',horizon);'); ...
               hist, strrep(hist, 'yyyy(oo_.dr.inv_order_var);', 'yyyy(oo_.dr.inv_order_var)+oo_.steady_state;'); ...
               add1, strrep(add1, 'yf = yf+repmat(SteadyState'',horizon+maxlag,1);', 'if ~options_.occbin.smoother.status, yf = yf+repmat(SteadyState'',horizon+maxlag,1); end'); ...
               add2, strrep(add2, 'yf1 = yf1 + repmat(SteadyState'',[horizon+maxlag,1,1]);', 'if ~options_.occbin.smoother.status, yf1 = yf1 + repmat(SteadyState'',[horizon+maxlag,1,1]); end')};
% recording (after the corrections; no result changes)
g = 'R_=getappdata(0,''OFM''); '; s = ' setappdata(0,''OFM'',R_);';
yyyy = ['                yyyy = alphahat(iendo,i_last_obs);' nl];
st1 = '                stock_forcst_mean(:,:,irun(6)) = yf(maxlag+1:end,:)'';';
st2 = '                stock_forcst_point(:,:,irun(7)) = yf1(maxlag+1:end,:)'';';
record = {yyyy, [yyyy g 'R_.draw{end+1}=struct(''deep'',deep(:)'',''M'',M_,''options'',options_,''dr'',oo_.dr,''oss'',oo_.steady_state,''exo'',oo_.exo_steady_state,''exodet'',oo_.exo_det_steady_state,''ss'',SteadyState,''y0'',yyyy(oo_.dr.inv_order_var)); R_.draw{end}.regime=oo_.occbin.smoother.regime_history(gend);' s nl]; ...
          st1, [st1 ' ' g 'R_.draw{end}.mean=stock_forcst_mean(:,:,irun(6));' s]; ...
          st2, [st2 ' ' g 'R_.draw{end}.point=stock_forcst_point(:,:,irun(7));' s]};
rnd = '        SHOCKS_add = randn(forecast_horizon*effective_exo_nbr,opts.replic);';
use_replaced_dynare72('+occbin/forecast.m', {rnd, [rnd ' ' g 'R_.z{end+1}=SHOCKS_add(:)'';' s]});
corrected_status = [stock_status '; CORRECTED: in a copy of ' core ', the horizon of occbin.forecast is options_.forecast (not 8), its initial state is in levels, the steady state is not added to its result (README.md, "Corrections")'];
h = 8;
%        case  unit root  options                                        random initial states
cases = {'d8',  1, 'diffuse_filter',                               0; ...
         'e8',  1, 'lik_init=5',                                   0; ...
         'n8',  0, 'lik_init=5',                                   0; ...
         's8',  0, 'presample=10',                                 0; ...
         'u8',  0, 'smoothed_state_uncertainty',                   1; ...
         'w8',  1, 'diffuse_filter, smoothed_state_uncertainty',   1};
data = {'nkm_data.csv', 'occopt_rw_full.csv'};
src = fileread('nkm_forecast_mcmc_options.mod');
only = getenv('ONLY');      % exploration, with OUT_DIR elsewhere
chk = fopen(fullfile(outdir, 'checks_options.txt'), 'w');
fx('header', chk, 'Corrected and stock forecasts against direct calls of occbin.solver at each draw (as checks.txt): largest absolute gaps.', 'make_fixtures_options.m', stock_status);
for q = 1:size(cases, 1)
    [tag, rw, opts, random] = cases{q, :};
    if ~isempty(only) && isempty(regexp(tag, only, 'once')), continue, end
    mname = ['ofm_' tag];
    write_mod(mname, rw, data{rw+1}, opts, src);
    what = sprintf('case %s: %s, %s, nobs = 60, forecast = 8, %s; nkm_forecast_mcmc_options.mod, seed 20261225, mh_replic = 50, sub_draws = 10.', tag, iff(rw, 'NKM with a unit root (nkm_rw.inc)', 'NKM'), data{rw+1}, opts);
    ris = cell(0, 2);
    if random, ris = record_initial_state72(); end
    %% stock
    use_fixed_diffuse_smoother72('off');
    use_replaced_dynare72(core, [record; ris]);
    [oo_s, M, ~, R_s, ~, err] = run_case(mname);
    fid = fopen(fullfile(outdir, ['stock_' tag '.csv']), 'w');
    fx('header', fid, ['STOCK Dynare 7.2, forecasts per posterior draw with OccBin, ' what], 'make_fixtures_options.m', stock_status);
    fprintf(fid, 'quantity,stat,name,period,value\n');
    if isempty(err)
        write_stats(fid, oo_s, 'MeanForecast', {'Mean'});
        write_stats(fid, oo_s, 'PointForecast', {'Mean'});
    else
        fprintf(fid, 'error,"%s",,0,NaN\n', strrep(strrep(err, nl, ' '), '"', ''''));
    end
    fclose(fid);
    %% corrected
    status = corrected_status;
    if rw && random, status = [status '; and ' use_fixed_diffuse_smoother72('h3_n1')]; end %#ok<AGROW>
    use_replaced_dynare72(core, [corrections; record; ris]);
    [oo_c, M, ~, R_c, I_c, errc] = run_case(mname);
    if ~isempty(errc)
        fprintf(chk, '%s: the corrected run stops too: %s\n', tag, strrep(errc, nl, ' '));
        continue
    end
    % the same parameter and shock draws as the stock run (as far as that one went)
    for j = 1:numel(R_s.draw), assert(isequal(R_s.draw{j}.deep, R_c.draw{j}.deep)); end
    if isempty(err), assert(isequal(R_s.z, R_c.z)); end
    nd = numel(R_c.draw);
    assert(nd == 10);
    fid = fopen(fullfile(outdir, [tag '.csv']), 'w');
    fx('header', fid, ['Forecasts per posterior draw with OccBin, ' what ' Statistics over the draws; draws: param (by name), z (shock x period, column-major), binding and duration of the last smoothed period''s regime, last (the last smoothed values), mean, point (levels).'], 'make_fixtures_options.m', status);
    fprintf(fid, 'quantity,stat,name,period,value\n');
    write_stats(fid, oo_c, 'MeanForecast', {'Mean', 'Median', 'Var'});
    write_stats(fid, oo_c, 'PointForecast', {'Mean', 'Median', 'Var'});
    global bayestopt_ %#ok<TLEV,GVMIS>
    gap = zeros(1, 5);
    for j = 1:nd
        d = R_c.draw{j};
        put(fid, 'param', j, bayestopt_.name, d.deep(:));
        put(fid, 'z', j, {''}, R_c.z{j});
        fprintf(fid, 'binding,%d,,0,%d\nduration,%d,,0,%d\n', j, d.regime.regime(1), j, d.regime.regimestart(end) - 1);
        put(fid, 'last', j, M.endo_names, d.y0 + d.ss);
        put(fid, 'mean', j, M.endo_names, d.mean);
        put(fid, 'point', j, M.endo_names, d.point);
        % direct simulations
        A = direct(d, h, d.y0, zeros(h, M.exo_nbr));
        [U, S] = svd(d.M.Sigma_e);
        P = direct(d, h, d.y0, transpose(U*sqrt(S)*reshape(R_c.z{j}, M.exo_nbr, h)));
        gap(1) = max(gap(1), max(max(abs(d.mean' - A.piecewise))));
        gap(2) = max(gap(2), max(max(abs(d.point' - P.piecewise))));
        gap(3) = max(gap(3), max(max(abs(A.linear - A.piecewise))));
        if isempty(err)
            e = R_s.draw{j};      % with random initial states and a unit root stock MATLAB has other smoothed values
            B = direct(e, h, e.y0 - e.oss, zeros(h, M.exo_nbr));
            gap(4) = max(gap(4), max(max(abs(e.mean' - A.piecewise))));
            gap(5) = max(gap(5), max(max(abs(e.mean' - e.ss' - B.piecewise))));
        end
    end
    fclose(fid);
    if random
        fid = fopen(fullfile(outdir, [tag '_initial.csv']), 'w');
        fx('header', fid, ['The random initial states of the smoother, ' what ' Ragged rows without header: variant,draw,object,name,values (../occbin_filter_options/write_initial_state72.m)'], 'make_fixtures_options.m', status);
        write_initial_state72(fid, 'fixed', I_c, M, {'initial'});
        fclose(fid);
    end
    if ~isempty(err), gap(4:5) = NaN; end
    nb = sum(cellfun(@(d) d.regime.regime(1) == 1, R_c.draw));
    line = sprintf('%s: %d draws (%d distinct), %d with the constraint binding in the last smoothed period; corrected mean %.2g, point %.2g; linear against piecewise path %.2g; stock mean %.2g, explained by the bugs up to %.2g; stock error: %s', ...
        tag, nd, size(unique(cell2mat(cellfun(@(d) d.deep, R_c.draw(:), 'UniformOutput', false)), 'rows'), 1), nb, gap, iff(isempty(err), 'none', strrep(err, nl, ' ')));
    fprintf(chk, '%s\n', line); fprintf('RESULT %s\n', line);
end
%% lik_init = 4 on this machine
use_fixed_diffuse_smoother72('off');
use_replaced_dynare72(core, record);
for rw = 0:1
    if ~isempty(only) && isempty(regexp('r', only, 'once')), continue, end
    mname = sprintf('ofm_r%d', rw);
    write_mod(mname, rw, data{rw+1}, 'lik_init=4', src);
    [~, ~, ~, R, ~, err, callers] = run_case(mname);
    n = numel(strfind(fileread([mname '.log']), 'I am not able to solve the Riccati equation'));   % the log of dynare
    line = sprintf('lik_init = 4, %s: "I am not able to solve the Riccati equation ..." printed %s by the likelihood; %d posterior draws reach the forecast; the estimation %s', ...
        iff(rw, 'NKM with a unit root', 'NKM'), iff(n > 0, sprintf('%d times (not counting the MCMC, which ran in parallel workers)', n), 'never'), numel(R.draw), iff(isempty(err), 'ends without an error', ['stops: ' strrep(err, nl, ' ') ', called from ' callers]));
    fprintf(chk, '%s\n', line); fprintf('RESULT %s\n', line);
end
fclose(chk);
fprintf('make_fixtures_options: done\n');
end

function write_mod(mname, rw, data, opts, src)
fid = fopen([mname '.mod'], 'w');
fprintf(fid, '@#define RW = %d\n@#define DATA = "%s"\n@#define OPTIONS = "%s"\n@#define REPLIC = 50\n@#define SEED = 1\n%s', rw, data, opts, src);
fclose(fid);
end

function [oo, M, options, R, I, err, callers] = run_case(mname)
global M_ oo_ options_ %#ok<GVMIS>
fx('clear');
setappdata(0, 'OFM', struct('draw', {{}}, 'z', {{}}));
setappdata(0, 'RIS', struct('draw', {{}}));
err = ''; callers = '';
fprintf('\n#### %s\n', mname);
try
    dynare(mname, 'noclearall', 'nograph');
catch e
    err = sprintf('%s [%s]', e.message, e.stack(1).name);
    callers = strjoin({e.stack(2:min(end, 5)).name}, ', ');
    fprintf('#### error: %s\n', err);
end
global M_ oo_ options_ %#ok<GVMIS,TLEV,REDEF>
oo = oo_; M = M_; options = options_;
R = getappdata(0, 'OFM'); I = getappdata(0, 'RIS');
end

function out = direct(d, h, init, shocks)
o = d.options;
o.occbin.simul.maxit = 30; o.occbin.simul.check_ahead_periods = 30; o.occbin.simul.periods = h;
o.occbin.simul.init_regime = []; o.occbin.simul.init_binding_indicator = []; o.occbin.simul.waitbar = false;
o.occbin.simul.exo_pos = 1:d.M.exo_nbr; o.occbin.simul.SHOCKS = shocks; o.occbin.simul.endo_init = init;
[~, out] = occbin.solver(d.M, o, d.dr, d.oss, d.exo, d.exodet);
assert(out.error_flag(1) == 0);
end

function t = iff(c, a, b)
if c, t = a; else, t = b; end
end

function put(fid, quantity, j, names, X)
for i = 1:size(X, 1)
    for t = 1:size(X, 2), fprintf(fid, '%s,%d,%s,%d,%.17g\n', quantity, j, names{i}, t, X(i, t)); end
end
end

function write_stats(fid, oo, field, stats)
for st = stats
    S = oo.(field).(st{1});
    nm = fieldnames(S);
    for i = 1:numel(nm)
        v = S.(nm{i});
        for t = 1:numel(v), fprintf(fid, '%s,%s,%s,%d,%.17g\n', field, st{1}, nm{i}, t, v(t)); end
    end
end
end
