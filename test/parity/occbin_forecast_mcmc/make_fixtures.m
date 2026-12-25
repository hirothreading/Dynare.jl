function make_fixtures()
% Fixtures of the parity test of the forecasts per posterior draw with OccBin constraints
% (estimation with mh_replic > 0 and forecast; see README.md). Run through run_matlab.sh. Uses MATLAB
% Dynare 7.2 only; nothing is typed in.
%
% Each case of nkm_forecast_mcmc.mod runs twice with the same seed:
% - stock Dynare 7.2 (../_common/use_stock_dynare72.m): stock_<case>.csv has the posterior means of its
%   forecasts, or the text of the error that stops it;
% - corrected: the replacements `corrections` below in a copy of
%   estimation/prior_posterior_statistics_core.m in the temporary folder
%   (../_common/use_replaced_dynare72.m): <case>.csv.
% In both runs the copies also record (nothing else changes) the parameter draws, the standard normal
% draws of the point forecast and of the measurement errors, and the arguments of occbin.forecast.
% A function, not a script: dynare runs the driver in the base workspace, where the parameters of the
% model (h, ...) would replace the variables of a script. checks.txt: the forecasts against direct calls of occbin.solver at each draw.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
outdir = getenv('OUT_DIR');
nl = newline;
core = 'estimation/prior_posterior_statistics_core.m';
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
rg = 'if options_.occbin.smoother.inversion_filter, rh_=regime_history(gend); else, rh_=oo_.occbin.smoother.regime_history(gend); end; ';
st1 = '                stock_forcst_mean(:,:,irun(6)) = yf(maxlag+1:end,:)'';';
st2 = '                stock_forcst_point(:,:,irun(7)) = yf1(maxlag+1:end,:)'';';
me = 'ME_shocks(i_exo_var,:) = chol_H*randn(nxs,horizon);';
st3 = '                    stock_forcst_point_ME(:,:,irun(12)) = yf1(maxlag+1:end,IdObs)''+ME_shocks;';
record = {yyyy, [yyyy g 'R_.draw{end+1}=struct(''deep'',deep(:)'',''M'',M_,''options'',options_,''dr'',oo_.dr,''oss'',oo_.steady_state,''exo'',oo_.exo_steady_state,''exodet'',oo_.exo_det_steady_state,''ss'',SteadyState,''y0'',yyyy(oo_.dr.inv_order_var)); ' rg 'R_.draw{end}.regime=rh_;' s nl]; ...
          st1, [st1 ' ' g 'R_.draw{end}.mean=stock_forcst_mean(:,:,irun(6));' s]; ...
          st2, [st2 ' ' g 'R_.draw{end}.point=stock_forcst_point(:,:,irun(7));' s]; ...
          me, ['z_=randn(nxs,horizon); ' g 'R_.me{end+1}=z_;' s ' ME_shocks(i_exo_var,:) = chol_H*z_;']; ...
          st3, [st3 ' ' g 'R_.draw{end}.pointme=stock_forcst_point_ME(:,:,irun(12));' s]};
rnd = '        SHOCKS_add = randn(forecast_horizon*effective_exo_nbr,opts.replic);';
use_replaced_dynare72('+occbin/forecast.m', {rnd, [rnd ' ' g 'R_.z{end+1}=SHOCKS_add(:)'';' s]});
corrected_status = [stock_status '; CORRECTED: in a copy of ' core ', the horizon of occbin.forecast is options_.forecast (not 8), its initial state is in levels, the steady state is not added to its result (README.md, "Corrections")'];

%        case   nobs horizon IVF ME lik_init
cases = {'p8',  120,  8,     0,  0, 1; ...   % the constraint does not bind at the end of the sample
         'b8',   60,  8,     0,  0, 1; ...   % it binds
         'b12',  60, 12,     0,  0, 1; ...
         'i8',   60,  8,     1,  0, 1; ...
         'i5',   60,  5,     1,  0, 1; ...
         'm8',   60,  8,     0,  1, 1; ...
         'l8',   60,  8,     0,  0, 2};
src = fileread('nkm_forecast_mcmc.mod');
chk = fopen(fullfile(outdir, 'checks.txt'), 'w');
fx('header', chk, 'Corrected and stock forecasts against direct calls of occbin.solver (options maxit 30, check_ahead_periods 30, periods = horizon) at each draw: largest absolute gaps.', 'make_fixtures.m', stock_status);
fprintf(chk, '# corrected mean / point: from the last smoothed state (deviation), in levels. stock mean: against the same path (gap), and against ss + the path from (deviation - steady state), i.e. the bugs explain it.\n');
for q = 1:size(cases, 1)
    [tag, nobs, h, ivf, hasme, lik_init] = cases{q, :};
    mname = ['ofm_' tag];
    fid = fopen([mname '.mod'], 'w');
    fprintf(fid, '@#define NOBS = %d\n@#define HORIZON = %d\n@#define IVF = %d\n@#define ME = %d\n@#define LIKINIT = %d\n@#define REPLIC = 50\n@#define SEED = 1\n%s', nobs, h, ivf, hasme, lik_init, src);
    fclose(fid);
    what = sprintf('case %s: nobs = %d, forecast = %d, inversion filter %d, measurement errors %d, lik_init = %d; nkm_forecast_mcmc.mod, seed 20261225, mh_replic = 50, sub_draws = 10.', tag, nobs, h, ivf, hasme, lik_init);
    %% stock
    use_replaced_dynare72(core, record);
    [oo_s, M, ~, R_s, err] = run_case(mname);
    fid = fopen(fullfile(outdir, ['stock_' tag '.csv']), 'w');
    fx('header', fid, ['STOCK Dynare 7.2, forecasts per posterior draw with OccBin, ' what], 'make_fixtures.m', stock_status);
    fprintf(fid, 'quantity,stat,name,period,value\n');
    if isempty(err)
        write_stats(fid, oo_s, 'MeanForecast', {'Mean'});
        write_stats(fid, oo_s, 'PointForecast', {'Mean'});
    else
        fprintf(fid, 'error,"%s",,0,NaN\n', strrep(strrep(err, nl, ' '), '"', ''''));
    end
    fclose(fid);
    %% corrected: the recording statements go on the corrected text
    use_replaced_dynare72(core, [corrections; record]);
    [oo_c, M, ~, R_c, errc] = run_case(mname);
    if ~isempty(errc), error('case %s, corrected: %s', tag, errc); end
    % the same parameter and shock draws as the stock run (as far as that one went)
    for j = 1:numel(R_s.draw), assert(isequal(R_s.draw{j}.deep, R_c.draw{j}.deep)); end
    if isempty(err), assert(isequal(R_s.z, R_c.z)); end
    nd = numel(R_c.draw);
    fid = fopen(fullfile(outdir, [tag '.csv']), 'w');
    fx('header', fid, ['Forecasts per posterior draw with OccBin, ' what ' Statistics over the draws; draws: param (by name), z (shock x period, column-major), me (observed variable x period, column-major), binding and duration of the last smoothed period''s regime, mean, point, pointme (levels).'], 'make_fixtures.m', corrected_status);
    fprintf(fid, 'quantity,stat,name,period,value\n');
    stats = {'Mean', 'Median', 'Var', 'HPDinf', 'HPDsup', 'deciles'};
    write_stats(fid, oo_c, 'MeanForecast', stats);
    write_stats(fid, oo_c, 'PointForecast', stats);
    if hasme, write_stats(fid, oo_c, 'PointForecastME', stats); end
    global bayestopt_ options_ %#ok<TLEV>
    obs = options_.varobs;
    gap = zeros(1, 5);
    for j = 1:nd
        d = R_c.draw{j};
        put(fid, 'param', j, bayestopt_.name, d.deep(:));
        put(fid, 'z', j, {''}, R_c.z{j});
        if hasme, put(fid, 'me', j, {''}, R_c.me{j}(:)'); end
        fprintf(fid, 'binding,%d,,0,%d\nduration,%d,,0,%d\n', j, d.regime.regime(1), j, d.regime.regimestart(end) - 1);
        put(fid, 'mean', j, M.endo_names, d.mean);
        put(fid, 'point', j, M.endo_names, d.point);
        if hasme, put(fid, 'pointme', j, obs, d.pointme); end
        % direct simulations
        [~, A] = direct(d, h, d.y0, zeros(h, M.exo_nbr));
        [U, S] = svd(d.M.Sigma_e);
        [~, P] = direct(d, h, d.y0, transpose(U*sqrt(S)*reshape(R_c.z{j}, M.exo_nbr, h)));
        gap(1) = max(gap(1), max(max(abs(d.mean' - A.piecewise))));
        gap(2) = max(gap(2), max(max(abs(d.point' - P.piecewise))));
        gap(3) = max(gap(3), max(max(abs(A.linear - A.piecewise))));
        if isempty(err)
            [~, B] = direct(d, h, d.y0 - d.oss, zeros(h, M.exo_nbr));
            gap(4) = max(gap(4), max(max(abs(R_s.draw{j}.mean' - A.piecewise))));
            gap(5) = max(gap(5), max(max(abs(R_s.draw{j}.mean' - d.ss' - B.piecewise))));
        end
    end
    fclose(fid);
    if ~isempty(err), gap(4:5) = NaN; end
    nb = sum(cellfun(@(d) d.regime.regime(1) == 1, R_c.draw));
    fprintf(chk, '%s: %d draws (%d distinct), %d with the constraint binding in the last smoothed period; corrected mean %.2g, point %.2g; linear against piecewise path %.2g; stock mean %.2g, explained by the bugs up to %.2g; stock error: %s\n', ...
        tag, nd, size(unique(cell2mat(cellfun(@(d) d.deep, R_c.draw(:), 'UniformOutput', false)), 'rows'), 1), nb, gap, iff_none(strrep(err, nl, ' ')));
end
%% a forecast simulation that fails (options_.occbin.forecast.maxit = 2 at the binding case), stock
use_replaced_dynare72(core, record);
fid = fopen('ofm_fail.mod', 'w');
fprintf(fid, '%s', strrep(fileread('ofm_b8.mod'), 'set_dynare_seed(20261225);', ['set_dynare_seed(20261225);' nl 'options_.occbin.forecast.maxit = 2;'])); fclose(fid);
[~, ~, ~, ~, err] = run_case('ofm_fail');
fprintf(chk, 'failing simulation without shocks (b8 with options_.occbin.forecast.maxit = 2), stock: %s\n', strrep(err, nl, ' '));
% the same for the simulation with shocks only: the option set just before it
r1 = '                    options_.occbin.forecast.replic=1;';
use_replaced_dynare72(core, [record; {r1, [r1 ' options_.occbin.forecast.maxit=2;']}]);
fid = fopen('ofm_failpoint.mod', 'w');
fprintf(fid, '%s', fileread('ofm_b8.mod')); fclose(fid);
[~, ~, ~, ~, err] = run_case('ofm_failpoint');
fprintf(chk, 'failing simulation with shocks (b8, maxit = 2 set just before the second call of occbin.forecast), stock: %s\n', strrep(err, nl, ' '));
fclose(chk);
fprintf('make_fixtures: done\n');
end

function [oo, M, options, R, err] = run_case(mname)
global M_ oo_ options_ %#ok<GVMIS>
fx('clear');
setappdata(0, 'OFM', struct('draw', {{}}, 'z', {{}}, 'me', {{}}));
err = '';
fprintf('\n#### %s\n', mname);
try
    dynare(mname, 'noclearall', 'nograph');
catch e
    f = e.stack(1);
    err = e.message;
    for k = 1:numel(e.stack)   % where in the estimation it stops
        if any(strcmp(e.stack(k).name, {'prior_posterior_statistics_core'})), f = e.stack(k); break, end
    end
    err = sprintf('%s [%s]', err, f.name);
    fprintf('#### error: %s\n', err);
end
global M_ oo_ options_ %#ok<GVMIS,TLEV,REDEF>
oo = oo_; M = M_; options = options_;
R = getappdata(0, 'OFM');
end

function [e, out] = direct(d, h, init, shocks)
o = d.options;
o.occbin.simul.maxit = 30; o.occbin.simul.check_ahead_periods = 30; o.occbin.simul.periods = h;
o.occbin.simul.init_regime = []; o.occbin.simul.init_binding_indicator = []; o.occbin.simul.waitbar = false;
o.occbin.simul.exo_pos = 1:d.M.exo_nbr; o.occbin.simul.SHOCKS = shocks; o.occbin.simul.endo_init = init;
[~, out] = occbin.solver(d.M, o, d.dr, d.oss, d.exo, d.exodet);
e = out.error_flag(1);
assert(e == 0);
end

function t = iff_none(t)
if isempty(t), t = 'none'; end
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
        if strcmp(st{1}, 'deciles')
            assert(size(v, 1) == 9);
            for k = 1:9, for t = 1:size(v, 2), fprintf(fid, '%s,decile%d,%s,%d,%.17g\n', field, k, nm{i}, t, v(k, t)); end, end
        else
            for t = 1:numel(v), fprintf(fid, '%s,%s,%s,%d,%.17g\n', field, st{1}, nm{i}, t, v(t)); end
        end
    end
end
end
