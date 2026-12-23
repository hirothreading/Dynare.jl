% Writes fixtures_<MODEL>.csv for the OccBin solver parity test (see README.md). Run it through
% run_matlab.sh <MODEL>. Uses MATLAB Dynare 7.2 routines only; no values are typed in here.
%
% Columns: quantity,period,row,col,name,value. Quantities, in the order a mismatch would
% localise itself:
%   ys                  steady state (row = variable, declaration order, auxiliaries included)
%   decrule_T/_R        first-order decision rule, full matrices (occbin.get_pq)
%   linear              linear simulation, levels (period, row = variable)
%   T/R/C               per shock period: the transition matrix, shock impact and constant of
%                       the piecewise solution (third output of occbin.solver)
%   piecewise           OccBin simulation, levels
%   regime_<c>,         per shock period and constraint c: the regime sequence and the periods
%   regimestart_<c>     in which each regime starts (col = position in the sequence)
%   exo_pos             shocks that are in the shock sequence (col = position)
%   error_flag

% Runs stock Dynare 7.2 (../_common/use_stock_dynare72.m: the .orig-72 copies of the locally patched files of the install,
% PORTING_STATUS.md, "Local patches in the Dynare 7.2 installs"); the status text goes into the header of each fixture.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
model = getenv('MODEL');
outfile = getenv('FIXTURE_OUT');
assert(~isempty(model) && ~isempty(outfile), 'MODEL and FIXTURE_OUT must be set');

dynare(model, 'noclearall', 'nograph')
simul = oo_.occbin.simul;
[~, out, ss] = occbin.solver(M_, options_, oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);
assert(isequal(out.piecewise, simul.piecewise) && isequal(out.linear, simul.linear), 'second solver call differs');
[p, q] = occbin.get_pq(oo_.dr);

fid = fopen(outfile, 'w');
fprintf(fid, '# OccBin solver parity fixtures for %s. Written by make_fixtures.m; do not edit.\n', model);
fprintf(fid, '# Dynare %s, MATLAB %s, %s, %s\n', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
fprintf(fid, '# Dynare files: %s\n', stock_status);
fprintf(fid, 'quantity,period,row,col,name,value\n');
w = @(q, t, r, c, n, v) fprintf(fid, '%s,%s,%s,%s,%s,%.17g\n', q, t, r, c, n, v);
s = @(k) sprintf('%d', k);
names = M_.endo_names;
for i = 1:M_.endo_nbr
    w('ys', '', s(i), '', names{i}, oo_.dr.ys(i));
end
for i = 1:size(p, 1)
    for j = 1:size(p, 2)
        w('decrule_T', '', s(i), s(j), '', p(i, j));
    end
    for j = 1:size(q, 2)
        w('decrule_R', '', s(i), s(j), '', q(i, j));
    end
end
for path = {'linear', 'piecewise'}
    Y = simul.(path{1});
    for t = 1:size(Y, 1)
        for i = 1:size(Y, 2)
            w(path{1}, s(t), s(i), '', names{i}, Y(t, i));
        end
    end
end
for t = 1:size(ss.T, 3)
    for i = 1:size(ss.T, 1)
        for j = 1:size(ss.T, 2)
            w('T', s(t), s(i), s(j), '', ss.T(i, j, t));
        end
        for j = 1:size(ss.R, 2)
            w('R', s(t), s(i), s(j), '', ss.R(i, j, t));
        end
        w('C', s(t), s(i), '', '', ss.C(i, t));
    end
end
rh = simul.regime_history;
for t = 1:numel(rh)
    for c = 1:M_.occbin.constraint_nbr
        if M_.occbin.constraint_nbr == 1
            regime = rh(t).regime; regimestart = rh(t).regimestart;
        else
            regime = rh(t).(sprintf('regime%d', c)); regimestart = rh(t).(sprintf('regimestart%d', c));
        end
        for k = 1:numel(regime)
            w(sprintf('regime_%d', c), s(t), '', s(k), '', regime(k));
            w(sprintf('regimestart_%d', c), s(t), '', s(k), '', regimestart(k));
        end
    end
end
for k = 1:numel(simul.exo_pos)
    w('exo_pos', '', '', s(k), M_.exo_names{simul.exo_pos(k)}, simul.exo_pos(k));
end
w('error_flag', '', '', '', '', simul.error_flag);
fclose(fid);
fprintf('wrote %s\n', outfile);

%% nkm_solver only: the solver with an initial regime guess and maxit = 1, as check_regimes.m and
%% the OccBin filters call it, so that the guess (not the iteration) decides the regime.
%% Written to fixtures_nkm_solver_guess.csv in the same format.
if strcmp(model, 'nkm_solver')
    opts = options_;
    opts.occbin.simul.maxit = 1;
    guess.regime = [0 1 0];
    guess.regimestart = [1 2 5];
    opts.occbin.simul.init_regime = guess;
    [~, simul, ss] = occbin.solver(M_, opts, oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);
    outfile = strrep(outfile, 'fixtures_nkm_solver.csv', 'fixtures_nkm_solver_guess.csv');
    fid = fopen(outfile, 'w');
    fprintf(fid, '# OccBin solver parity fixtures for nkm_solver with init_regime = regime [0 1 0], regimestart [1 2 5] in the first period and maxit = 1. Written by make_fixtures.m; do not edit.\n');
    fprintf(fid, '# Dynare %s, MATLAB %s, %s, %s\n', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
    fprintf(fid, '# Dynare files: %s\n', stock_status);
    fprintf(fid, 'quantity,period,row,col,name,value\n');
    w = @(q, t, r, c, n, v) fprintf(fid, '%s,%s,%s,%s,%s,%.17g\n', q, t, r, c, n, v);
    Y = simul.piecewise;
    for t = 1:size(Y, 1)
        for i = 1:size(Y, 2)
            w('piecewise', s(t), s(i), '', names{i}, Y(t, i));
        end
    end
    for t = 1:size(ss.T, 3)
        for i = 1:size(ss.T, 1)
            for j = 1:size(ss.T, 2)
                w('T', s(t), s(i), s(j), '', ss.T(i, j, t));
            end
            w('C', s(t), s(i), '', '', ss.C(i, t));
        end
    end
    rh = simul.regime_history;
    for t = 1:numel(rh)
        for k = 1:numel(rh(t).regime)
            w('regime_1', s(t), '', s(k), '', rh(t).regime(k));
            w('regimestart_1', s(t), '', s(k), '', rh(t).regimestart(k));
        end
    end
    w('error_flag', '', '', '', '', simul.error_flag);
    fclose(fid);
    fprintf('wrote %s\n', outfile);
end
