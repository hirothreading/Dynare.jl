function smoother_instrument(dynroot, workdir)
% Puts an instrumented copy of Dynare 7.2's +occbin package into workdir (which MATLAB then uses
% instead of the original) and checks that it is the one on the path. The copy of
% +occbin/DSGE_smoother.m differs from the original only by inserted statements that store
% intermediate results and branch flags in the global struct SMTRACE (the caller resets it to
% struct() before each call). Used by scan_smoother_branches.m and make_smoother_branch_fixtures.m.
% Each anchor must occur exactly once. Remove the copy with smoother_uninstrument.
target = fullfile(workdir, '+occbin');
% A fixture script that calls ../_common/use_stock_dynare72.m has the stock copy of the patched
% +occbin/solver.m in workdir/+occbin; the copy of the install's package below would replace it
% with the locally patched file, so the stock text is kept and put back.
stock_solver = '';
if isfile(fullfile(target, 'solver.m'))
    stock_solver = fileread(fullfile(target, 'solver.m'));
    if contains(stock_solver, 'LOCAL PATCH'), stock_solver = ''; end   % a copy of the patched install file: not kept
end
if exist(target, 'dir'), rmdir(target, 's'); end
copyfile(fullfile(dynroot, '+occbin'), target);
if ~isempty(stock_solver)
    fid = fopen(fullfile(target, 'solver.m'), 'w'); fwrite(fid, stock_solver); fclose(fid);
end
f = fullfile(target, 'DSGE_smoother.m');
s = fileread(f);
nl = newline;
% 0. entry
s = rep(s, ['smoother_field_list = {''SmoothedVariables'', ''UpdatedVariables'', ''SmoothedShocks''};' nl], ...
    ['global SMTRACE' nl 'SMTRACE.entered = true;' nl 'smoother_field_list = {''SmoothedVariables'', ''UpdatedVariables'', ''SmoothedShocks''};' nl]);
% 1. realtime pass (first DsgeSmoother call with occbin_options)
a = ['if error_indicator(1) || isempty(alphahat0)' nl];
s = rep(s, a, ['SMTRACE.realtime = struct(''alphahat'', alphahat, ''etahat'', etahat, ''alphahat0'', alphahat0, ''ahat'', ahat, ''epsilonhat'', epsilonhat, ''error_indicator'', error_indicator, ''regime_history'', {oo_.occbin.smoother.regime_history});' nl a]);
% 2. state after the first occbin.solver / check_regimes, before the conditional smoother
a = 'if ~is_realtime_smoother_converged && not(options_.lik_init==2';
s = rep(s, a, ['SMTRACE.pre = struct(''regime_out'', {regime_history}, ''is_changed'', is_changed, ''error_flag'', oo_.occbin.smoother.error_flag, ''sim_error_flag'', out.error_flag, ''is_realtime_smoother_converged'', is_realtime_smoother_converged, ''is_realtime_smoother_successful'', is_realtime_smoother_successful, ''is_last_simulation_converged'', is_last_simulation_converged);' nl a]);
% 3. conditional smoother branch entered
a = ['    disp_verbose(sprintf(''OccBin: try conditional smoother iteration.''),options_.verbosity)' nl];
s = rep(s, a, [a '    SMTRACE.conditional_ran = true;' nl]);
% 4. result of the conditional smoother call
a = ['    if c.error_indicator(1)' nl];
s = rep(s, a, ['    SMTRACE.conditional = struct(''alphahat'', c.alphahat, ''etahat'', c.etahat, ''alphahat0'', c.alphahat0, ''epsilonhat'', c.epsilonhat, ''error_indicator'', c.error_indicator, ''regime_history'', {c.regime_history});' nl a]);
% 5. after the conditional branch
a = ['% try consistent estimation of shocks and regime sequence' nl];
s = rep(s, a, ['SMTRACE.conditional_converged = is_conditional_smoother_converged;' nl 'SMTRACE.after_conditional = struct(''is_changed'', is_changed, ''error_flag'', oo_.occbin.smoother.error_flag);' nl a]);
% 6. loop: results of the DsgeSmoother call of iteration iter, and the regimes it used
a = ['    sto_etahat(iter)={etahat};' nl];
s = rep(s, a, [a '    SMTRACE.iter(iter).alphahat = alphahat; SMTRACE.iter(iter).etahat = etahat; SMTRACE.iter(iter).alphahat0 = alphahat0; SMTRACE.iter(iter).epsilonhat = epsilonhat;' nl ...
    '    SMTRACE.iter(iter).regime_in = occbin_options.opts_regime.regime_history;' nl]);
% 7. loop: regimes coming out of the iteration (after occbin.solver and check_regimes)
a = ['    is_changed = ~isequal(regime_history0(iter,:),regime_history);' nl];
s = rep(s, a, [a '    SMTRACE.iter(iter).regime_out = regime_history; SMTRACE.iter(iter).is_changed = is_changed;' nl]);
% 8. after the loop
a = ['regime_history0(max(iter+1,1),:) = regime_history;' nl];
s = rep(s, a, ['SMTRACE.loop_end = struct(''iter'', iter, ''is_changed'', is_changed, ''is_periodic'', is_periodic, ''is_last_simulation_converged'', is_last_simulation_converged, ''error_flag'', oo_.occbin.smoother.error_flag);' nl a]);
% 9. realtime fallback block
a = ['    % fallback solution' nl];
s = rep(s, a, [a '    SMTRACE.fallback_ran = true;' nl]);
% 10. final block (results stored)
a = ['if (~is_changed || is_periodic || (occbin_smoother_debug && iter>1)) && nargin==12 && oo_.occbin.smoother.error_flag == 0' nl];
s = rep(s, a, [a '    SMTRACE.final_block = true;' nl]);
fid = fopen(f, 'w');
fprintf(fid, '%s', s);
fclose(fid);
clear functions
rehash path
w = which('occbin.DSGE_smoother');
assert(contains(w, workdir) && ~startsWith(w, dynroot), 'instrumented copy not on the path: %s', w);
if ~isempty(stock_solver)
    w = which('occbin.solver');
    assert(contains(w, workdir) && ~startsWith(w, dynroot), 'the stock occbin.solver is not the one MATLAB calls: %s', w);
end
end

function s = rep(s, anchor, new)
k = strfind(s, anchor);
assert(numel(k) == 1, 'anchor found %d times: %s', numel(k), anchor);
s = [s(1:k-1) new s(k+numel(anchor):end)];
end
