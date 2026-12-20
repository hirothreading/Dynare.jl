function ss_instrument(dynroot, workdir)
% Puts an instrumented copy of Dynare 7.2's stochastic_solver/irf.m into workdir (the current folder of
% MATLAB, which comes first on the path, so MATLAB uses it instead of the original) and checks that it
% is the one that is found. The copy differs from the original only by inserted statements that store
% what the routine does in the global struct IRFTRACE (make_fixtures.m resets it before each case):
%   IRFTRACE.calls{ic} (one per call = one per shock) with
%     e1, long, drop, replic, iorder    the arguments
%     draws{j}                          the shocks ex1 of replication j ((long+drop) x exo_nbr, after the
%                                       Cholesky factor), if IRFTRACE.record_draws
%     s1, s2                            sum over the replications of the differences y2-y1 and of their squares
%     y                                 the result
% Each anchor must occur exactly once in the original. Nothing else is changed.
f = fullfile(workdir, 'irf.m');
s = fileread(fullfile(dynroot, 'stochastic_solver', 'irf.m'));
nl = newline;
% 1. entry: the arguments (inserted after the initialisation of y)
a = ['y       = 0;' nl];
s = rep(s, a, [a 'global IRFTRACE' nl 'ic = numel(IRFTRACE.calls)+1;' nl ...
    'IRFTRACE.calls{ic} = struct(''e1'', e1(:)'', ''long'', long, ''drop'', drop, ''replic'', replic, ''iorder'', iorder, ''draws'', {{}}, ''s1'', [], ''s2'', [], ''y'', []);' nl]);
% 2. the draws of replication j
a = ['        ex1(:,i_exo_var) = randn(long+drop,nxs)*chol_S;' nl];
s = rep(s, a, [a '        if IRFTRACE.record_draws, IRFTRACE.calls{ic}.draws{j} = ex1; end' nl]);
% 3. the difference of replication j
a = ['        y = y+(y2(:,M_.maximum_lag+drop+1:end)-y1(:,M_.maximum_lag+drop+1:end));' nl];
s = rep(s, a, [a '        d_ = y2(:,M_.maximum_lag+drop+1:end)-y1(:,M_.maximum_lag+drop+1:end);' nl ...
    '        if j == 1, IRFTRACE.calls{ic}.s1 = d_; IRFTRACE.calls{ic}.s2 = d_.^2; else, IRFTRACE.calls{ic}.s1 = IRFTRACE.calls{ic}.s1 + d_; IRFTRACE.calls{ic}.s2 = IRFTRACE.calls{ic}.s2 + d_.^2; end' nl]);
% 4. exit: the result (appended after the if/else)
a = ['    y=y/replic;' nl 'end' nl];
s = rep(s, a, [a 'IRFTRACE.calls{ic}.y = y;' nl]);
fid = fopen(f, 'w');
fprintf(fid, '%s', s);
fclose(fid);
clear functions
rehash path
w = which('irf');
assert(contains(w, workdir) && ~startsWith(w, dynroot), 'instrumented irf.m not on the path: %s', w);
end

function s = rep(s, anchor, new)
k = strfind(s, anchor);
assert(numel(k) == 1, 'anchor found %d times: %s', numel(k), anchor);
s = [s(1:k-1) new s(k+numel(anchor):end)];
end
