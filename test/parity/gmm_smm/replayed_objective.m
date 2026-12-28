function [fval, info, exit_flag, hess, df] = replayed_objective(x, varargin)
% The objective of the replays of csminwel1.m in make_replay_noise.m: the value recorded at the k-th evaluation, whatever x, which is recorded.
global REPLAY
REPLAY.k = REPLAY.k + 1;
fval = NaN;
if REPLAY.k <= numel(REPLAY.values)
    REPLAY.points(REPLAY.k, :) = x(:)';
    fval = REPLAY.values(REPLAY.k);
end
info = [0 0 0 0];
exit_flag = 1;
hess = [];
df = [];
end
