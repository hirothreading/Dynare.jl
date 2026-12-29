function [fval, info, exit_flag, df, hess] = replayed_objective(x, varargin)
% The objective of the replays of csminwel1.m in make_replay_noise.m: the value and the gradient recorded at the k-th evaluation, whatever x, which is
% recorded.
global REPLAY
REPLAY.k = REPLAY.k + 1;
fval = NaN;
df = NaN(numel(x), 1);
if REPLAY.k <= numel(REPLAY.values)
    REPLAY.points(REPLAY.k, :) = x(:)';
    fval = REPLAY.values(REPLAY.k);
    df = REPLAY.gradients(REPLAY.k, :)';
end
info = [0 0 0 0];
exit_flag = 1;
hess = [];
end
