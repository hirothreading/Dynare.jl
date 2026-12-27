function [fval, info, exit_flag, arg1, arg2] = replayed_objective(x)
% The objective of the replays of make_noise.m: the recorded value of the next evaluation, whatever x is.
    global REPLAY
    REPLAY.k = REPLAY.k + 1;
    info = [0; 0; 0; 0]; exit_flag = 1; arg1 = []; arg2 = [];
    if REPLAY.k > size(REPLAY.trace, 1), fval = NaN; return, end
    REPLAY.points(REPLAY.k, :) = x(:)';
    fval = REPLAY.trace(REPLAY.k, 3);
end
