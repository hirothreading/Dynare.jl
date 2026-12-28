function fval = solvopt_recorder(f, x, varargin)
% Calls the objective f as solvopt.m does and stores the evaluation in the global variable SOLVOPT_TRACE: info(1), info(4), the value, the
% point. SOLVOPT_INFO: whether the objective has the second output info.
global SOLVOPT_TRACE SOLVOPT_INFO
info = zeros(4, 1);
if SOLVOPT_INFO
    [fval, info] = f(x, varargin{:});
else
    fval = f(x, varargin{:});
end
info4 = 0;
if numel(info) >= 4, info4 = info(4); end
SOLVOPT_TRACE{end}(end+1, :) = [info(1) info4 fval x(:)'];
end
