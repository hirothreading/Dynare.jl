function fval = annealing_recorder(f, x, varargin)
% Calls the objective f as simulated_annealing.m does and stores the evaluation in the global variable SA_TRACE: info(1), info(4), the
% value, the point. SA_INFO: whether the objective has the second output info.
global SA_TRACE SA_INFO SA_COUNT
info = zeros(4, 1);
if SA_INFO
    [fval, info] = f(x, varargin{:});
else
    fval = f(x, varargin{:});
end
info4 = 0;
if numel(info) >= 4, info4 = info(4); end
if SA_COUNT == size(SA_TRACE{end}, 1), SA_TRACE{end} = [SA_TRACE{end}; NaN(5000, 3 + numel(x))]; end
SA_COUNT = SA_COUNT + 1;
SA_TRACE{end}(SA_COUNT, :) = [info(1) info4 fval x(:)'];
end
