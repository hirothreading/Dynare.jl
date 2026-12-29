function [fval, grad] = gradient_recorder(f, x, varargin)
% Calls Dynare's analytic_gradient_wrapper.m on the objective f, as the case 101 of dynare_minimize_objective.m does, and stores the evaluation in the global
% variable SOLVOPT_TRACE: 1 where solvopt.m asks for the value alone or 2 where it asks for the gradient too, info(1), info(4), the value, the point and
% (2) the gradient. The wrapper gives the same outputs for both.
global SOLVOPT_TRACE
info = zeros(4, 1);
[fval, grad] = analytic_gradient_wrapper(x, @objective, varargin{:});
info4 = 0;
if numel(info) >= 4, info4 = info(4); end
row = [nargout info(1) info4 fval x(:)'];
if nargout > 1, row = [row grad(:)']; end
SOLVOPT_TRACE{end}{end+1} = row;

    function [v, i, e, d, h] = objective(varargin)
        [v, i, e, d, h] = f(varargin{:});
        info = i;
    end
end
