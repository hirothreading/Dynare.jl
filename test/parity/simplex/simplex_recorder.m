function varargout = simplex_recorder(f, x, varargin)
% Calls the objective f as simplex_optimization_routine.m does (three outputs) and stores the evaluation in the global variable
% SIMPLEX_TRACE: info(1), info(4), the exit flag, the value, the point. SIMPLEX_LIMIT: an error after so many evaluations.
global SIMPLEX_TRACE SIMPLEX_LIMIT
[fval, info, exit_flag] = f(x, varargin{:});
info4 = 0;
if numel(info) >= 4, info4 = info(4); end
SIMPLEX_TRACE{end}(end+1, :) = [info(1) info4 double(exit_flag) fval x(:)'];
if ~isempty(SIMPLEX_LIMIT) && size(SIMPLEX_TRACE{end}, 1) >= SIMPLEX_LIMIT, error('simplex_recorder: limit'); end
varargout = {fval, info, exit_flag};
end
