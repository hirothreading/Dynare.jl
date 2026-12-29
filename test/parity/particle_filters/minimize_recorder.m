function varargout = dynare_minimize_objective(objective_function, start_par_value, minimizer_algorithm, varargin)
% Stands for dynare_minimize_objective.m (whose code runs under the name dynare_minimize_objective_stock): the same outputs, and the search is recorded in PF.search,
% with the positions of its evaluations in PF.trace.
global PF
first = numel(PF.trace) + 1;
[varargout{1:max(nargout, 7)}] = dynare_minimize_objective_stock(objective_function, start_par_value, minimizer_algorithm, varargin{:});
i = varargout{7};
PF.search = struct('algorithm', minimizer_algorithm, 'x0', start_par_value, 'x', varargout{1}, 'fval', varargout{2}, ...
                   'counts', [i.iterations i.funcCount i.exitflag], 'first', first, 'last', numel(PF.trace));
end
