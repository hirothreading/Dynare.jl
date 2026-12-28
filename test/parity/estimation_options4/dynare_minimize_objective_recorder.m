function varargout = dynare_minimize_objective(objective_function, start_par_value, minimizer_algorithm, varargin)
% Stands for dynare_minimize_objective.m (renamed dynare_minimize_objective_stock.m by the scripts of this folder): the same outputs, and the search is recorded.
global EO_SEARCHES EO_NOW EO_TRACE EO_DLIK
k = numel(EO_SEARCHES) + 1;
EO_TRACE{k} = []; EO_DLIK{k} = {}; EO_NOW = k;
[varargout{1:max(nargout, 7)}] = dynare_minimize_objective_stock(objective_function, start_par_value, minimizer_algorithm, varargin{:});
EO_NOW = 0;
i = varargout{7};
EO_SEARCHES{k} = struct('algorithm', minimizer_algorithm, 'x0', start_par_value, 'x', varargout{1}, 'fval', varargout{2}, ...
                        'counts', [i.iterations i.funcCount i.exitflag]);
