function varargout = dsge_likelihood(xparam1, varargin)
% Stands for dsge_likelihood.m (renamed dsge_likelihood_stock.m by the scripts of this folder): the same outputs, and during a mode search
% (dynare_minimize_objective_recorder.m) each evaluation is recorded.
global EO_NOW EO_TRACE EO_DLIK
[varargout{1:max(nargout, 4)}] = dsge_likelihood_stock(xparam1, varargin{:});
if ~isempty(EO_NOW) && EO_NOW > 0
    info = varargout{2};
    info4 = 0; if numel(info) >= 4, info4 = info(4); end
    EO_TRACE{EO_NOW}(end+1, :) = [info(1) info4 varargout{1} xparam1(:)'];
    EO_DLIK{EO_NOW}{end+1} = varargout{4}(:)';
end
