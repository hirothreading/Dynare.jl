function varargout = non_linear_dsge_likelihood(varargin)
% Stands for non_linear_dsge_likelihood.m (whose code runs under the name nonlinear_stock): the same outputs. Keeps the arguments of the first call and, with PF.record
% (make_commands.m), records each evaluation, the filter running with recorded random numbers (filter_recorder.m, recorder/), which must be
% the same in every evaluation.
global PF
if isempty(PF.arguments), PF.arguments = varargin; end
varargout = cell(1, max(nargout, 2));
if ~PF.record
    [varargout{:}] = nonlinear_stock(varargin{:});
    return
end
A = varargin;
PF.algorithm = A{4}.particle.algorithm;
A{4}.particle.algorithm = 'filter_recorder';
PF.draws = zeros(0, 1); PF.simulated = 0;
PF.active = true;
[varargout{:}] = nonlinear_stock(A{:});
PF.active = false;
info = varargout{2};
info4 = 0; if numel(info) >= 4, info4 = info(4); end
PF.trace{end+1} = [info(1) info4 varargout{1} A{1}(:)'];
if ~isempty(PF.draws)
    if isempty(PF.all_draws), PF.all_draws = PF.draws; end
    assert(isequal(PF.all_draws, PF.draws), 'the random numbers of the filter are not those of the first evaluation');
end
end
