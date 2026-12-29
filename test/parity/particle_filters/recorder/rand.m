function x = rand(varargin)
% MATLAB's rand; while PF.active, rounded to six decimals, strictly between 0 and 1 (MATLAB goes on with the rounded numbers), and recorded in PF.draws,
% in order.
global PF
x = builtin('rand', varargin{:});
if isempty(PF) || ~PF.active, return, end
x = min(max(round(1e6*x), 1), 999999)/1e6;
PF.draws = [PF.draws; x(:)];
end
