function x = randn(varargin)
% MATLAB's randn; while PF.active, rounded to six decimals (MATLAB goes on with the rounded numbers) and recorded in PF.draws, in order.
global PF
x = builtin('randn', varargin{:});
if isempty(PF) || ~PF.active, return, end
x = round(1e6*x)/1e6;
PF.draws = [PF.draws; x(:)];
end
