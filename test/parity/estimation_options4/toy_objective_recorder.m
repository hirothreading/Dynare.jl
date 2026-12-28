function varargout = toy_objective_recorder(x)
% ../newrat/toy_objective.m with each evaluation recorded
global TOY_TRACE
[varargout{1:5}] = toy_objective(x);
TOY_TRACE(end+1, :) = [varargout{2}(1) 0 varargout{1} x(:)'];
