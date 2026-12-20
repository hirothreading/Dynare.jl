function z = cf_randn(varargin)
% randn that records its draws (global CFDRAWS, one cell per call): used by the patched copy of +conditional_forecasts/run.m
% that make_fixtures.m puts in the temporary folder. It consumes the random stream exactly as randn does.
global CFDRAWS
z = randn(varargin{:});
CFDRAWS{end+1} = z;
end
