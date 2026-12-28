function x = slice_random_number(kind, varargin)
% The random numbers of the instrumented copies of slice_sampler.m and rotated_slice_sampler.m (make_fixtures.m): the same draws, in the same order as the
% originals, recorded in SL_UNIFORMS and SL_PRIOR while SL_RECORD is true. Hand-written.
global SL_RECORD SL_UNIFORMS SL_PRIOR SL_EVENTS
switch kind
  case 'rand'
    x = rand(1,1);
    if isequal(SL_RECORD, true), SL_UNIFORMS(end+1) = x; end
  case 'prior'
    x = varargin{1}.draw();
    if isequal(SL_RECORD, true), SL_PRIOR(end+1, :) = x(:)'; SL_EVENTS(end+1, :) = numel(SL_UNIFORMS); end
  case 'randperm'
    n = varargin{1};
    state = rng;
    u = rand(1, n-1);
    rng(state);
    x = randperm(n, n);
    if isequal(SL_RECORD, true), SL_UNIFORMS = [SL_UNIFORMS u]; end
end
end
