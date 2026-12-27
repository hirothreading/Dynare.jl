function cmaes_log(what, varargin)
% Called by the copy of cmaes.m that make_fixtures.m writes: stores values, changes nothing.
    global CMAES_LOG
    switch what
      case 'draw'            % B*z, the draw in the coordinates of the parameters, and z
        CMAES_LOG.y(:, end+1) = varargin{1};
        CMAES_LOG.z(:, end+1) = varargin{2};
      case 'generation'
        CMAES_LOG.g(end+1, :) = varargin{1};
    end
end
