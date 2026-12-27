function z = cmaes_recorder(what, varargin)
% Called by the copy of cmaes.m that cmaes_copy.m writes. Stores values in the global variable CMAES_RUNS, a cell with a structure for each
% search of the .mod file; changes nothing, except for 'replay' (make_noise.m only), which returns the z that gives the recorded B*z of this
% draw with the eigenvectors B, or the given z after the last recorded draw (a longer search).
    global CMAES_RUNS CMAES_DRAWS CMAES_CASE
    switch what
      case 'start'
        CMAES_RUNS{end+1} = struct('start', varargin{1}, 'y', [], 'g', []);
      case 'draw'            % B*z, the draw in the coordinates of the parameters
        CMAES_RUNS{end}.y(:, end+1) = varargin{1};
      case 'generation'
        CMAES_RUNS{end}.g(end+1, :) = varargin{1};
      case 'replay'
        [z, B] = deal(varargin{:});
        key = sprintf('%s,%d', CMAES_CASE, numel(CMAES_RUNS));
        if isKey(CMAES_DRAWS, key)
            d = CMAES_DRAWS(key);
            j = size(CMAES_RUNS{end}.y, 2) + 1;
            if j <= numel(d), z = B'*d{j}; end
        end
    end
end
