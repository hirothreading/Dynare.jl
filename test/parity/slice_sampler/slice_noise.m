function slice_noise(objective_function, theta, varargin)
% Called by the copy of slice_sampler.m that make_noise.m writes: the log posterior at the start of each chain and how far it moves under the
% perturbation of the measured-noise criterion. Hand-written.
global SL_START
theta = theta(:);
M_ = varargin{4};
stream = RandStream('mt19937ar', 'Seed', 20261222);
S = 2*(rand(stream, numel(M_.params), 4) > 0.5) - 1;
s = 2*(rand(stream, numel(theta), 4) > 0.5) - 1;
base = -objective_function(theta, varargin{:});
move = 0;
for q = 1:4
    p = M_.params;
    varargin{4}.params = p.*(1 + 1e-13*S(:, q)) + (p == 0).*(1e-13*S(:, q));
    x = theta.*(1 + 1e-13*s(:, q)) + (theta == 0).*(1e-13*s(:, q));
    move = max(move, abs(-objective_function(x, varargin{:}) - base));
    varargin{4} = M_;
end
SL_START(end+1, :) = [base move];
end
