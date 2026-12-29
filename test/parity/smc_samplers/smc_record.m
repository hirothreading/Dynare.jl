function x = smc_record(kind, varargin)
% The random numbers of the instrumented copies of hssmc.m, dsmh.m, dime.m and rand_multivariate_student.m (make_fixtures.m): MATLAB's own rand, randn and randi,
% called as the originals do, recorded in SMC_LOG while SMC_RECORDING is true. Hand-written.
%   smc_record('start')                  empties the record
%   smc_record('at', stage, l, j)        where the sampler is: stage, step, particle (or chain)
%   smc_record('step', l, j)             the same, at the same stage
%   smc_record('stage', i, x, lp, ll)   the particles, tempered kernel and log likelihood at the end of stage i
%   x = smc_record(kind, f, args...)     x = f(args{:}), with f 'rand', 'randn' or 'randi'; kind: a letter that says what the numbers are for
%   smc_record('stat', values)           values of the sampler at the end of a stage
%   s = smc_record('get')                kind (char codes), stage, l, j, n (how many numbers), values (one after the other), stats (one stage per row), stages
global SMC_LOG SMC_RECORDING
switch kind
  case 'start'
    SMC_LOG = struct('at', [0 0 0], 'events', zeros(5, 1000), 'nevents', 0, 'values', zeros(1, 10000), 'nvalues', 0, 'stats', [], 'stages', struct());
  case 'at'
    if isequal(SMC_RECORDING, true), SMC_LOG.at = [varargin{:}]; end
  case 'step'
    if isequal(SMC_RECORDING, true), SMC_LOG.at(2:3) = [varargin{:}]; end
  case 'stage'
    if isequal(SMC_RECORDING, true)
        i = varargin{1};
        SMC_LOG.stages.particles(:, :, i) = varargin{2}; SMC_LOG.stages.tlogpost(:, i) = varargin{3}; SMC_LOG.stages.loglik(:, i) = varargin{4};
    end
  case 'stat'
    if isequal(SMC_RECORDING, true), SMC_LOG.stats = [SMC_LOG.stats; varargin{1}(:)']; end
  case 'get'
    e = SMC_LOG.events(:, 1:SMC_LOG.nevents);
    x = struct('kind', e(1, :), 'stage', e(2, :), 'l', e(3, :), 'j', e(4, :), 'n', e(5, :), 'values', SMC_LOG.values(1:SMC_LOG.nvalues), 'stats', SMC_LOG.stats, 'stages', SMC_LOG.stages);
  otherwise
    x = feval(varargin{1}, varargin{2:end});
    if isequal(SMC_RECORDING, true)
        k = SMC_LOG.nevents + 1;
        if k > size(SMC_LOG.events, 2), SMC_LOG.events(:, 2*k) = 0; end
        SMC_LOG.events(:, k) = [double(kind); SMC_LOG.at(:); numel(x)];
        SMC_LOG.nevents = k;
        m = SMC_LOG.nvalues + numel(x);
        if m > numel(SMC_LOG.values), SMC_LOG.values(2*m) = 0; end
        SMC_LOG.values(SMC_LOG.nvalues+1:m) = x(:);
        SMC_LOG.nvalues = m;
    end
end
end
