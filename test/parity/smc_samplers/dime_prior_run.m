function chains = dime_prior_run(seed, sizes)
% The draws that the dime.m on the path gives for a posterior known exactly: the prior, a Gamma distribution of shape 3 and scale 1 (support [0, Inf)), a Beta(2,4) ([0,1]) and a
% standard normal, with a constant likelihood. sizes: [nchain niter tune]. chains: (tune+1)*nchain x 3. Needs options_ of any model that dynare has run. Hand-written.
global options_ DIME_PRIOR
b = struct('pshape', [2; 1; 3], 'p1', [3; 1/3; 0], 'p2', [sqrt(3); sqrt(8/252); 1], 'p3', [0; 0; -Inf], 'p4', [Inf; 1; Inf], ...
           'p5', [2; 1/4; 0], 'p6', [3; 2; 0], 'p7', [1; 4; 1]);
b.name = {'gamma'; 'beta'; 'normal'};
o = options_;
o.prior_trunc = 0; o.verbosity = 0;
o.DynareRandomStreams.seed = seed;
o.parallel_info.use_pct.estimation.smc_initialization = false;
o.parallel_info.use_pct.estimation.dime = false;
c = o.posterior_sampler_options.dime;
c.nchain = sizes(1); c.niter = sizes(2); c.tune = sizes(3);
o.posterior_sampler_options.current_options = c;
DIME_PRIOR = dprior(b, 0);
M.dname = 'dime_prior'; if ~isfolder(M.dname), mkdir(M.dname); end
dime(@dime_prior_objective, zeros(3, 1), prior_bounds(b, 0), [], [], o, M, [], b, [], [], [], []);
s = load(fullfile(M.dname, 'dime', 'chains.mat'));
chains = reshape(s.chains(end-c.tune:end, :, :), [], 3);
end
