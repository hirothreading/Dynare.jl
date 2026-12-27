function z = cmaes_replay(z, B)
% Called by the copy of cmaes.m of make_noise.m's perturbed runs: the z that gives the recorded B*z of this draw with the eigenvectors
% B; the given z after the last recorded draw (a longer search).
    global CMAES_LOG CMAES_DRAWS
    d = CMAES_DRAWS.(CMAES_LOG.name);
    j = size(CMAES_LOG.y, 2) + 1;
    if j <= numel(d), z = B'*d{j}; end
end
