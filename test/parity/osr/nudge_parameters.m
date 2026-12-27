function p = nudge_parameters(p, names)
% Called by the copy of osr.run that make_noise.m writes. With two arguments (the start of the command): the parameters with the
% perturbation of the measured-noise criterion for run OSR_NUDGE (0: none). With one (the end): keeps the values, to know at the
% next osr command of the file which parameters have been given another value.
    global OSR_NUDGE OSR_NUDGE_LAST OSR_NUDGE_LOG OSR_RUNS
    if nargin == 1, OSR_NUDGE_LAST = p; return, end
    if isempty(OSR_RUNS), OSR_NUDGE_LAST = NaN(size(p)); end   % the first command of a case
    S = 2*(rand(RandStream('mt19937ar', 'Seed', 20261222), numel(p), 4) > 0.5) - 1;
    if OSR_NUDGE == 0
        if isempty(OSR_RUNS)
            OSR_NUDGE_LOG{end+1} = sprintf('%s: signs, one group per run: %s', strjoin(names(:)', ' '), strjoin(cellstr(num2str(S', '%d ')), ' | '));
        end
        return
    end
    new = p ~= OSR_NUDGE_LAST;   % (true for a NaN of OSR_NUDGE_LAST)
    s = S(:, OSR_NUDGE);
    q = p.*(1 + 1e-13*s) + (p == 0).*(1e-13*s);
    p(new) = q(new);
end
