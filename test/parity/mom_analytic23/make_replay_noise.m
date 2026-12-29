% How far MATLAB's own replays of csminwel move (noise_replays.csv), for the replays in test_mom_analytic23.jl; the method of ../osr/make_noise.m, with the recorded gradients. The model doesn't enter
% in a replay: csminwel gets recorded values and gradients, and its data are the start and the initial inverse Hessian. csminwel1.m itself is replayed on trace_<case>.csv, stage by
% stage, from the first point of the stage and 1e-4*eye (dynare_minimize_objective.m), then 4 times with every element v of the start and of that diagonal replaced
% by v*(1 + 1e-13*s) (1e-13*s for v = 0). The base replay must ask for the points of the trace bit for bit. Run it through run_matlab.sh make_replay_noise, on the machine
% of the fixtures. Rows: case,stage,evaluation,parameter,move; evaluation 0: the end.
% Signs: RandStream('mt19937ar', 'Seed', 20261222) for each stage, 2*(rand(2*n, 4) > 0.5) - 1, a column per run, the start first (the seed fixed in advance).
stock = use_stock_dynare72();
dynare_config();
global REPLAY
fn = fopen(fullfile(getenv('OUT_DIR'), 'noise_replays.csv'), 'w');
fx('header', fn, 'Moves of the points of csminwel1.m replayed on the traces, start and inverse Hessian times (1 + 1e-13 s), 4 runs, seed 20261222 (evaluation 0: the end)', 'make_replay_noise.m', stock);
fprintf(fn, 'case,stage,evaluation,parameter,move\n');
for c = {'ansch_stages2', 'ansch_prior2', 'sw_growth2', 'ansch_stages3'}
    nit = 1000;
    if strcmp(c{1}, 'sw_growth2'), nit = 2; end     % optim = ('MaxIter', ...)
    if strcmp(c{1}, 'ansch_stages3'), nit = 8; end
    T = readmatrix(['trace_' c{1} '.csv'], 'CommentStyle', '#', 'NumHeaderLines', 4);
    n = (size(T, 2) - 4)/2;                    % the parameters, fval, info(1), info(4), the sum of Sw, the gradient
    marks = unique(T(:, n+4), 'stable');
    rng(0, 'twister');                         % csminwel's random perturbations: the stream of the start of the run
    for stage = 1:numel(marks)
        t = T(T(:, n+4) == marks(stage), :);
        S = [zeros(2*n, 1), 2*(rand(RandStream('mt19937ar', 'Seed', 20261222), 2*n, 4) > 0.5) - 1];
        nudge = @(v, s) v.*(1 + 1e-13*s) + (v == 0).*(1e-13*s);
        state = rng;
        X = cell(1, 5); P = cell(1, 5);
        for q = 1:5
            rng(state);
            REPLAY = struct('values', t(:, n+1), 'gradients', t(:, n+5:end), 'k', 0, 'points', NaN(size(t, 1), n));
            [~, X{q}] = csminwel1(@replayed_objective, nudge(t(1, 1:n)', S(1:n, q)), diag(nudge(1e-4*ones(n, 1), S(n+1:end, q))), 1, 1e-7, nit, 2, 1e-6, false, false);
            if REPLAY.k ~= size(t, 1), X{q} = NaN(n, 1); REPLAY.points(:) = NaN; end      % another search
            P{q} = REPLAY.points;
            if q == 1, after = rng; end
        end
        rng(after);
        assert(isequal(P{1}, t(:, 1:n)), 'make_replay_noise: the base replay of %s, stage %d, does not ask for the points of the trace', c{1}, stage);
        largest = @(A) max(cat(3, abs(A{2} - A{1}), abs(A{3} - A{1}), abs(A{4} - A{1}), abs(A{5} - A{1})), [], 3, 'includenan');
        m = [largest(cellfun(@(x) x(:)', X, 'UniformOutput', false)); largest(P)];
        for e = 1:size(m, 1)
            for k = 1:n, fprintf(fn, '%s,%d,%d,%d,%.4g\n', c{1}, stage, e - 1, k, m(e, k)); end
        end
        fprintf('%s, stage %d: largest move of a point %.3g, of the end %.3g\n', c{1}, stage, max(m(2:end, :), [], 'all'), max(m(1, :)));
    end
end
fclose(fn);
fprintf('make_replay_noise: done\n');
