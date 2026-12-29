% How far MATLAB's own posterior impulse responses move under the perturbation of the measured-noise criterion (../measured_noise.jl), for the cases of cases.txt with
% relative_irf (see README.md: why these are ill conditioned). Run it through run_matlab.sh, on the machine of the fixtures and after make_fixtures.m: it reads the fixtures. No value
% is typed in here.
%
% Each case runs as in make_fixtures.m; then PosteriorIRF.m runs again with its arguments, the same parameter draws and the same normal numbers: a base run, and 4 runs in which
% every parameter p (M_.params, and the estimated parameters of every draw) is replaced by p*(1 + 1e-13*s) (1e-13*s for p = 0), s = +-1. Signs:
% RandStream('mt19937ar', 'Seed', 20261222), 2*(rand(n, 4) > 0.5) - 1 for the n parameters of the model followed by the estimated ones. The base run must reproduce the committed fixture bit for
% bit, or at order 3, where MATLAB's rules do not repeat themselves (PORTING_STATUS.md), the moves are taken from the committed values. M_.Sigma_e is not perturbed but where its elements
% are estimated.
%
%   noise.csv   case,statistic,response,moves (deciles: period by period)
stock = use_stock_dynare72();
outdir = getenv('OUT_DIR');
only = getenv('ONLY');
po_lib('record');
po_lib('copy', fullfile(fileparts(which('dynare')), 'estimation', 'PosteriorIRF.m'), sprintf('%% Set the number of periods\n'), ...
       sprintf('global PO_ARGUMENTS\nif isempty(PO_ARGUMENTS), PO_ARGUMENTS = {type,options_,estim_params_,oo_,M_,bayestopt_,dataset_,dataset_info,dispString}; end\n'));
clear functions; rehash
fid = fopen(fullfile(outdir, 'noise.csv'), 'w');
fx('header', fid, 'Moves of MATLAB''s posterior impulse responses under parameters times (1 + 1e-13 s), 4 runs, seed 20261222.', 'make_noise.m', stock);
cases = po_lib('cases', 'cases.txt');
global PO_SUBU PO_SUBDRAWS PO_NORMALS PO_REPLAY PO_ARGUMENTS %#ok<GVMIS>
for k = 1:size(cases, 1)
    c = cases(k, :);
    if ~contains(c{6}, 'relative_irf') || ~isempty(only) && ~any(strcmp(strsplit(only, ','), c{1})), continue, end
    name = c{1};
    c{6} = [c{6} ', nograph'];
    fx('clear');
    PO_SUBU = []; PO_SUBDRAWS = {}; PO_NORMALS = {}; PO_REPLAY = []; PO_ARGUMENTS = {};
    po_lib('write', c{:});
    dynare(name, 'noclearall', 'nointeractive');
    A = PO_ARGUMENTS;
    draws = PO_SUBDRAWS{1};
    np = numel(A{5}.params);
    S = 2*(rand(RandStream('mt19937ar', 'Seed', 20261222), np + size(draws, 2), 4) > 0.5) - 1;
    nudge = @(p, s) p.*(1 + 1e-13*s) + (p == 0).*(1e-13*s);
    committed = read_fixture(name);
    move = containers.Map();
    for q = 0:4
        B = A;
        x = draws;
        if q > 0
            B{5}.params = nudge(A{5}.params, S(1:np, q));
            x = nudge(draws, repmat(S(np+1:end, q)', size(draws, 1), 1));
        end
        PO_REPLAY = struct('draws', x, 'normals', {PO_NORMALS}, 'position', 0);
        o = PosteriorIRF(B{:});
        assert(PO_REPLAY.position == numel(PO_NORMALS), 'make_noise: not all the numbers were used');
        same = true;
        for f = fieldnames(o.PosteriorIRF.dsge)'
            for r = fieldnames(o.PosteriorIRF.dsge.(f{1}))'
                key = [f{1} ',' r{1}];
                v = o.PosteriorIRF.dsge.(f{1}).(r{1});
                base = committed(key);
                assert(numel(v) == numel(base), 'make_noise: %s has another size', key);
                d = abs(v(:) - base(:));
                d(isnan(v(:)) & isnan(base(:))) = 0;
                if q == 0
                    same = same && isequaln(v(:), base(:));
                    move(key) = zeros(size(d));
                    if ~isequaln(v(:), base(:)), assert(A{2}.order == 3, 'make_noise: the base run of %s does not reproduce %s', name, key); move(key) = d; end
                else
                    move(key) = max(move(key), d, 'includenan');
                end
            end
        end
        if q == 0, fprintf('BASE %s same %d\n', name, same); end
    end
    PO_REPLAY = [];
    for key = keys(move), fx('row', fid, [name ',' key{1}], move(key{1})); end
    fprintf('CASE %s: largest move %.3g\n', name, max(cellfun(@max, values(move))));
end
fclose(fid);
fprintf('make_noise: done\n');

function m = read_fixture(name)
% the arrays oo:PosteriorIRF.dsge.<statistic>.<response> of the committed <name>.csv and <name>.f64
m = containers.Map();
fid = fopen([name '.f64'], 'r', 'ieee-le'); v = fread(fid, Inf, 'float64'); fclose(fid);
for l = splitlines(fileread([name '.csv']))'
    t = regexp(l{1}, '^array,oo:PosteriorIRF\.dsge\.(\w+)\.(\w+),(\d+),(\d+),(\d+)$', 'tokens', 'once');
    if isempty(t), continue, end
    n = str2double(t(3:5));
    m([t{1} ',' t{2}]) = v(n(1) + (1:n(2)*n(3)));
end
end
