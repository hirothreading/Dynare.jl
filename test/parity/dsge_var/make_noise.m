% How far MATLAB's own results move under the perturbation of the measured-noise criterion (../measured_noise.jl), for the checks listed as ill conditioned
% in test_dsge_var.jl (README.md says why). Run it through run_matlab.sh make_noise, on the machine of the fixtures. No value is typed in here.
%
% - sw_calibrated, sw_estimated: hessian.m on dsge_var_likelihood at the mode of fixtures_<case>.csv, as dynare_estimation_1.m calls it after the search, with
%   the standard deviations and the Laplace approximation that follow;
% - rabanal_infinite: the end of the search by newrat from the starting values (the mode, the value), as dynare_estimation_1.m calls it;
% - levels, loglinear: dsge_var_likelihood at the points of points_<case>.csv (quantity "<point> <quantity>").
% The base run must reproduce the committed fixtures bit for bit. Then 4 runs in which every parameter p of the model (M_.params, the weight included) and
% every estimated parameter is replaced by p*(1 + 1e-13*s) (1e-13*s for p = 0), s = +-1. Signs: RandStream('mt19937ar', 'Seed', 20261222) for each case,
% 2*(rand(n, 4) > 0.5) - 1, a column per run, the parameters of the model first (the seed of ../osr, fixed in advance).
% noise.csv: case,quantity,index,move: the largest |perturbed - base| over the 4 runs (NaN: a run gave another error code).
stock = use_stock_dynare72();
outdir = getenv('OUT_DIR');
global M_ options_ estim_params_ bayestopt_
fn = fopen(fullfile(outdir, 'noise.csv'), 'w');
fx('header', fn, 'Moves of MATLAB''s results, parameters times (1 + 1e-13 s), 4 runs, seed 20261222', 'make_noise.m', stock);
fprintf(fn, 'case,quantity,index,move\n');
lines = splitlines(strtrim(fileread('cases.txt')));
for l = lines(~startsWith(lines, '#'))'
    p = strtrim(strsplit(l{1}, '|'));
    [name, source, command] = deal(p{:});
    if ~ismember(name, {'sw_calibrated', 'sw_estimated', 'rabanal_infinite', 'levels', 'loglinear'}), continue; end
    src = fileread(source);
    fid = fopen([name '.mod'], 'w');
    fprintf(fid, '%s\n%s\n', src(1:regexp(src, '(?<=\n)estimation\(', 'once') - 1), regexprep(command, 'mode_compute=\d', 'mode_compute=0'));
    fclose(fid);
    fx('clear');
    dynare(name, 'noclearall', 'nograph');
    options_ = select_qz_criterium_value(options_);     % dynare_estimation_1.m resets the criterium at its end
    fixtures = read_csv(['fixtures_' name '.csv']);
    committed = @(q) fixtures.value(strcmp(fixtures.quantity, q));
    [x0, ~, ~, lb, ub] = set_prior(estim_params_, M_, options_);
    B = prior_bounds(bayestopt_, options_.prior_trunc);
    B.lb = max(B.lb, lb);
    B.ub = min(B.ub, ub);
    if startsWith(name, 'sw_')
        x = committed('mode');
        noise(fn, name, x, @(x, M) after_the_mode(x, M, B), ...
              {'hessian', committed('hessian'); 'std', committed('std'); 'laplace', committed('laplace')});
    elseif strcmp(name, 'rabanal_infinite')
        noise(fn, name, x0, @(x, M) newrat_end(x, M, B), {'mode', committed('mode'); 'fval', committed('fval')});
    else
        points = fixed_points(x0, x0, B, bayestopt_.name);
        values = read_csv(['points_' name '.csv']);
        for k = 1:size(points, 1)
            v = values(strcmp(values.point, points{k, 1}), :);
            if v.value(strcmp(v.quantity, 'info1')) ~= 0, continue; end
            quantities = setdiff(unique(v.quantity, 'stable'), {'x', 'weight', 'info1', 'info4', 'lnprior'}, 'stable');
            reference = cellfun(@(q) {[points{k, 1} ' ' q], v.value(strcmp(v.quantity, q))}, quantities, 'UniformOutput', false);
            M_.params(strcmp(M_.param_names, 'dsge_prior_weight')) = points{k, 3};
            noise(fn, name, points{k, 2}, @(x, M) at_point(x, M, B, quantities), vertcat(reference{:}));
        end
    end
end
fclose(fn);
fprintf('make_noise: done\n');

function noise(fn, name, x, f, reference)
% reference: quantity, committed values; f returns them one after the other
global M_
s = RandStream('mt19937ar', 'Seed', 20261222);
v = [M_.params; x];
n = numel(v);
signs = [zeros(n, 1), 2*(rand(s, n, 4) > 0.5) - 1];
for q = 1:5
    w = v.*(1 + 1e-13*signs(:, q));
    w(v == 0) = 1e-13*signs(v == 0, q);
    M = M_;
    M.params = w(1:numel(M_.params));
    r = f(w(numel(M_.params) + 1:end), M);
    if q == 1
        base = r;
        move = zeros(size(r));
        assert(isequaln(r, vertcat(reference{:, 2})), 'make_noise: the base run of %s, %s does not reproduce the fixtures', name, reference{1, 1});
    else
        move = max(move, abs(r - base), 'includenan');
    end
end
i = 0;
for q = reference'
    for k = 1:numel(q{2}), fprintf(fn, '%s,%s,%d,%.4g\n', name, q{1}, k, move(i + k)); end
    i = i + numel(q{2});
end
end

function a = arguments_of_the_objective(M, B)
global oo_ options_ estim_params_ bayestopt_ dataset_ dataset_info
a = {dataset_, dataset_info, options_, M, estim_params_, bayestopt_, B, oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state};
end

function r = after_the_mode(x, M, B)
% the lines of dynare_estimation_1.m
global options_
nx = numel(x);
args = arguments_of_the_objective(M, B);
hh = reshape(hessian(str2func('dsge_var_likelihood'), x, options_.gstep, args{:}), nx, nx);
hsd = sqrt(diag(hh));
invhess = inv(hh./(hsd*hsd'))./(hsd*hsd');
stdh = sqrt(diag(invhess));
log_det_invhess = log(det(invhess./(stdh*stdh'))) + 2*sum(log(stdh));
r = [hh(:); stdh; .5*nx*log(2*pi) + .5*log_det_invhess - dsge_var_likelihood(x, args{:})];
end

function r = newrat_end(x, M, B)
global options_ bayestopt_
args = arguments_of_the_objective(M, B);
[x, fval] = dynare_minimize_objective(str2func('dsge_var_likelihood'), x, 5, options_, [B.lb B.ub], bayestopt_.name, bayestopt_, [], args{:});
r = [x; fval];
end

function r = at_point(x, M, B, quantities)
global M_
saved = M_;
M_ = M;
v = evaluate_point({'', x, M.params(strcmp(M.param_names, 'dsge_prior_weight'))}, B, true);
M_ = saved;
r = [];
for q = quantities'
    k = strcmp(v(:, 1), q{1});
    if ~any(k), r = NaN; return; end
    r = [r; v{k, 2}(:)]; %#ok<AGROW>
end
end

function t = read_csv(file)
t = readtable(file, 'CommentStyle', '#', 'TextType', 'char', 'Delimiter', ',');
end
