% MATLAB Dynare 7.2 reference fixtures for the derivatives of the solution with respect to the parameters (README.md). Run through
% run_matlab.sh, in a temporary folder, on the stock Dynare 7.2 files. For every case of cases.txt, dynare() solves the model, then
% identification.get_perturbation_params_derivs is called directly at order 1 in every mode of the case, with the arguments that
% +identification/get_jacobians.m and dsge_likelihood.m give it (d2flag = 0). No expected value is typed in.
%
% The preprocessor writes the files static_params_derivs.m and dynamic_params_derivs.m only for a file with a command that needs them:
% the .mod file of a case ends with an identification command that is not executed (inside `if false`).
%
% Output (OUT_DIR):
%   fixtures.csv  ragged rows without header (%.14g):
%                 case,point,<quantity>,values     params, ys, endo_start, exo (declaration order), Sigma_e, Correlation_matrix, ghx, ghu
%                 case,<mode>,<object>,<k>,i,v,... the elements i (linear index, column by column) of slice k (the k-th parameter)
%                                                  that are not zero; dOm: the lower triangle only (dyn_vech), and in the
%                                                  models of more than 30 variables for mode 0 only (the size of the file)
%                 case,<mode>,size,<object>,...    the size of each array
%   noise.csv     case,-1,<object>,<k>,i,move,... how far the elements of dghx and dghu in mode -1 move when the parameters are nudged: the
%                 measured-noise criterion of ../measured_noise.jl. 4 runs, every parameter p of the model replaced by p*(1 + 1e-13*s)
%                 (1e-13*s for p = 0), s = +-1: 2*(rand(n, 4) > 0.5) - 1 of a new RandStream('mt19937ar', 'Seed', 20261222) for each case, a
%                 column per run. Only the elements that may be listed (10*move > 1e-9*max(1, |value|)); the others keep the plain tolerance
%   gaps.csv      case,mode,object,gap: the largest difference between a mode and mode 0 of MATLAB, |a - b|/max(1, |b|)
%   info.csv      case,mode,failed,message
stock = use_stock_dynare72();
outdir = getenv('OUT_DIR');
only = getenv('ONLY');
lines = strsplit(strtrim(fileread('cases.txt')), newline);
fv = fopen(fullfile(outdir, 'fixtures.csv'), 'w');
fg = fopen(fullfile(outdir, 'gaps.csv'), 'w');
fi = fopen(fullfile(outdir, 'info.csv'), 'w');
fx('header', fv, 'Derivatives of the solution with respect to the parameters, ragged rows without header (make_fixtures.m).', 'make_fixtures.m', stock);
fn = fopen(fullfile(outdir, 'noise.csv'), 'w');
fx('header', fn, 'Moves of the finite differences of mode -1 under parameters times (1 + 1e-13 s), 4 runs, seed 20261222: case,mode,object,k,i,move,...', 'make_fixtures.m', stock);
fx('header', fg, 'Largest difference between a mode and mode 0 of MATLAB: case,mode,object,gap.', 'make_fixtures.m', stock);
fx('header', fi, 'Whether the call failed in MATLAB: case,mode,failed,message.', 'make_fixtures.m', stock);
objects = {'dYss', 'dg1', 'dghx', 'dghu', 'dOm', 'dSigma_e', 'dCorrelation_matrix'};
for k = 1:numel(lines)
    if startsWith(lines{k}, '#'), continue, end
    f = strtrim(strsplit(strtrim(lines{k}), '|', 'CollapseDelimiters', false));
    [name, model, defines, sd, corr, par, modes, commands] = deal(f{:});
    if ~isempty(only) && ~ismember(name, strsplit(only, ',')), continue, end
    text = '';
    for d = words(defines), text = [text '@#define ' strrep(d{1}, '=', ' = ') newline]; end %#ok<AGROW>
    fid = fopen([name '_case.mod'], 'w');
    fwrite(fid, [text fileread([model '.mod']) newline commands newline ...
                 'verbatim;' newline 'if false' newline 'end;' newline 'identification;' newline 'verbatim;' newline 'end' newline 'x_ = 1;' newline 'end;' newline]);
    fclose(fid);
    fx('clear');
    clear lyapunov_symm dyn_first_order_solver   % their persistent variables
    global M_ oo_ options_ %#ok<REDEFGL,TLEV>
    fprintf('\n##### case %s\n', name);
    try
        dynare([name '_case'], 'noclearall', 'nolog', 'nograph');
    catch ME
        fprintf(fi, '%s,dynare,1,%s\n', name, one_line(ME));
        fprintf('##### dynare failed: %s\n', ME.message);
        continue
    end
    % the parameters: indexes, and the structure that the estimated_params block and dynare_estimation_init would give
    indpmodel = index(par, M_.param_names);
    indpstderr = index(sd, M_.exo_names);
    indpcorr = zeros(0, 2);
    for c = words(corr), indpcorr(end+1, :) = index(strrep(c{1}, ':', ' '), M_.exo_names)'; end %#ok<AGROW>
    ep = struct('var_exo', indpstderr, 'var_endo', [], 'corrx', indpcorr, 'corrn', [], 'param_vals', indpmodel, 'skew_exo', [], ...
                'nvx', numel(indpstderr), 'nvn', 0, 'ncx', size(indpcorr, 1), 'ncn', 0, 'nsx', 0, 'nendoinit', 0, 'np', numel(indpmodel));
    if isempty(indpcorr), indpcorr = []; ep.corrx = []; end
    ep = check_for_calibrated_covariances(ep, M_, []);
    o = options_;
    o.order = 1;
    o.qz_criterium = 1+1e-6;   % as stoch_simul, osr and the estimation with the diffuse filter; empty, it would become 1-1e-6 inside
    [dr, info, M_.params] = compute_decision_rules(M_, o, oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);
    assert(info(1) == 0);
    fx('row', fv, [name ',point,params'], M_.params);
    fx('row', fv, [name ',point,ys'], dr.ys);
    fx('row', fv, [name ',point,endo_start'], oo_.steady_state);
    fx('row', fv, [name ',point,exo'], oo_.exo_steady_state);
    fx('row', fv, [name ',point,Sigma_e'], M_.Sigma_e);
    fx('row', fv, [name ',point,Correlation_matrix'], M_.Correlation_matrix);
    fx('row', fv, [name ',point,ghx'], dr.ghx);
    fx('row', fv, [name ',point,ghu'], dr.ghu);
    reference = [];
    for m = str2double(words(modes))
        o.analytic_derivation_mode = m;
        lastwarn('');
        try
            t0 = tic;
            D = identification.get_perturbation_params_derivs(M_, o, ep, dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state, ...
                                                              indpmodel, indpstderr, indpcorr, false);
            fprintf('##### %s mode %d: %.2f s; last warning: %s\n', name, m, toc(t0), strrep(lastwarn, newline, ' '));
        catch ME
            fprintf(fi, '%s,%d,1,%s\n', name, m, one_line(ME));
            fprintf('##### %s mode %d failed: %s\n', name, m, ME.message);
            continue
        end
        fprintf(fi, '%s,%d,0,\n', name, m);
        if m == 0, reference = D; end
        if m == -1
            move = struct('dghx', 0, 'dghu', 0);
            S = 2*(rand(RandStream('mt19937ar', 'Seed', 20261222), M_.param_nbr, 4) > 0.5) - 1;
            for run = 1:4
                Mn = M_;
                Mn.params = M_.params.*(1 + 1e-13*S(:, run)) + (M_.params == 0).*(1e-13*S(:, run));
                Dn = identification.get_perturbation_params_derivs(Mn, o, ep, dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state, ...
                                                                   indpmodel, indpstderr, indpcorr, false);
                for q = {'dghx', 'dghu'}, move.(q{1}) = max(move.(q{1}), abs(Dn.(q{1}) - D.(q{1}))); end
            end
            for q = {'dghx', 'dghu'}
                for p = 1:size(D.(q{1}), 3)
                    v = move.(q{1})(:, :, p);
                    i = find(10*v > 1e-9*max(1, abs(D.(q{1})(:, :, p))));
                    if ~isempty(i), fprintf(fn, '%s,%d,%s,%d%s\n', name, m, q{1}, p, sprintf(',%d,%.4g', [i(:)'; reshape(v(i), 1, [])])); end
                end
            end
        end
        for q = objects
            X = full(D.(q{1}));
            if ~all(isfinite(X(:))), fprintf('##### %s mode %d: %s has %d elements that are NaN or Inf\n', name, m, q{1}, sum(~isfinite(X(:)))); end
            sz = [size(X, 1) size(X, 2) size(X, 3)];
            if strcmp(q{1}, 'dYss'), sz = [size(X, 1) 1 size(X, 2)]; end
            X = reshape(X, sz);
            fx('row', fv, sprintf('%s,%d,size,%s', name, m, q{1}), sz);
            if strcmp(q{1}, 'dOm') && m ~= 0 && M_.endo_nbr > 30, sz(3) = 0; end
            for p = 1:sz(3)
                v = X(:, :, p);
                if strcmp(q{1}, 'dOm')
                    assert(~any(any(abs(v - v') > 1e-12*max(1, max(abs(v(:)))))));   % (NaN: passes)
                    v = dyn_vech(v);
                end
                i = find(v(:));
                if isempty(i), continue, end
                fprintf(fv, '%s,%d,%s,%d%s\n', name, m, q{1}, p, sprintf(',%d,%.14g', [i(:)'; reshape(v(i), 1, [])]));
            end
            if m ~= 0 && ~isempty(reference)
                R = full(reference.(q{1}));
                fprintf(fg, '%s,%d,%s,%.3g\n', name, m, q{1}, max([0; abs(X(:) - R(:))./max(1, abs(R(:)))]));
            end
        end
    end
end
fclose(fv); fclose(fn); fclose(fg); fclose(fi);
fprintf('make_fixtures: done\n');

function w = words(s)
    w = strsplit(strtrim(s));
    w = w(~cellfun(@isempty, w));
end

function i = index(names, list)
    w = words(names);
    i = zeros(numel(w), 1);
    for j = 1:numel(w)
        i(j) = find(strcmp(w{j}, list));
    end
end

function s = one_line(ME)
    s = strtrim(regexprep(ME.message, '[\s,]+', ' '));
    if ~isempty(ME.stack), s = sprintf('%s (%s:%d)', s, ME.stack(1).name, ME.stack(1).line); end
end
