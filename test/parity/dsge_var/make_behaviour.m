% What MATLAB Dynare 7.2 does with estimation(dsge_var) and other options, and the inputs that it rejects: matlab_behaviour.txt, one line per case of
% behaviour_cases.txt (name | "runs", with the objective at the starting values, or the error message). Run it through run_matlab.sh make_behaviour.
% For the cases that run, behaviour_noise.csv: how far that value moves under the perturbation of the measured-noise criterion (../measured_noise.jl), as
% make_noise.m measures it for the points of growth.mod, whose likelihood is listed as ill conditioned (README.md): 4 runs in which every parameter p of the
% model and every starting value is replaced by p*(1 + 1e-13*s) (1e-13*s for p = 0), signs from RandStream('mt19937ar', 'Seed', 20261222). No value is typed in.
stock_status = use_stock_dynare72();
outdir = getenv('OUT_DIR');
fid = fopen(fullfile(outdir, 'matlab_behaviour.txt'), 'w');
fx('header', fid, 'estimation(dsge_var): what MATLAB does', 'make_behaviour.m', stock_status);
fn = fopen(fullfile(outdir, 'behaviour_noise.csv'), 'w');
fx('header', fn, 'Moves of the objective of the cases of matlab_behaviour.txt that run, parameters times (1 + 1e-13 s), 4 runs, seed 20261222', 'make_behaviour.m', stock_status);
fprintf(fn, 'case,move\n');
% growth_data.csv with an observation missing
txt = splitlines(strtrim(fileread('growth_data.csv')));
txt{40} = regexprep(txt{40}, ',.*', ',NaN');
f = fopen('growth_missing.csv', 'w'); fprintf(f, '%s\n', txt{:}); fclose(f);
global oo_ M_ options_ estim_params_ bayestopt_ dataset_ dataset_info
lines = splitlines(strtrim(fileread('behaviour_cases.txt')));
for l = lines(~startsWith(lines, '#'))'
    k = strfind(l{1}, '|');
    name = strtrim(l{1}(1:k(1)-1));
    src = fileread('growth.mod');
    for r = strsplit(l{1}(k(1)+1:end), ';;')
        p = strsplit([r{1} ' '], '=> ');
        old = strrep(strtrim(p{1}), '@', newline);
        assert(isscalar(strfind(src, old)), '%s: "%s" not found once', name, old);
        src = strrep(src, old, strtrim(p{2}));
    end
    f = fopen(['b_' name '.mod'], 'w'); fwrite(f, src); fclose(f);
    fx('clear');
    try
        dynare(['b_' name], 'noclearall', 'nograph');
        o = select_qz_criterium_value(options_);
        B = prior_bounds(bayestopt_, 0);
        value = dsge_var_likelihood(set_prior(estim_params_, M_, options_), dataset_, dataset_info, o, M_, estim_params_, bayestopt_, B, oo_.dr, oo_.steady_state, ...
                                    oo_.exo_steady_state, oo_.exo_det_steady_state);
        outcome = sprintf('runs %.17g', value);
        % MATLAB's own moves at this point
        x0 = set_prior(estim_params_, M_, options_);
        v = [M_.params; x0(:)];
        n = numel(v);
        signs = 2*(rand(RandStream('mt19937ar', 'Seed', 20261222), n, 4) > 0.5) - 1;
        move = 0;
        for q = 1:4
            w = v.*(1 + 1e-13*signs(:, q));
            w(v == 0) = 1e-13*signs(v == 0, q);
            M = M_;
            M.params = w(1:numel(M_.params));
            r = dsge_var_likelihood(w(numel(M_.params) + 1:end), dataset_, dataset_info, o, M, estim_params_, bayestopt_, B, oo_.dr, oo_.steady_state, ...
                                    oo_.exo_steady_state, oo_.exo_det_steady_state);
            move = max(move, abs(r - value), 'includenan');
        end
        fprintf(fn, '%s,%.4g\n', name, move);
    catch e
        outcome = e.message;
    end
    fprintf(fid, '%s | %s\n', name, strtrim(regexprep(outcome, '\s+', ' ')));
end
for code = [52 53]
    fprintf(fid, 'code%d | %s\n', code, get_error_message([code 0 0 0], struct()));
end
fclose(fid);
fclose(fn);
fprintf('make_behaviour: done\n');
