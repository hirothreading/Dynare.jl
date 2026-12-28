% What MATLAB Dynare 7.2 does with estimation(dsge_var) and other options, and the inputs that it rejects: matlab_behaviour.txt, one line per case of
% behaviour_cases.txt (name | "runs", with the objective at the starting values, or the error message). Run it through run_matlab.sh make_behaviour.
stock_status = use_stock_dynare72();
outdir = getenv('OUT_DIR');
fid = fopen(fullfile(outdir, 'matlab_behaviour.txt'), 'w');
fx('header', fid, 'estimation(dsge_var): what MATLAB does', 'make_behaviour.m', stock_status);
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
    catch e
        outcome = e.message;
    end
    fprintf(fid, '%s | %s\n', name, strtrim(regexprep(outcome, '\s+', ' ')));
end
for code = [52 53]
    fprintf(fid, 'code%d | %s\n', code, get_error_message([code 0 0 0], struct()));
end
fclose(fid);
fprintf('make_behaviour: done\n');
