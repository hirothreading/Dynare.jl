% The stages of MATLAB's piecewise Kalman filter at some draws of ../fixtures.csv, for compare_stages.jl (README.md of the folder above). Run through
% ../run_matlab.sh diagnose/make_stages, on the stock Dynare 7.2 files. Writes stages.mat into OUT_DIR.
% JOSEPH=1, FILTERED=1 (environment): changes one line each of a copy of +occbin/kalman_update_algo_1.m, to formulas that are equal in exact arithmetic:
%   JOSEPH    the variance of the updated state, P - K*P, as L*P*L' (Joseph's form with H = 0, L = I - K);
%   FILTERED  the updated state and the next prediction from the filter (a + K*v), not from the solver's path, which starts at the smoothed state of t-1.
stock = use_stock_dynare72(); fprintf('Dynare files: %s\n', stock);
draws = [1 15 56 97 98];
outdir = getenv('OUT_DIR');
root = fileparts(which('dynare'));
global STAGES CALLS
CALLS = [];
src = fileread(fullfile(root, 'kalman', 'likelihood', 'missing_observations_kalman_filter.m'));
src = change(src, sprintf('lik(1:s) = .5*lik(1:s);\n'), [sprintf('lik(1:s) = .5*lik(1:s);\n') ...
    'global STAGES; if occbin_.status, STAGES = struct(''lik'', lik, ''a0'', a0, ''a1'', a1, ''P0'', P0, ''P1'', P1, ''TT'', TT, ''RR'', RR, ''CC'', CC, ''Q'', Q, ''Y'', Y); end' newline], 1);
write_text('missing_observations_kalman_filter.m', src);
src = fileread(fullfile(root, '+occbin', 'kalman_update_algo_1.m'));
update = '[a, a1, P, P1, v, alphahat, etahat, lik, V, error_flag] = occbin_kalman_update0(a,a1,P,P1,data_index,Z,v,Y,H,QQQ,TT,RR,CC,iF,L,mm, options_.rescale_prediction_error_covariance, options_.occbin.likelihood.IF_likelihood, options_.occbin.filter.state_covariance);';
src = change(src, update, [update newline 'global CALLS; CALLS(end+1) = lik;'], 4);
if strcmp(getenv('JOSEPH'), '1')
    src = change(src, 'P(:,:,t)  = P(:,:,t) - K*P(:,:,t);', 'P(:,:,t)  = L(:,:,t)*P(:,:,t)*L(:,:,t)'';', 1);
end
if strcmp(getenv('FILTERED'), '1')
    src = change(src, 'a = out.piecewise(1:2,my_order_var)'' - repmat(out.ys(my_order_var),1,2);', ...
                 'af = a(:,2); a = [af, ss.T(my_order_var,my_order_var,2)*af + ss.C(my_order_var,2)];', 1);
end
write_text(fullfile('+occbin', 'kalman_update_algo_1.m'), src);
clear functions
rehash
write_text('tails_pkf.mod', change(fileread('nkm_pkf.mod'), 'nobs=120, first_obs=1', 'nobs=16, first_obs=36', 1));
dynare('tails_pkf', 'noclearall', 'nograph')
[dataset_, dataset_info] = makedataset(options_);
options_ = select_qz_criterium_value(options_);
bounds = prior_bounds(bayestopt_, options_.prior_trunc);
fixtures = readtable('fixtures.csv', 'CommentStyle', '#', 'TextType', 'string');
out = struct();
for d = draws
    x = NaN(numel(bayestopt_.name), 1);
    for i = 1:numel(x)
        x(i) = fixtures.value(fixtures.filter == "pkf" & fixtures.draw == d & fixtures.quantity == "param" & fixtures.name == bayestopt_.name{i});
    end
    CALLS = [];
    STAGES = [];
    f = dsge_likelihood(x, dataset_, dataset_info, options_, M_, estim_params_, bayestopt_, bounds, oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);
    s = STAGES;
    s.objective = f; s.x = x; s.calls = CALLS;
    out.(sprintf('draw_%d', d)) = s;
end
out.names = bayestopt_.name;
save(fullfile(outdir, 'stages.mat'), '-struct', 'out', '-v7');
fprintf('make_stages: done\n');

function src = change(src, old, new, n)
assert(numel(strfind(src, old)) == n, 'found %d times: %s', numel(strfind(src, old)), old);
src = strrep(src, old, new);
end
function write_text(name, text)
fid = fopen(name, 'w'); fwrite(fid, text); fclose(fid);
end
