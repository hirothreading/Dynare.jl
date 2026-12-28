% Writes the "data" of the tests (matched_irfs blocks): rbc_data.inc, from rbc_irf_matching_data.csv of Dynare 7.2's example;
% sw_data.inc and nkm_data.inc, the IRFs of the models themselves (stoch_simul, order 1) at parameter values other than the starting
% values of the estimation. Run it through run_matlab.sh make_inputs. The fixtures of make_fixtures.m depend on these files.
stock_status = use_stock_dynare72();
outdir = getenv('OUT_DIR');

%% the example: values and weights (the inverse of the variances), as in rbc_irf_matching.mod
d = importdata('rbc_irf_matching_data.csv');
fid = open_inc(outdir, 'rbc_data.inc', 'The matched IRFs of example 2 of rbc_irf_matching.mod: rbc_irf_matching_data.csv', stock_status);
vec = @(name, v) fprintf(fid, '%s = [%s];\n', name, strjoin(arrayfun(@(x) sprintf('%.17g', x), v(:)', 'UniformOutput', false), ', '));
vec('irfs_ghat_eps_g', d.data(2:80, 1));
vec('irfs_log_y_eps_g', d.data(1:80, 2));
vec('weights_ghat_eps_g', 1./d.data(2:80, 3));
vec('weights_log_y_eps_g', 1./d.data(1:80, 4));
fprintf(fid, '\nmatched_irfs;\nvar ghat ; varexo eps_g; periods 2:80; values (irfs_ghat_eps_g);  weights (weights_ghat_eps_g);\n');
fprintf(fid, 'var log_y; varexo eps_g; periods 1:80; values (irfs_log_y_eps_g); weights (weights_log_y_eps_g);\nend;\n');
fclose(fid);

%% Smets and Wouters
write_mod('sw_base.mod', {'@#include "sw2007_common.inc"', ...
    'csadjcost = 5.2; chabb = 0.68; cprobp = 0.70; cprobw = 0.74; crpi = 1.95; crr = 0.79; crhoa = 0.95;', ...
    'shocks; var ea; stderr 0.50; var em; stderr 0.21; end;', 'stoch_simul(order=1, irf=15, nograph, noprint, nomoments) dy pinfobs robs labobs;'});
dynare('sw_base', 'noclearall', 'nograph');
write_irfs(outdir, 'sw_data.inc', 'IRFs of Smets and Wouters (2007) at other parameter values (make_inputs.m)', stock_status, oo_, ...
           {'dy', 'pinfobs', 'robs', 'labobs'}, {'ea', 'em'}, 15, ...
           {'dy(1), em, dy(2), em, %.8g;', {'dy', 'em', 'dy', 'em', -0.3}; 'pinfobs(1), ea, robs(1), ea, %.8g;', {'pinfobs', 'ea', 'robs', 'ea', 0.4}; ...
            'labobs(3), em, dy(3), ea, %.8g;', {'labobs', 'em', 'dy', 'ea', 0.2}});

%% NKM
write_mod('nkm_base.mod', {'@#include "nkm_unconstrained.inc"', ...
    'varphip = 120; phipi = 2.2; phiy = 0.4; h = 0.72; rhos = 0.85; rhoi = 0.75; sigs = 0.0045; sigi = 0.0024;', ...
    'stoch_simul(order=1, irf=12, nograph, noprint, nomoments) yg inom pi;'});
dynare('nkm_base', 'noclearall', 'nograph');
write_irfs(outdir, 'nkm_data.inc', 'IRFs of NKM without its constraint at other parameter values (make_inputs.m)', stock_status, oo_, ...
           {'yg', 'inom', 'pi'}, {'epss', 'epsi'}, 12, {});
fprintf('make_inputs: done\n');

%% local functions
function fid = open_inc(outdir, file, what, stock_status)
fid = fopen(fullfile(outdir, file), 'w');
fprintf(fid, '// %s\n// Written by make_inputs.m; do not edit. Dynare %s, MATLAB %s, %s, %s\n// Dynare files: %s\n', what, dynare_version(), version, computer, ...
        char(datetime('today', 'Format', 'yyyy-MM-dd')), stock_status);
end

function write_mod(file, lines)
fid = fopen(file, 'w');
fprintf(fid, '%s\n', lines{:});
fclose(fid);
end

function write_irfs(outdir, file, what, stock_status, oo_, variables, shocks, horizon, pairs)
% each IRF with the weight 1/(a tenth of its largest value)^2, given for each period (the preprocessor of DynarePreprocessor_jll doesn't accept a
% single weight for several elements of periods); pairs: the off-diagonal weights, as a fraction of the square root
% of the product of the two diagonal ones
fid = open_inc(outdir, file, what, stock_status);
weight = struct();
fprintf(fid, 'matched_irfs;\n');
for s = shocks
    for v = variables
        y = oo_.irfs.([v{1} '_' s{1}]);
        w = 1/(0.1*max(abs(y)))^2;
        weight.([v{1} '_' s{1}]) = str2double(sprintf('%.8g', w));
        fprintf(fid, 'var %s; varexo %s; periods %s; values %s; weights %s;\n', v{1}, s{1}, strjoin(arrayfun(@(k) sprintf('%d', k), 1:horizon, 'UniformOutput', false), ', '), ...
                strjoin(arrayfun(@(x) sprintf('%.8g', x), y(1:horizon), 'UniformOutput', false), ', '), strjoin(repmat({sprintf('%.8g', w)}, 1, horizon), ', '));
    end
end
fprintf(fid, 'end;\n');
if ~isempty(pairs)
    fprintf(fid, 'matched_irfs_weights;\n');
    for k = 1:size(pairs, 1)
        p = pairs{k, 2};
        fprintf(fid, [pairs{k, 1} '\n'], p{5}*sqrt(weight.([p{1} '_' p{2}])*weight.([p{3} '_' p{4}])));
    end
    fprintf(fid, 'end;\n');
end
fclose(fid);
end
