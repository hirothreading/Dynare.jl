% Writes the data of the tests that don't come from Dynare's test suite: sw_data.csv and nkm_data.csv, simulations of the models themselves at parameter values
% other than the starting values of the estimation; rbc_missing.csv, 160 observations of rbc_data.mat with some taken out; rbc_weights.mat, a weighting matrix.
% Run it through run_matlab.sh make_inputs. The fixtures of make_fixtures.m depend on these files.
stock_status = use_stock_dynare72();
outdir = getenv('OUT_DIR');

%% Smets and Wouters
write_mod('sw_base.mod', {'@#include "sw2007_common.inc"', ...
    'csadjcost = 5.2; chabb = 0.68; cprobp = 0.70; cprobw = 0.74; crpi = 1.95; crr = 0.79; crhoa = 0.95;', ...
    'shocks; var ea; stderr 0.50; var em; stderr 0.21; end;', 'set_dynare_seed(1);', 'stoch_simul(order=1, irf=0, periods=600, drop=100, nograph, noprint);'});
dynare('sw_base', 'noclearall', 'nograph');
write_series(outdir, 'sw_data.csv', 'A simulation of Smets and Wouters (2007) at other parameter values', stock_status, oo_, M_, options_.varobs, 500);

%% NKM
write_mod('nkm_base.mod', {'@#include "nkm_unconstrained.inc"', ...
    'varphip = 120; phipi = 2.2; phiy = 0.4; h = 0.72; rhos = 0.85; rhoi = 0.75; sigs = 0.0045; sigi = 0.0024;', 'set_dynare_seed(2);', ...
    'stoch_simul(order=2, pruning, irf=0, periods=300, drop=100, nograph, noprint);'});
dynare('nkm_base', 'noclearall', 'nograph');
write_series(outdir, 'nkm_data.csv', 'A simulation of NKM without its constraint at other parameter values, order 2 with pruning', stock_status, oo_, M_, options_.varobs, 200);

%% RBC
d = load('rbc_data.mat');
X = [d.n(1:160) d.c(1:160) d.iv(1:160)];
X(3, 1) = NaN; X(40:45, 2) = NaN; X(41:42, 3) = NaN; X(160, 1:2) = NaN;
write_csv(outdir, 'rbc_missing.csv', {'n', 'c', 'iv'}, X);
A = reshape(sin(1:169), 13, 13);
weighting_matrix = diag(10.^linspace(0, 2, 13)) + 0.1*(A*A')/13; %#ok<NASGU>
save(fullfile(outdir, 'rbc_weights.mat'), 'weighting_matrix', '-v7');
fprintf('make_inputs: done\n');

%% local functions
function write_mod(file, lines)
fid = fopen(file, 'w');
fprintf(fid, '%s\n', lines{:});
fclose(fid);
end

function write_series(outdir, file, what, stock_status, oo_, M_, names, n)
X = zeros(n, numel(names));
for k = 1:numel(names), X(:, k) = oo_.endo_simul(strcmp(M_.endo_names, names{k}), end-n+1:end)'; end
write_csv(outdir, file, names, X);
fprintf('%s: %s (%s)\n', file, what, stock_status);
end

function write_csv(outdir, file, names, X)
% without a comment line on top: MATLAB's dseries reads these files
fid = fopen(fullfile(outdir, file), 'w');
fprintf(fid, '%s\n', strjoin(names(:)', ','));
for t = 1:size(X, 1)
    s = arrayfun(@(x) sprintf('%.10g', x), X(t, :), 'UniformOutput', false);
    fprintf(fid, '%s\n', strjoin(s, ','));
end
fclose(fid);
end
