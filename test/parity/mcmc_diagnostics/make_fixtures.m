% Fixtures of the parity test of the MCMC convergence diagnostics of the estimation command
% (matlab/convergence_diagnostics/*.m, Dynare 7.2; see README.md). Run it through run_matlab.sh.
% Uses MATLAB Dynare 7.2 routines only; no expected value is typed in here.
%
% The diagnostics are deterministic functions of the stored draws: each case runs one MCMC of Smets
% and Wouters (2007) (../sw2007/sw2007_common.inc, default set-up, at the mode of
% ../mode_file/sw_newrat_mode.mat, mode_compute = 0, MATLAB's serial sampler), keeps MATLAB's
% metropolis files (metropolis_<case>/: the draws the Julia test reads), and writes what
% mcmc_diagnostics.m computed. Then, on the same draws, CutSample.m and mcmc_diagnostics.m are called
% again with other options (variants: mh_drop, taper_steps, geweke_interval, raftery_lewis_qrs, invalid
% values that MATLAB replaces by its defaults).
%
% The Brooks and Gelman arrays (UDIAG, MDIAG and the iterations xx) are only drawn, never stored: a
% copy of convergence_diagnostics/mcmc_diagnostics.m written into the (temporary) current folder,
% which MATLAB uses instead of the original, saves them with setappdata after their last change.
%
% The runs reach none of the locally patched lines of the install (no OccBin, no mh_recover;
% posterior_sampler_core.m's patch concerns mh_recover only).
%
% Output, per case or variant <tag>: <tag>.csv (two '#' lines; rows 'quantity,values...'; 'names,...'
% the estimated parameters in MATLAB's order (get_the_name.m); 'graph_files,...' the diagnostics
% figures in <case>/graphs after the dynare run; 'which,<function>,<path>' the statistics functions
% MATLAB used; an index 'array,<name>,<offset>,<rows>,<columns>' of the arrays in <tag>.f64: float64,
% little endian, column-major, one after the other, offsets in numbers of float64), and
% kernel_ifac.csv (mcmc_ifac.m on the first n draws of a chain, for several n and Nc) and
% kernel_raftery_lewis.csv (raftery_lewis.m on a chain, for three quantiles; DG_ONLY=kernel, after
% the sw_short case).

% Runs stock Dynare 7.2 (../_common/use_stock_dynare72.m: the .orig-72 copies of the locally patched files of the install,
% PORTING_STATUS.md, "Local patches in the Dynare 7.2 installs"); the status text goes into the header of each fixture.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
outdir = getenv('OUT_DIR');
only = getenv('DG_ONLY');
dynare_config();
dynare_root = fileparts(which('dynare'));

make_copy(fullfile(dynare_root, 'convergence_diagnostics', 'mcmc_diagnostics.m'), ...
          {'UDIAG(:,[2 4 6],:) = UDIAG(:,[2 4 6],:)/nblck;', ...
           sprintf('UDIAG(:,[2 4 6],:) = UDIAG(:,[2 4 6],:)/nblck;\nsetappdata(0, ''DG_UDIAG'', UDIAG); setappdata(0, ''DG_XX'', xx);')}, ...
          {'MDIAG(:,[2 4 6],:) = MDIAG(:,[2 4 6],:)/nblck;', ...
           sprintf('MDIAG(:,[2 4 6],:) = MDIAG(:,[2 4 6],:)/nblck;\nsetappdata(0, ''DG_MDIAG'', MDIAG);')});
clear functions
rehash
assert(startsWith(which('mcmc_diagnostics'), pwd), 'the copy of mcmc_diagnostics is not used');

variant = @(tag, drop, taper, interval, rl, qrs) struct('tag', tag, 'mh_drop', drop, 'taper_steps', taper, ...
                                                       'geweke_interval', interval, 'rl', rl, 'qrs', qrs);
if isempty(only) || any(strcmp(strsplit(only, ','), 'sw_diag'))
    run_case('sw_diag', '', ...
             [variant('drop0', 0, [2 5 10 20 50], [0.1 0.7], true, [0.1 0.02 0.8]), ...
              variant('invalid', 0.3, [4 8 15], [0.6 0.2], true, [0.005 0.025 0.95])], outdir, stock_status);
end
if isempty(only) || any(strcmp(strsplit(only, ','), 'sw_diag1'))
    % three files of at most 800 draws (MAX_nruns = ceil(MaxNumberOfBytes/(npar+2)/8), 36 parameters)
    run_case('sw_diag1', 'options_.MaxNumberOfBytes = 800*(36+2)*8;', ...
             variant('b', 0.2, [3 6], [0.25 0.45], true, [0.05 0.01 0.9]), outdir, stock_status);
end
if isempty(only) || any(strcmp(strsplit(only, ','), 'sw_short'))
    % mh_drop = 0.99 keeps 3 draws per chain: Nc = 0 lags in mcmc_ifac.m (DYNARE_BUGS.md #72)
    run_case('sw_short', '', variant('tiny', 0.99, [4 8 15], [0.2 0.5], false, [0.025 0.005 0.95]), outdir, stock_status);
    % mcmc_ifac.m on the first n draws of the first parameter of chain 1, for several Nc
    s = load(fullfile('sw_short', 'metropolis', 'sw_short_mh1_blck1.mat'), 'x2');
    K = [];
    for n = [2 3 4 5 6 7 8 9 10 11 50 150 300]
        for Nc = unique([n/2 1000 3 7.5 0.5 1 2])
            K(end + 1, :) = [n Nc mcmc_ifac(s.x2(1:n, 1), Nc)]; %#ok<AGROW>
        end
    end
    fid = fopen(fullfile(outdir, 'kernel_ifac.csv'), 'w');
    fx('header', fid, 'mcmc_ifac.m (Dynare 7.2) on the first n draws of parameter 1 of chain 1 of metropolis_sw_short; columns n, Nc, Ifac', 'make_fixtures.m', stock_status);
    for i = 1:size(K, 1)
        fx('row', fid, 'ifac', K(i, :));
    end
    fclose(fid);
end
if isempty(only) || any(strcmp(strsplit(only, ','), 'kernel'))
    % raftery_lewis.m on the draws of metropolis_sw_short (chain 1, all 300 draws, each parameter)
    % for three quantiles, and on a short series of 0/1 values; columns q, r, s, parameter (0: the
    % series), M_burn, N_prec, k_thin, k_ind, I_stat, N_total, N_min. (raftery_lewis([1;0;0;1], 0.5,
    % 0.1, 0.95) never returns in MATLAB: DYNARE_BUGS.md #840, see README.md.)
    s = load(fullfile(outdir, 'metropolis_sw_short', 'sw_short_mh1_blck1.mat'), 'x2');
    K = [];
    for qrs = [0.025 0.005 0.95; 0.1 0.02 0.9; 0.5 0.05 0.95]'
        r = raftery_lewis(s.x2, qrs(1), qrs(2), qrs(3));
        K = [K; repmat(qrs', size(s.x2, 2), 1) (1:size(s.x2, 2))' r.M_burn r.N_prec r.k_thin r.k_ind r.I_stat r.N_total repmat(r.N_min, size(s.x2, 2), 1)]; %#ok<AGROW>
    end
    r = raftery_lewis([1;0;0;1;0;1;1;0;1;0;0;1;0;1;1;0], 0.5, 0.1, 0.95);
    K = [K; 0.5 0.1 0.95 0 r.M_burn r.N_prec r.k_thin r.k_ind r.I_stat r.N_total r.N_min];
    fid = fopen(fullfile(outdir, 'kernel_raftery_lewis.csv'), 'w');
    fx('header', fid, 'raftery_lewis.m (Dynare 7.2) on chain 1 of metropolis_sw_short and on the series [1 0 0 1 0 1 1 0 1 0 0 1 0 1 1 0]; columns q, r, s, parameter (0: the series), M_burn, N_prec, k_thin, k_ind, I_stat, N_total, N_min', 'make_fixtures.m', stock_status);
    for i = 1:size(K, 1)
        fx('row', fid, 'rl', K(i, :));
    end
    fclose(fid);
end
fprintf('make_fixtures: done\n');

function make_copy(original, varargin)
src = fileread(original);
for k = 1:numel(varargin)
    anchor = varargin{k}{1};
    assert(numel(strfind(src, anchor)) == 1, 'anchor %d not found once in %s', k, original);
    src = strrep(src, anchor, varargin{k}{2});
end
[~, name, ext] = fileparts(original);
fid = fopen([name ext], 'w');
fwrite(fid, src);
fclose(fid);
end

function run_case(name, verbatim, variants, outdir, stock_status)
global M_ options_ oo_ estim_params_ bayestopt_
fx('clear');
% MATLAB-only settings inserted before the estimation statement of the copy (the text is put back)
src = fileread([name '.mod']);
lines = splitlines(src);
k = find(startsWith(strtrim(lines), 'estimation('));
assert(numel(k) == 1, 'one estimation statement expected in %s.mod', name);
lines{k} = sprintf('verbatim;\noptions_.parallel_info.use_pct.estimation.sampler = false;\n%s\nend;\n%s', verbatim, lines{k});
fid = fopen([name '.mod'], 'w'); fprintf(fid, '%s\n', strjoin(lines, newline)); fclose(fid);
clear_appdata();
t0 = tic;
dynare(name, 'noclearall', 'nograph')
elapsed = toc(t0);
fid = fopen([name '.mod'], 'w'); fwrite(fid, src); fclose(fid);
assert(options_.nograph == 1);

metropolis = fullfile(M_.dname, 'metropolis');
% MATLAB's MCMC files, as the run left them
mdir = fullfile(outdir, ['metropolis_' name]);
if ~isfolder(mdir), mkdir(mdir); end
delete(fullfile(mdir, '*.mat'));
for f = [dir(fullfile(metropolis, [M_.fname '_mh*_blck*.mat'])); dir(fullfile(metropolis, [M_.fname '_mh_history_*.mat']))]'
    copyfile(fullfile(f.folder, f.name), fullfile(mdir, f.name));
end
% the diagnostics figures written under nograph (DYNARE_BUGS.md #1000)
g = [dir(fullfile(M_.dname, 'graphs', '*_udiag*')); dir(fullfile(M_.dname, 'graphs', '*_mdiag*'))];
graph_files = sort({g.name});

input = struct('tag', name, 'mh_drop', options_.mh_drop, 'taper_steps', options_.convergence.geweke.taper_steps, ...
               'geweke_interval', options_.convergence.geweke.geweke_interval, ...
               'rl', options_.convergence.rafterylewis.indicator, 'qrs', options_.convergence.rafterylewis.qrs);
write_tag(name, input, elapsed, graph_files, outdir, stock_status);
for v = variants
    options_.mh_drop = v.mh_drop;
    options_.convergence.geweke.taper_steps = v.taper_steps;
    options_.convergence.geweke.geweke_interval = v.geweke_interval;
    options_.convergence.rafterylewis.indicator = v.rl;
    options_.convergence.rafterylewis.qrs = v.qrs;
    CutSample(M_, options_, 'make_fixtures');
    if isfield(oo_, 'convergence'), oo_ = rmfield(oo_, 'convergence'); end
    clear_appdata();
    t0 = tic;
    oo_ = mcmc_diagnostics(options_, estim_params_, M_, oo_);
    write_tag([name '_' v.tag], v, toc(t0), {}, outdir, stock_status);
end
end

function clear_appdata()
for a = {'DG_UDIAG', 'DG_XX', 'DG_MDIAG'}
    if isappdata(0, a{1}), rmappdata(0, a{1}); end
end
end

function write_tag(tag, input, elapsed, graph_files, outdir, stock_status)
global M_ options_ oo_ estim_params_
metropolis = fullfile(M_.dname, 'metropolis');
record = load_last_mh_history_file(metropolis, M_.fname);
[nblck, npar] = size(record.LastParameters);
names = cell(npar, 1);
for j = 1:npar
    names{j} = get_the_name(j, false, M_, estim_params_, options_.varobs);
end
arrays = cell(0, 2);
fid = fopen(fullfile(outdir, [tag '.csv']), 'w');
fx('header', fid, sprintf('MCMC convergence diagnostics of MATLAB Dynare 7.2, Smets and Wouters (2007), %s (see README.md); MATLAB %.1f s. Arrays in %s.f64.', tag, elapsed, tag), ...
   'make_fixtures.m', stock_status);
put = @(q, v) fx('row', fid, q, v);
fprintf(fid, 'names,%s\n', strjoin(names', ','));
fprintf(fid, 'graph_files%s\n', sprintf(',%s', graph_files{:}));
for f = {'quantile', 'chi2cdf', 'norminv'}
    fprintf(fid, 'which,%s,%s\n', f{1}, strrep(which(f{1}), ',', ';'));
end
put('npar', npar); put('nblck', nblck);
put('replic', sum(record.MhDraws(:, 1)));
put('nfiles', sum(record.MhDraws(:, 2)));
put('MaxNumberOfBytes', options_.MaxNumberOfBytes);
put('MAX_nruns', ceil(options_.MaxNumberOfBytes/(npar+2)/8));
% the options given to mcmc_diagnostics.m (before its own replacement of invalid values)
put('mh_drop', input.mh_drop);
put('taper_steps', input.taper_steps);
put('geweke_interval', input.geweke_interval);
put('raftery_lewis', input.rl);
put('raftery_lewis_qrs', input.qrs);
put('first_line', record.KeepedDraws.FirstLine);
put('first_mh_file', record.KeepedDraws.FirstMhFile);
arrays = add(arrays, 'ifac', record.InefficiencyFactorsPerBlock);   % nblck x npar
has_conv = isfield(oo_, 'convergence');
put('has_geweke', has_conv && isfield(oo_.convergence, 'geweke'));
put('has_raftery_lewis', has_conv && isfield(oo_.convergence, 'raftery_lewis') && isfield(oo_.convergence.raftery_lewis, 'M_burn'));
put('has_brooks_gelman', isappdata(0, 'DG_UDIAG'));
if has_conv && isfield(oo_.convergence, 'geweke')
    taper = input.taper_steps;
    for b = 1:nblck
        G = zeros(npar, 4 + 2*numel(taper) + 3*(numel(taper) + 1));
        for j = 1:npar
            s = oo_.convergence.geweke(b).(names{j});
            row = [s.posteriormean s.posteriorstd s.nse_iid s.rne_iid];
            for t = taper
                row = [row s.(sprintf('nse_taper_%u', t)) s.(sprintf('rne_taper_%u', t))]; %#ok<AGROW>
            end
            G(j, :) = [row s.pooled_mean s.pooled_nse s.prob_chi2_test];
        end
        % columns: mean, std, nse_iid, rne_iid, (nse_taper_k, rne_taper_k) per taper step, pooled_mean,
        % pooled_nse, prob_chi2_test (no taper, then each taper step)
        arrays = add(arrays, sprintf('geweke_%d', b), G);
    end
end
if has_conv && isfield(oo_.convergence, 'raftery_lewis') && isfield(oo_.convergence.raftery_lewis, 'M_burn')
    for b = 1:nblck
        r = oo_.convergence.raftery_lewis(b);
        assert(isequal(r.parameter_names, names));
        % columns: M_burn, N_prec, k_thin, k_ind, I_stat, N_total
        arrays = add(arrays, sprintf('raftery_lewis_%d', b), [r.M_burn r.N_prec r.k_thin r.k_ind r.I_stat r.N_total]);
        put(sprintf('raftery_lewis_N_min_%d', b), r.N_min);
    end
end
if isappdata(0, 'DG_UDIAG')
    U = getappdata(0, 'DG_UDIAG');
    arrays = add(arrays, 'xx', getappdata(0, 'DG_XX')');
    arrays = add(arrays, 'udiag', reshape(U, size(U, 1), []));   % lines x (6 npar): the 6 columns of parameter 1, then 2, ...
    arrays = add(arrays, 'mdiag', getappdata(0, 'DG_MDIAG'));
end
offset = 0;
bfid = fopen(fullfile(outdir, [tag '.f64']), 'w', 'ieee-le');
for a = 1:size(arrays, 1)
    A = arrays{a, 2};
    fprintf(fid, 'array,%s,%d,%d,%d\n', arrays{a, 1}, offset, size(A, 1), size(A, 2));
    fwrite(bfid, A(:), 'float64');
    offset = offset + numel(A);
end
fclose(bfid);
fclose(fid);
fprintf('make_fixtures: %s written\n', tag);
end

function arrays = add(arrays, aname, A)
arrays(end + 1, :) = {aname, double(A)};
end
