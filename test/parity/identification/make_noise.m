% How far MATLAB's own results move under the perturbation of the measured-noise criterion (../measured_noise.jl), for the values of test_identification.jl
% that are listed as ill conditioned (README.md). Run it through run_matlab.sh make_noise, on the machine of the fixtures. No value is typed in.
%
% make_fixtures.m runs 5 times on the cases of `cases` below: a base run, which must reproduce the committed fixtures, and 4 runs in which every parameter p of
% the model (M_.params) and every studied parameter is replaced by p*(1 + 1e-13*s) (1e-13*s for p = 0), s = +-1, when +identification/analysis.m starts (a copy
% of it in the current folder, with one added line). Signs: RandStream('mt19937ar', 'Seed', 20261222) at each call, 2*(rand(n, 4) > 0.5) - 1, a column per
% run, the parameters of the model first.
% noise.csv: case,criterion,field,i,move,...: the largest |perturbed - base| over the 4 runs, for the elements with 10*move above the plain tolerance of the test,
% 1e-9 times the largest element of the column (of the vector; 1 for a column of zeros).
stock = use_stock_dynare72();
global IDENT_NUDGE %#ok<GVMIS>
here = pwd;
outdir = getenv('OUT_DIR');
cases = {'kron_mode_m2', 'kron_mode_m1', 'kim2_prior_mean', 'kim2_strength', 'kim2_no_estimated', 'sw_prior_mean', 'sw_strength', 'nkm_prior_mean', 'nkm_mode_m1', ...
         'as2007_no_estimated', 'qt_prior_mean', 'qt_ar10', 'kron_mode_1', 'kron_mode_0', 'kron_prior_mean', 'kron_strength', 'sw_mode_0', 'brock_autocorr'};
fields = {'cond', 'MOMENTS', 'REDUCEDFORM', 'DYNAMIC', 'Mco', 'Pco', 'S', 'V', 'dMOMENTS', 'dSPECTRUM', 'dSPECTRUM_NO_MEAN', 'tilda_dSPECTRUM', 'dMINIMAL', 'dREDUCEDFORM', 'dDYNAMIC', 'cosndMOMENTS', 'singular_values', 'singular_values_par'};
src = fileread(fullfile(fileparts(which('dynare')), '+identification', 'analysis.m'));
anchor = 'if ~isempty(estim_params_)';
at = strfind(src, anchor);
assert(~isempty(at), 'make_noise: anchor not found');
if ~isfolder('+identification'), mkdir('+identification'); end
fid = fopen(fullfile('+identification', 'analysis.m'), 'w');
fwrite(fid, [src(1:at(1)-1) '[params, M_.params] = nudge_point(params, M_.params);' newline src(at(1):end)]);
fclose(fid);
setenv('ONLY', strjoin(cases, ','));
R = cell(1, 5);
for q = 0:4
    IDENT_NUDGE = q;
    folder = fullfile(here, sprintf('nudge%d', q));
    mkdir(folder);
    setenv('OUT_DIR', folder);
    f = fullfile('+identification', 'get_minimal_state_representation.m');   % the copy of the run before
    if isfile(f), delete(f); end
    clear functions
    rehash path
    assert(startsWith(which('identification.analysis'), here), 'the copy of identification.analysis is not used');
    run_fixtures();
    R{q+1} = read_rows(fullfile(folder, 'fixtures.csv'));
end
committed = read_rows(fullfile(here, 'fixtures.csv'));
fn = fopen(fullfile(outdir, 'noise.csv'), 'w');
fx('header', fn, 'Moves of MATLAB''s results when the parameters are multiplied by (1 + 1e-13 s), 4 runs, seed 20261222: case,criterion,field,i,move,...', 'make_noise.m', stock);
for key = keys(R{1})
    q = strsplit(key{1}, ',');
    base = R{1}(key{1});
    assert(isequaln(base, committed(key{1})), 'make_noise: %s: the base run is not the committed fixture', key{1});
    if ~ismember(q{3}, fields), continue, end
    move = zeros(size(base));
    for k = 2:5
        v = R{k}(key{1});
        if ~isequal(size(v), size(base)), move(:) = NaN; break, end
        if strcmp(q{3}, 'V'), v = v.*(1 - 2*(sum(v.*base, 1) < 0)); end   % the sign of a singular vector is arbitrary
        d = abs(v - base);
        d(isnan(v) & isnan(base)) = 0;
        move = max(move, d);
    end
    scale = max(abs(base), [], 1, 'omitnan');
    if size(base, 1) == 1, scale(:) = max(scale); end
    scale(scale == 0 | isnan(scale)) = 1;
    i = find(10*move > 1e-9*repmat(scale, size(base, 1), 1));
    if ~isempty(i), fprintf(fn, '%s%s\n', key{1}, sprintf(',%d,%.4g', [i(:)'; reshape(move(i), 1, [])])); end
end
fclose(fn);
fprintf('make_noise: done\n');

function run_fixtures()
make_fixtures;
end

function M = read_rows(file)
% key 'case,criterion,field' => matrix
M = containers.Map();
lines = strsplit(strtrim(fileread(file)), newline);
for k = 1:numel(lines)
    if startsWith(lines{k}, '#'), continue, end
    f = strsplit(lines{k}, ',');
    x = zeros(str2double(f{4}), str2double(f{5}));
    v = str2double(f(6:end));
    x(v(1:2:end)) = v(2:2:end);
    M(strjoin(f(1:3), ',')) = x;
end
end
