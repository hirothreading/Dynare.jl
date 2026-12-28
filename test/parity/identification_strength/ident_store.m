function ident_store(when, name, M_)
% before a command ('start'): empties the records and deletes the saved results; after it ('end'): keeps what is compared (make_fixtures.m)
global IDENT_OUT %#ok<GVMIS>
file = fullfile(M_.dname, 'identification', [M_.fname '_identif.mat']);
if strcmp(when, 'start')
    if isfile(file), delete(file); end
    IDENT_OUT.inputs = cell(0, 2); IDENT_OUT.sample = {}; IDENT_OUT.mcf = cell(0, 4); IDENT_OUT.figures = {}; IDENT_OUT.record_normals = false; IDENT_OUT.fallback = {};
    IDENT_OUT.values = cell(0, 3); IDENT_OUT.margins = cell(0, 3);
    return
end
S = load(file);
o = S.store_options_ident;
add('point', 'params', S.ide_hess_point.params);
add('point', 'analytic_derivation_mode', o.analytic_derivation_mode);
analysis('', S.ide_hess_point, S.ide_moments_point, S.ide_reducedform_point, S.ide_dynamic_point, S.ide_spectrum_point, S.ide_minimal_point, o);
if isfield(S, 'pdraws')
    add('mc', 'pdraws', S.pdraws);
    parts = {'dynamic', S.IDE_DYNAMIC};
    if isfield(S, 'IDE_MOMENTS'), parts = [parts; {'moments', S.IDE_MOMENTS}]; end
    if isfield(S, 'IDE_REDUCEDFORM'), parts = [parts; {'reducedform', S.IDE_REDUCEDFORM}]; end
    if isstruct(IDENT_OUT.sample{1}), parts = [parts; {'spectrum', IDENT_OUT.sample{1}}]; end
    if isstruct(IDENT_OUT.sample{2}), parts = [parts; {'minimal', IDENT_OUT.sample{2}}]; end
    for k = 1:size(parts, 1)
        for f = setdiff(fieldnames(parts{k, 2})', {'V'}), add(['mc_' parts{k, 1}], f{1}, parts{k, 2}.(f{1})); end
    end
    for f = {'STO_DYNAMIC', 'STO_MOMENTS', 'STO_REDUCEDFORM'}
        % the standard deviations over the draws
        if isfield(S, f{1}), add(['mc_' lower(f{1}(5:end))], 'std', std(S.(f{1}), 0, 2)); end
    end
    for k = 1:size(IDENT_OUT.mcf, 1)
        n = IDENT_OUT.mcf{k, 1};
        add(n, 'pvalue', IDENT_OUT.mcf{k, 2}); add(n, 'statistic', IDENT_OUT.mcf{k, 3}); add(n, 'selected', IDENT_OUT.mcf{k, 4});
    end
    for q = {'max', 'min'}
        if ~isfield(S, ['ide_hess_' q{1}]), continue, end
        g = @(x) S.(['ide_' x '_' q{1}]);
        add(q{1}, 'draw', S.(['j' q{1}]));
        analysis([q{1} '_'], g('hess'), g('moments'), g('reducedform'), g('dynamic'), g('spectrum'), g('minimal'), o);
    end
    if isfield(S, 'jcrit')
        add('def', 'draws', S.jcrit);
        for j = 1:numel(S.jcrit)
            analysis(sprintf('def%d_', j), S.ide_hess_(j), S.ide_moments_(j), S.ide_reducedform_(j), S.ide_dynamic_(j), S.ide_spectrum_(j), S.ide_minimal_(j), o);
        end
    end
end
IDENT_OUT.done{end+1} = name;
for f = {'inputs', 'values', 'figures', 'margins', 'fallback'}, IDENT_OUT.results.(name).(f{1}) = IDENT_OUT.(f{1}); end
end

function analysis(prefix, hess, moments, reducedform, dynamic, spectrum, minimal, o)
% the strength and the checks of one point; the Jacobians themselves are compared in ../identification
global IDENT_OUT %#ok<GVMIS>
checks = {'cond', 'rank', 'ind0', 'indno', 'ino', 'Mco', 'jweak', 'jweak_pair'};
keep(prefix, 'hess', hess, [checks {'AHess', 'Pco', 'ide_strength_dMOMENTS', 'ide_strength_dMOMENTS_prior', 'deltaM', 'deltaM_prior', 'sensitivity_zero_pos', 'identified_parameter_indices', 'flag_score'}]);
keep(prefix, 'moments', moments, [checks {'ind_dMOMENTS', 'si_dMOMENTSnorm'}]);
keep(prefix, 'reducedform', reducedform, [checks {'ind_dREDUCEDFORM', 'si_dREDUCEDFORMnorm', 'Pco'}]);
keep(prefix, 'dynamic', dynamic, [checks {'ind_dDYNAMIC', 'si_dDYNAMICnorm', 'Pco'}]);
keep(prefix, 'spectrum', spectrum, {'rank', 'ino', 'ind0'});
keep(prefix, 'minimal', minimal, {'rank', 'ino', 'ind0', 'minimal_state_space'});
margin(prefix, 'reducedform', 'dREDUCEDFORM', reducedform, o);
margin(prefix, 'dynamic', 'dDYNAMIC', dynamic, o);
margin(prefix, 'moments', 'dMOMENTS', moments, o);
if ~isfield(hess, 'AHess'), return, end
% the information matrix: eigenvalues, the singular values of the matrix and of the normalized one around their ranks (tolerance of rank()) and around the rank of the checks
H = hess.AHess;
d = sqrt(diag(H));
N = H./(d*d');
e = sort(real(eig(H)));
IDENT_OUT.margins(end+1, :) = {[prefix 'hess'], 'smallest_and_largest_eigenvalue', [e(1) e(end)]};
for q = {'matrix', H; 'normalized', N}'
    X = q{2};
    if any(isnan(X(:))), continue, end
    s = [svd(X); 0];
    n = rank(X);
    IDENT_OUT.margins(end+1, :) = {[prefix 'hess'], ['rank_' q{1}], [n max(size(X))*eps(norm(X)) s(1) s(max(1, n)) s(n+1)]};
    if isnumeric(o.tol_rank), n = sum(s > o.tol_rank); IDENT_OUT.margins(end+1, :) = {[prefix 'hess'], ['rank_of_checks_' q{1}], [n o.tol_rank s(1) s(max(1, n)) s(n+1)]}; end
end
end

function margin(prefix, part, d, ide, o)
% the singular values of the matrix of the rank on both sides of it
global IDENT_OUT %#ok<GVMIS>
if ~isfield(ide, 'rank') || ~isfield(ide, d), return, end
X = full(ide.(d)(ide.(['ind_' d]), :)./ide.(['norm_' d]));
if isempty(X), return, end
s = [svd(X); zeros(max(0, size(X, 2)-size(X, 1)), 1); 0];
tol = o.tol_rank;
if ischar(tol), tol = max(size(X))*eps(norm(X)); end
IDENT_OUT.margins(end+1, :) = {[prefix part], 'rank', [ide.rank tol s(1) s(max(1, ide.rank)) s(ide.rank+1)]};
end

function keep(prefix, part, ide, fields)
for f = fields
    if isfield(ide, f{1}), add([prefix part], f{1}, ide.(f{1})); end
end
end

function add(part, field, v)
global IDENT_OUT %#ok<GVMIS>
if iscell(v), return, end
if ndims(v) == 3, v = reshape(v, size(v, 1), []); end
IDENT_OUT.values(end+1, :) = {part, field, v};
end
