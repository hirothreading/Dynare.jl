function ident_store23(when, name, M_)
% before a command ('start'): empties the records of ident_record.m and deletes the saved results; after it ('end'): keeps what is compared (make_fixtures.m)
global IDENT_OUT %#ok<GVMIS>
file = fullfile(M_.dname, 'identification', [M_.fname '_identif.mat']);
if strcmp(when, 'start')
    if isfile(file), delete(file); end
    IDENT_OUT.inputs = cell(0, 2); IDENT_OUT.sample = {}; IDENT_OUT.mcf = cell(0, 4); IDENT_OUT.figures = {}; IDENT_OUT.record_normals = false; IDENT_OUT.fallback = {}; IDENT_OUT.margins = cell(0, 3);
    return
end
S = load(file);
o = S.store_options_ident;
R = struct('params', S.ide_hess_point.params, 'mode', o.analytic_derivation_mode, 'margins', zeros(0, 5));
own = struct('reducedform', {{'REDUCEDFORM', 'ind_dREDUCEDFORM', 'dREDUCEDFORM'}}, 'dynamic', {{'DYNAMIC', 'ind_dDYNAMIC', 'dDYNAMIC'}}, 'moments', {{'MOMENTS', 'ind_dMOMENTS', 'dMOMENTS', 'pars', 'cosndMOMENTS', 'si_dMOMENTSnorm'}}, ...
             'spectrum', {{'ind_dSPECTRUM', 'dSPECTRUM', 'dSPECTRUM_NO_MEAN'}}, 'minimal', {{'minimal_state_space', 'ind_dMINIMAL', 'dMINIMAL'}}, ...
             'hess', {{'AHess', 'ide_strength_dMOMENTS', 'ide_strength_dMOMENTS_prior', 'deltaM', 'flag_score'}});
checks = {'cond', 'rank', 'ind0', 'indno', 'ino', 'Mco', 'Pco', 'jweak', 'jweak_pair', 'problpars'};
list = fieldnames(own)';
for k = 1:numel(list)
    c = list{k};
    ide = S.(['ide_' c '_point']);
    for f = [own.(c) checks]
        if isfield(ide, f{1}), R.(c).(f{1}) = ide.(f{1}); end
    end
    if ~isfield(ide, 'rank') || strcmp(c, 'hess'), continue, end
    % the singular values of the matrix of the rank on both sides of it, and the tolerance
    d = ['d' upper(c)];
    if strcmp(c, 'spectrum'), X = ide.tilda_dSPECTRUM; else, X = ide.(d)(ide.(['ind_' d]), :)./ide.(['norm_' d]); end
    s = [svd(full(X)); zeros(max(0, size(X, 2)-size(X, 1)), 1); 0];
    tol = o.tol_rank;
    if ischar(tol), tol = max(size(X))*eps(norm(full(X))); end
    % the row of a Jacobian closest to the limit tol_deriv: how far the choice of the rows is from a decision by rounding
    r = full(max(abs(ide.(d)), [], 2)); r = r(r > 0);
    R.margins(end+1, :) = [ide.rank tol s(1) s(max(1, ide.rank)) s(ide.rank+1)];
    R.rows_margin.(c) = [max([0; r(r <= o.tol_deriv)]) min([Inf; r(r > o.tol_deriv)]) o.tol_deriv];
    R.margin_names{size(R.margins, 1)} = c;
end
if isfield(S.ide_minimal_point, 'dMINIMAL')
    % a minimal system with fewer states than the solution: an arbitrary basis, so only the singular values of its Jacobian
    n = numel(R.params);
    R.reduced_minimal = size(S.ide_minimal_point.dMINIMAL, 2) < n + M_.nspred^2 + M_.exo_nbr^2;
    if R.reduced_minimal
        R.minimal.singular_values = svd(S.ide_minimal_point.dMINIMAL);
        R.minimal = rmfield(R.minimal, intersect(fieldnames(R.minimal), {'dMINIMAL', 'cond', 'Mco', 'Pco'}));
    end
end
if isfield(S, 'pdraws')
    R.sample.pdraws = S.pdraws;
    parts = {'moments', 'IDE_MOMENTS'; 'reducedform', 'IDE_REDUCEDFORM'; 'dynamic', 'IDE_DYNAMIC'};
    for k = 1:3, for f = {'rank', 'ino', 'cond', 'ind0', 'S'}, if isfield(S.(parts{k, 2}), f{1}), R.sample.(parts{k, 1}).(f{1}) = S.(parts{k, 2}).(f{1}); end, end, end
    for k = 1:2, x = IDENT_OUT.sample{k}; names = {'spectrum', 'minimal'}; for f = {'rank', 'ino', 'minimal_state_space'}, if isfield(x, f{1}), R.sample.(names{k}).(f{1}) = x.(f{1}); end, end, end
end
R.inputs = IDENT_OUT.inputs;
IDENT_OUT.results.(name) = R;
IDENT_OUT.done{end+1} = name;
end
