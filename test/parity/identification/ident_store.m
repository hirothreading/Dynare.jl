function ident_store(name, M_)
% writes what the last identification command saved (make_fixtures.m)
global IDENT_OUT %#ok<GVMIS>
S = load(fullfile(M_.dname, 'identification', [M_.fname '_identif.mat']));
o = S.store_options_ident;
criteria = {'reducedform', 'dynamic', 'moments', 'spectrum', 'minimal'};
suffix = '';
if IDENT_OUT.pass == 2
    criteria = {'minimal'};
    suffix = '_fixed';
elseif isfield(S.ide_minimal_point, 'dMINIMAL') && size(S.ide_minimal_point.dMINIMAL, 2) < numel(S.ide_hess_point.params) + M_.nspred^2 + M_.exo_nbr^2
    IDENT_OUT.reduced{end+1} = name;
end
if IDENT_OUT.pass == 1
put(name, 'point', 'params', S.ide_hess_point.params);
put(name, 'point', 'analytic_derivation_mode', o.analytic_derivation_mode);
end
fields = {'cond', 'rank', 'ind0', 'indno', 'ino', 'Mco', 'Pco', 'jweak', 'jweak_pair', 'problpars'};
own = struct('reducedform', {{'REDUCEDFORM', 'ind_dREDUCEDFORM', 'dREDUCEDFORM'}}, 'dynamic', {{'DYNAMIC', 'ind_dDYNAMIC', 'dDYNAMIC'}}, ...
             'moments', {{'MOMENTS', 'ind_dMOMENTS', 'dMOMENTS', 'S', 'V', 'pars', 'cosndMOMENTS'}}, ...
             'spectrum', {{'ind_dSPECTRUM', 'dSPECTRUM', 'dSPECTRUM_NO_MEAN', 'tilda_dSPECTRUM'}}, 'minimal', {{'minimal_state_space', 'ind_dMINIMAL', 'dMINIMAL'}});
for c = criteria
    ide = S.(['ide_' c{1} '_point']);
    for f = [own.(c{1}) fields]
        if ~isfield(ide, f{1}), continue, end
        v = ide.(f{1});
        % the matrices of Smets and Wouters with the strength analysis: those of sw_prior_mean
        if startsWith(f{1}, 'd') && strcmp(name, 'sw_strength'), continue, end
        % the size of the file: dREDUCEDFORM of Smets and Wouters once
        if strcmp(f{1}, 'dREDUCEDFORM') && M_.endo_nbr > 30 && ~strcmp(name, 'sw_mode_0'), continue, end
        % the minimal system that is smaller than the solution (make_fixtures.m)
        if strcmp(c{1}, 'minimal') && (IDENT_OUT.pass == 2 || ismember(name, IDENT_OUT.reduced)) && ...
                ~ismember(f{1}, {'rank', 'ind0', 'ino', 'indno', 'jweak', 'jweak_pair', 'minimal_state_space', 'problpars'}), continue, end
        if iscell(v)
            for i = 1:size(v, 1), for j = 1:size(v, 2), put(name, [c{1} suffix], sprintf('%s:%d:%d', f{1}, i, j), double(v{i, j})); end, end
        else
            put(name, [c{1} suffix], f{1}, v);
        end
    end
    if IDENT_OUT.pass == 2
        put(name, 'minimal_fixed', 'singular_values', svd(ide.dMINIMAL));
        put(name, 'minimal_fixed', 'singular_values_par', svd(ide.dMINIMAL(:, 1:numel(S.ide_hess_point.params))));
    end
    % the matrix of the ranks (analysis.m)
    if ~isfield(ide, 'rank'), continue, end
    switch c{1}
        case 'spectrum', X = ide.tilda_dSPECTRUM;
        otherwise
            d = ['d' upper(c{1})];
            X = ide.(d)(ide.(['ind_' d]), :)./ide.(['norm_' d]);
    end
    X = full(X);
    s = [svd(X); zeros(max(0, size(X, 2)-size(X, 1)), 1); 0];
    tol = o.tol_rank;
    if ischar(tol), tol = max(size(X))*eps(norm(X)); end
    fprintf(IDENT_OUT.margins, '%s,%s,%d,%.3g,%.3g,%.3g,%.3g\n', name, [c{1} suffix], ide.rank, tol, s(1), s(max(1, ide.rank)), s(ide.rank+1));
end
end

function put(name, c, f, v)
global IDENT_OUT %#ok<GVMIS>
v = full(double(v));
i = find(v(:));
elements = '';
if ~isempty(i), elements = sprintf(',%d,%.15g', [i(:)'; reshape(v(i), 1, [])]); end
fprintf(IDENT_OUT.values, '%s,%s,%s,%d,%d%s\n', name, c, f, size(v, 1), size(v, 2), elements);
end
