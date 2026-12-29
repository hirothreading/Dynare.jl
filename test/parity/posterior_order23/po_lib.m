function varargout = po_lib(fn, varargin)
% What make_fixtures.m, make_noise.m and make_behaviour.m share. No expected value is typed in here.
switch fn
    case 'cases'
        c = {};
        for l = splitlines(fileread(varargin{1}))'
            s = strtrim(l{1});
            if isempty(s) || s(1) == '#', continue, end
            c(end+1, :) = strtrim(strsplit(s, '|')); %#ok<AGROW>
        end
        varargout{1} = c;
    case 'write'
        [name, model, define, before, verbatim, opt, variables] = varargin{:};
        blank = @(s) regexprep(s, '^-$', '');
        switch model
            case 'nkm', data = 'datafile=''nkm_data.csv'', nobs=40';
            case 'sw', data = 'datafile=''usmodel_data.csv'', first_obs=71, nobs=20';
            case 'dsge', data = 'datafile=''dsge_data.csv'', nobs=30';
            case {'small', 'unit_root'}, data = 'datafile=''small_data.csv''';
        end
        fid = fopen([name '.mod'], 'w');
        if ~strcmp(define, '-'), fprintf(fid, '@#define %s\n', define); end
        fprintf(fid, ['@#include "%s.inc"\n%s\nverbatim;\noptions_.parallel_info.use_pct.estimation.sampler = false;\n%s\nend;\n' ...
                      'estimation(%s, %s, plot_priors=0) %s;\n'], model, blank(before), blank(verbatim), opt, data, blank(variables));
        fclose(fid);
    case 'record'
        % copies of get_posterior_subsample.m and irf.m that record their random numbers; with PO_REPLAY, a structure (make_noise.m), they take the draws and the numbers from it
        root = fileparts(which('dynare'));
        po_lib('copy', fullfile(root, 'estimation', 'get_posterior_subsample.m'), ...
               sprintf('        ChainNumber = ceil(rand*options_.mh_nblck);\n        DrawNumber  = ceil(rand*NumberOfDraws);'), ...
               sprintf(['        u1_ = rand; u2_ = rand;\n        global PO_SUBU PO_SUBDRAWS\n        PO_SUBU(end+1, :) = [numel(PO_SUBDRAWS)+1 iter u1_ u2_];\n' ...
                        '        ChainNumber = ceil(u1_*options_.mh_nblck);\n        DrawNumber  = ceil(u2_*NumberOfDraws);']), ...
               sprintf('        old_mhblck = mhblck;\n    end'), ...
               sprintf(['        old_mhblck = mhblck;\n    end\n    global PO_SUBDRAWS PO_REPLAY\n' ...
                        '    if isstruct(PO_REPLAY), pdraws = PO_REPLAY.draws; else, PO_SUBDRAWS{end+1} = pdraws; end']));
        po_lib('copy', fullfile(root, 'stochastic_solver', 'irf.m'), 'ex1(:,i_exo_var) = randn(long+drop,nxs)*chol_S;', ...
               sprintf(['global PO_NORMALS PO_REPLAY\n        if isstruct(PO_REPLAY)\n            PO_REPLAY.position = PO_REPLAY.position + 1;\n' ...
                        '            z_ = reshape(double(PO_REPLAY.normals{PO_REPLAY.position})/1e6, long+drop, nxs);\n        else\n' ...
                        '            z_ = round(1e6*randn(long+drop,nxs))/1e6;\n            PO_NORMALS{end+1} = int32(round(1e6*z_(:)));\n        end\n        ex1(:,i_exo_var) = z_*chol_S;']));
        clear functions; rehash
        for f = {'get_posterior_subsample', 'irf'}, assert(startsWith(which(f{1}), pwd), 'the copy of %s is not used', f{1}); end
    case 'copy'
        % a copy of a function of Dynare in the current folder, which MATLAB takes instead, with the text varargin{2} in the place of varargin{1}, ...
        original = varargin{1};
        src = fileread(original);
        for k = 2:2:numel(varargin)
            assert(numel(strfind(src, varargin{k})) == 1, 'anchor %d not found once in %s', k/2, original);
            src = strrep(src, varargin{k}, varargin{k+1});
        end
        [~, name] = fileparts(original);
        fid = fopen([name '.m'], 'w'); fwrite(fid, src); fclose(fid);
    otherwise, error('po_lib: unknown function %s', fn);
end
end
