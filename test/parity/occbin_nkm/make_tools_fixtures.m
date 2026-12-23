% Fixtures for occbin_write_regimes and smoother2histval of MATLAB Dynare 7.2 on the NKM model (see
% README.md, "occbin_write_regimes" and "smoother2histval"). Run through run_matlab.sh make_tools_fixtures.
% Uses MATLAB Dynare 7.2 only; nothing is typed in.
%
% Writes (OUT_DIR):
%   fixtures_write_regimes_<case>.csv   content of the files written by occbin_write_regimes (read back from the file)
%   fixtures_histval_<case>.csv         variable,lag_position,value of M_.endo_histval / M_.exo_histval after smoother2histval
%   fixtures_histval_forecast.csv       occbin.forecast from the histval of period 42 (as NKM.mod does)
%   tools_checks.txt                    file names, formats, exceptions, M_/oo_ fields that changed
% Runs stock Dynare 7.2 (../_common/use_stock_dynare72.m: the .orig-72 copies of the locally patched files of the install,
% PORTING_STATUS.md, "Local patches in the Dynare 7.2 installs"); the status text goes into the header of each fixture.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
outdir = getenv('OUT_DIR');
L = @(varargin) smoother_lib(varargin{:});
t_total = tic;
stamp = sprintf('# Dynare %s, MATLAB %s, %s, %s\n# Dynare files: %s', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')), stock_status);
chk = {'# Checks of the occbin_write_regimes and smoother2histval fixtures. Written by make_tools_fixtures.m; do not edit.', stamp, ''};

%% 1. occbin_write_regimes
for c = {'nkm_pkf_smoother_write_regimes', 'nkm_solver_write_regimes'}
    mname = c{1};
    try
        r = L('run_model', mname);
    catch ME
        chk{end+1} = sprintf('%s: run failed: %s', mname, strtrim(strrep(ME.message, newline, ' '))); %#ok<AGROW>
        continue
    end
    chk{end+1} = sprintf('== %s: M_.fname = %s, M_.dname = %s', mname, r.M.fname, r.M.dname); %#ok<AGROW>
    chk{end+1} = sprintf('options_.occbin.write_regimes after the last call: type = %s, periods = %s, filename = %s', ...
        r.options.occbin.write_regimes.type, mat2str(r.options.occbin.write_regimes.periods), r.options.occbin.write_regimes.filename); %#ok<AGROW>
    files = [dir(fullfile(r.M.dname, 'Output', '*.xls*')); dir(fullfile(r.M.dname, '**', '*regimes*'))];
    [~, ia] = unique(strcat({files.folder}, {files.name}));
    files = files(sort(ia));
    for f = files'
        if f.isdir, continue, end
        full = fullfile(f.folder, f.name);
        rel = strrep(full, [pwd filesep], '');
        fid = fopen(full, 'r'); magic = fread(fid, 8, 'uint8')'; fclose(fid);
        chk{end+1} = sprintf('file %s: %d bytes, first bytes %s', rel, f.bytes, sprintf('%02X', magic)); %#ok<AGROW>
        try
            sh = sheetnames(full);
            chk{end+1} = sprintf('  sheets: %s', strjoin(string(sh), ', ')); %#ok<AGROW>
            T = readtable(full, 'Sheet', 'Regimes', 'TextType', 'string', 'VariableNamingRule', 'preserve');
            chk{end+1} = sprintf('  readtable: %d rows, columns %s', height(T), strjoin(string(T.Properties.VariableNames), ', ')); %#ok<AGROW>
            tag = regexprep(strrep(f.name, [mname '_'], ''), '\.xls.*$', '');
            tag = [regexprep(mname, '^nkm_|_write_regimes$', '') '_' tag];
            out = fullfile(outdir, ['fixtures_write_regimes_' tag '.csv']);
            fo = fopen(out, 'w');
            fprintf(fo, '# Content of %s written by occbin_write_regimes (model %s.mod), sheet Regimes, read back with readtable; the file is %s. Written by make_tools_fixtures.m; do not edit.\n%s\n', ...
                f.name, mname, f.folder(numel(pwd)+2:end), stamp);
            fprintf(fo, '%s\n', strjoin(string(T.Properties.VariableNames), ','));
            for i = 1:height(T)
                row = strings(1, width(T));
                for j = 1:width(T)
                    v = T{i, j};
                    if isnumeric(v), row(j) = sprintf('%.17g', v); else, row(j) = '"' + string(v) + '"'; end
                end
                fprintf(fo, '%s\n', strjoin(row, ','));
            end
            fclose(fo);
        catch ME
            chk{end+1} = sprintf('  could not read back: %s', strtrim(strrep(ME.message, newline, ' '))); %#ok<AGROW>
        end
    end
    if isempty(files), chk{end+1} = '  no regime file found under the model folder'; end %#ok<AGROW>
end

%% 2. smoother2histval
cases = {'nkm_pkf_smoother_histval', 'nkm_pkf_smoother_histval_last', 'nkm_pkf_smoother_histval_outfile', 'nkm_pkf_smoother_histval_invars'};
for c = cases
    mname = c{1};
    tag = strrep(mname, 'nkm_pkf_smoother_histval', 'histval');
    src = fileread([mname '.mod']);
    k = regexp(src, '^smoother2histval[^\n]*$', 'match', 'lineanchors');
    assert(numel(k) == 1);
    probe = sprintf('verbatim;\nMB_ = M_; OB_ = oo_; save(''histval_before.mat'', ''MB_'', ''OB_'');\nend;\n%s\nverbatim;\nMA_ = M_; OA_ = oo_; save(''histval_after.mat'', ''MA_'', ''OA_'');\nend;\n', k{1});
    fid = fopen([mname '_probe.mod'], 'w'); fprintf(fid, '%s', strrep(src, k{1}, probe)); fclose(fid);
    chk{end+1} = sprintf('== %s: %s', mname, k{1}); %#ok<AGROW>
    try
        r = L('run_model', [mname '_probe']);
    catch ME
        chk{end+1} = sprintf('  run failed: %s', strtrim(strrep(ME.message, newline, ' '))); %#ok<AGROW>
        continue
    end
    b = load('histval_before.mat'); a = load('histval_after.mat');
    chk = [chk, diff_struct('M_', b.MB_, a.MA_), diff_struct('oo_', b.OB_, a.OA_)]; %#ok<AGROW>
    M = a.MA_;
    out = fullfile(outdir, ['fixtures_' tag '.csv']);
    fo = fopen(out, 'w');
    fprintf(fo, '# M_.endo_histval and M_.exo_histval after %s (NKM, PKF smoother at NKM_mh_mode_saved). maximum_lag = %d, maximum_endo_lag = %d, orig_maximum_lag = %d. Written by make_tools_fixtures.m; do not edit.\n%s\n', k{1}, M.maximum_lag, M.maximum_endo_lag, M.orig_maximum_lag, stamp);
    fprintf(fo, 'field,variable,lag_position,value\n');
    for p = {'endo_histval', 'exo_histval'}
        h = M.(p{1}); nms = M.(strrep(p{1}, '_histval', '_names'));
        for i = 1:size(h, 1), for j = 1:size(h, 2), fprintf(fo, '%s,%s,%d,%.17g\n', p{1}, nms{i}, j, h(i, j)); end, end
    end
    fclose(fo);
    chk{end+1} = sprintf('  endo_histval size %s (before: %s), exo_histval size %s (before: %s)', mat2str(size(M.endo_histval)), mat2str(size(b.MB_.endo_histval)), mat2str(size(M.exo_histval)), mat2str(size(b.MB_.exo_histval))); %#ok<AGROW>
    if strcmp(mname, 'nkm_pkf_smoother_histval_outfile')
        fl = dir('nkm_histval_42*');
        for f = fl', chk{end+1} = sprintf('  outfile written: %s (%d bytes) in %s', f.name, f.bytes, strrep(f.folder, pwd, '.')); end %#ok<AGROW>
        for f = fl'
            if endsWith(f.name, '.mat')
                s = load(fullfile(f.folder, f.name));
                fn = fieldnames(s);
                chk{end+1} = sprintf('  %s holds: %s', f.name, strjoin(fn', ', ')); %#ok<AGROW>
                fo = fopen(fullfile(outdir, 'fixtures_histval_outfile_content.csv'), 'w');
                fprintf(fo, '# Content of nkm_histval_42.mat written by smoother2histval(period=42, outfile=nkm_histval_42) (a dseries saved as MAT file). Written by make_tools_fixtures.m; do not edit.\n%s\nvariable,row,value\n', stamp);
                nm = s.NAMES__; D = s.DATA__;
                chk{end+1} = sprintf('  dseries fields: FREQ__ = %d, INIT__ = %s, NAMES__ = %s, DATA__ size %s', s.FREQ__, mat2str(s.INIT__), strjoin(nm(:)', ' '), mat2str(size(D))); %#ok<AGROW>
                for i = 1:numel(nm), for t = 1:size(D, 1), fprintf(fo, '%s,%d,%.17g\n', nm{i}, t, D(t, i)); end, end
                fclose(fo);
            end
        end
    end
    if strcmp(mname, 'nkm_pkf_smoother_histval')
        % what a following occbin.forecast (NKM.mod) and perfect_foresight use
        try
            global M_ oo_ options_ %#ok<TLEV>
            [fc, ef] = occbin.forecast(options_, M_, oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state, 8);
            fo = fopen(fullfile(outdir, 'fixtures_histval_forecast.csv'), 'w');
            fprintf(fo, '# occbin.forecast(options_,M_,oo_.dr,oo_.steady_state,oo_.exo_steady_state,oo_.exo_det_steady_state,8) after smoother2histval(period=42), zero shocks (fields piecewise.Mean and linear.Mean of the forecast structure, as NKM.mod uses). error_flag = %d. Written by make_tools_fixtures.m; do not edit.\n%s\nkind,variable,period,value\n', ef(1), stamp);
            for kind = fieldnames(fc)'
                if isstruct(fc.(kind{1})) && isfield(fc.(kind{1}), 'Mean')
                    nm = fieldnames(fc.(kind{1}).Mean);
                    for i = 1:numel(nm), v = fc.(kind{1}).Mean.(nm{i}); for t = 1:numel(v), fprintf(fo, '%s,%s,%d,%.17g\n', kind{1}, nm{i}, t, v(t)); end, end
                end
            end
            fclose(fo);
            chk{end+1} = sprintf('  occbin.forecast after smoother2histval: error_flag %d, fields %s', ef(1), strjoin(fieldnames(fc)', ', ')); %#ok<AGROW>
        catch ME
            chk{end+1} = sprintf('  occbin.forecast failed: %s', strtrim(strrep(ME.message, newline, ' '))); %#ok<AGROW>
        end
    end
end

%% 3. what a following simulation uses
% (a) stoch_simul after smoother2histval(period=42): initial point of the simulation
chk{end+1} = '== stoch_simul(order=1, periods=20, drop=0) after smoother2histval(period=42) (nkm_pkf_smoother_histval_stoch_simul.mod)';
try
    r = L('run_model', 'nkm_pkf_smoother_histval_stoch_simul');
    E = r.oo.endo_simul;
    chk{end+1} = sprintf('  oo_.endo_simul size %s; M_.endo_histval size %s; oo_.steady_state size %s', mat2str(size(E)), mat2str(size(r.M.endo_histval)), mat2str(size(r.oo.steady_state))); %#ok<AGROW>
    % simult returns the simulated periods (without the initial condition); period 1 is the decision rule applied to the
    % initial condition M_.endo_histval and a first shock draw (oo_.exo_simul(1,:))
    ys = r.oo.dr.ys; dr = r.oo.dr;
    x0 = r.M.endo_histval(:,1) - ys;
    base_pred = dr.ys(dr.order_var) + dr.ghx * x0(dr.state_var);
    pred = base_pred + dr.ghu * transpose(r.oo.exo_simul(1, :));
    pred2 = base_pred + dr.ghu * transpose(r.oo.exo_simul(2, :));
    chk{end+1} = sprintf('  oo_.exo_simul size %s', mat2str(size(r.oo.exo_simul))); %#ok<AGROW>
    chk{end+1} = sprintf('  distance of oo_.endo_simul(:,1) to the steady state: %.3g; to M_.endo_histval: %.3g; to dr.ys + ghx*(histval-ys) + ghu*exo_simul(1,:): %.3g (with exo_simul(2,:): %.3g)', ...
        max(abs(E(:,1) - ys)), max(abs(E(:,1) - r.M.endo_histval(:,1))), max(abs(E(dr.order_var,1) - pred)), max(abs(E(dr.order_var,1) - pred2))); %#ok<AGROW>
catch ME
    chk{end+1} = sprintf('  failed: %s (in %s)', strtrim(strrep(ME.message, newline, ' ')), strjoin(arrayfun(@(q) sprintf('%s line %d', q.name, q.line), ME.stack(1:min(4, numel(ME.stack))), 'UniformOutput', false), '; ')); %#ok<AGROW>
end
% (b) perfect_foresight in a second file, with histval_file on the outfile of smoother2histval
chk{end+1} = '== two files: histval_file(filename=nkm_histval_42); perfect_foresight_setup(periods=20); perfect_foresight_solver (nkm_pf_histval_file.mod)';
try
    r = L('run_model', 'nkm_pf_histval_file');
    chk{end+1} = sprintf('  ran; deterministic_simulation.status = %d; endo_simul size %s; M_.endo_histval size %s', r.oo.deterministic_simulation.status, mat2str(size(r.oo.endo_simul)), mat2str(size(r.M.endo_histval))); %#ok<AGROW>
    fo = fopen(fullfile(outdir, 'fixtures_histval_perfect_foresight.csv'), 'w');
    fprintf(fo, '# oo_.endo_simul (levels; column 1 = the initial condition read by histval_file from nkm_histval_42.mat, columns 2 to 21 = periods 1 to 20) of perfect_foresight_solver in nkm_pf_histval_file.mod. Written by make_tools_fixtures.m; do not edit.\n%s\nvariable,column,value\n', stamp);
    E = r.oo.endo_simul;
    for i = 1:size(E, 1), for t = 1:size(E, 2), fprintf(fo, '%s,%d,%.17g\n', r.M.endo_names{i}, t, E(i, t)); end, end
    fclose(fo);
catch ME
    chk{end+1} = sprintf('  failed: %s', strtrim(strrep(ME.message, newline, ' '))); %#ok<AGROW>
end
chk{end+1} = '';
chk{end+1} = sprintf('Computing time of make_tools_fixtures: %.0f s', toc(t_total));
fid = fopen(fullfile(outdir, 'tools_checks.txt'), 'w'); fprintf(fid, '%s\n', strjoin(chk, newline)); fclose(fid);
fprintf('%s\n', strjoin(chk, newline));
fprintf('make_tools_fixtures: done\n');

function lines = diff_struct(prefix, a, b)
% names of the fields (recursively) that differ between two structs
lines = {};
fa = fieldnames(a); fb = fieldnames(b);
added = setdiff(fb, fa);
for q = 1:numel(added)
    lines{end+1} = sprintf('  %s.%s: new field after', prefix, added{q}); %#ok<AGROW>
end
removed = setdiff(fa, fb);
for q = 1:numel(removed)
    lines{end+1} = sprintf('  %s.%s: removed', prefix, removed{q}); %#ok<AGROW>
end
both = intersect(fa, fb);
for q = 1:numel(both)
    nm = both{q};
    va = a.(nm); vb = b.(nm);
    if isstruct(va) && isstruct(vb) && isscalar(va) && isscalar(vb)
        lines = [lines, diff_struct([prefix '.' nm], va, vb)]; %#ok<AGROW>
    elseif ~isequaln(va, vb)
        lines{end+1} = sprintf('  %s.%s: changed (size %s -> %s)', prefix, nm, mat2str(size(va)), mat2str(size(vb))); %#ok<AGROW>
    end
end
end
