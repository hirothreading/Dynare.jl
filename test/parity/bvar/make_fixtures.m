% MATLAB Dynare 7.2 reference fixtures for bvar_density, bvar_forecast and bvar_irf (README.md). Run through run_matlab.sh, in
% a temporary folder, on the stock Dynare 7.2 files; no expected value is typed in.
%
% Each case of cases.txt is a .mod file that runs with dynare(). Before every random command a line is added that sets the
% generator to the same state (rng(1, 'twister')), and one after it that stores the results and checks the draws: the
% generator must be in the state that randn(n,1) leaves, with n the number of draws that the command needs. So all the
% draws of every command are the first numbers of one sequence, draws.csv.
%
% Output (OUT_DIR), without header line (%.17g; matrices column by column):
%   fixtures.csv   case,command (its rank among the BVAR commands of the case),quantity,values
%   info.csv       case,failed (0 or 1),the error message
%   draws.csv      a number a line
stock = use_stock_dynare72();
outdir = getenv('OUT_DIR');
global BVAR_LOG
BVAR_LOG = struct('ndraws', 0, 'name', '', 'k', 0);
BVAR_LOG.fid = fopen(fullfile(outdir, 'fixtures.csv'), 'w');
% (kept in BVAR_LOG: the commands of a .mod file run in this workspace and set variables such as info)
BVAR_LOG.info = fopen(fullfile(outdir, 'info.csv'), 'w');
fx('header', BVAR_LOG.fid, 'Results of the BVAR commands: case,command,quantity,values.', 'make_fixtures.m', stock);
fx('header', BVAR_LOG.info, 'Errors of the BVAR commands: case,failed,message.', 'make_fixtures.m', stock);
for l = splitlines(fileread('cases.txt'))'
    if isempty(strtrim(l{1})) || startsWith(l{1}, '#'), continue, end
    c = strsplit(l{1}, '|');
    [name, model, varobs, commands] = deal(c{:});
    fid = fopen([name '.mod'], 'w');
    if strcmp(model, '-')
        v = strsplit(varobs);
        fprintf(fid, 'var %s;\nvarexo e;\nmodel;\n', varobs);
        for i = 1:numel(v), fprintf(fid, '%s = 0.5*%s(-1) + e;\n', v{i}, v{i}); end
        fprintf(fid, 'end;\nvarobs %s;\n', varobs);
    else
        fprintf(fid, '%s\n', fileread(model));
    end
    for s = strsplit(commands, ' / ')
        if startsWith(s{1}, 'bvar_')
            fprintf(fid, 'bvar_case(''before'');\n%s\nbvar_case(''after'', ''%s'');\n', s{1}, strrep(s{1}, '''', ''''''));
        else
            fprintf(fid, '%s\n', s{1});
        end
    end
    fclose(fid);
    fx('clear');
    global M_ oo_ options_ %#ok<REDEFGL>
    BVAR_LOG.name = name; BVAR_LOG.k = 0;
    fprintf('\n##### case %s\n', name);
    try
        dynare(name, 'noclearall', 'nolog');
        fprintf(BVAR_LOG.info, '%s,0,\n', name);
    catch ME
        fprintf('%s\n', ME.message);
        fprintf(BVAR_LOG.info, '%s,1,%s\n', name, strtrim(regexprep(ME.message, '[\s,]+', ' ')));
    end
    close all
end
rng(1, 'twister');
f = fopen(fullfile(outdir, 'draws.csv'), 'w');
fx('header', f, 'The draws of randn after rng(1, ''twister''), enough for every case.', 'make_fixtures.m', stock);
fprintf(f, '%.17g\n', randn(BVAR_LOG.ndraws, 1));
fclose(f); fclose(BVAR_LOG.info); fclose(BVAR_LOG.fid);
fprintf('make_fixtures: done\n');
