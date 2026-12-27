% MATLAB Dynare 7.2 reference fixtures for the solver of discretionary_policy alone (README.md): discretionary_policy_engine.m
% called on random problems. Run through run_matlab.sh make_engine_fixtures, in a temporary folder, on the stock Dynare 7.2 files.
% No expected value is typed in here.
%
% Output (OUT_DIR): engine.csv, ragged rows without header: case,object,rows,columns,values (%.17g, column by column):
%   inputs AAlag, AA0, AAlead, BB, bigw, instr_id, beta, maxit, tol, qz_criterium, H00; outputs H, G, retcode, or
%   case,message,<text> when the engine stops.
stock = use_stock_dynare72();
fid = fopen(fullfile(getenv('OUT_DIR'), 'engine.csv'), 'w');
fx('header', fid, 'Random problems solved by discretionary_policy_engine.m, ragged rows without header: case,object,rows,columns,values.', 'make_engine_fixtures.m', stock);
rng(20261227, 'twister');
% kinds of problems, number of each
kinds = {'plain', 24; 'nolag', 8; 'explosive', 24; 'accepted', 12; 'warm', 8; 'maxit', 4; 'singular', 6; 'nan', 3; 'inf', 3; 'loose', 6};
for k = 1:size(kinds, 1)
    kind = kinds{k, 1};
    for c = 1:kinds{k, 2}
        ne = randi(4); ni = randi(3); nx = randi(2); n = ne + ni;
        instr_id = randperm(n, ni)';
        y = setdiff(1:n, instr_id);
        s = 0.4;
        if ismember(kind, {'explosive', 'accepted'}), s = 1.2; end
        AAlag = s*randn(ne, n);
        if ne == 1 && ni > 1, AAlag(:, instr_id(2:end)) = 0; end   % one equation: only the first instrument can have a lag (DYNARE_BUGS.md 324)
        if strcmp(kind, 'nolag'), AAlag(:, instr_id) = 0; end
        AA0 = 0.3*randn(ne, n); AA0(:, y) = AA0(:, y) + eye(ne);
        AAlead = 0.3*randn(ne, n);
        BB = randn(ne, nx);
        R = randn(n); bigw = R'*R/n; 
        beta = 0.9 + 0.1*rand;
        maxit = 3000; tol = 1e-12; qz_criterium = 1.000001; H00 = [];
        switch kind
            case 'accepted', qz_criterium = 3;
            case 'warm', H00 = 0.3*randn(n);
            case 'maxit', maxit = 3;
            case 'singular', AA0(:, y(1)) = 0; AAlead(:, y(1)) = 0; AAlag(:, y(1)) = 0;
            case 'nan', AA0(1, y(1)) = NaN;
            case 'inf', bigw(y(1), y(1)) = Inf;
            case 'loose', tol = 1e-3;
        end
        name = sprintf('%s_%d', kind, c);
        in = {'AAlag', AAlag; 'AA0', AA0; 'AAlead', AAlead; 'BB', BB; 'bigw', bigw; 'instr_id', instr_id; 'beta', beta; ...
              'maxit', maxit; 'tol', tol; 'qz_criterium', qz_criterium; 'H00', H00};
        for i = 1:size(in, 1), rowm(name, in{i, 1}, in{i, 2}, fid); end
        w = warning('off', 'all');
        try
            [H, G, retcode] = discretionary_policy_engine(AAlag, AA0, AAlead, BB, bigw, instr_id, beta, maxit, tol, qz_criterium, H00);
            rowm(name, 'retcode', retcode, fid);
            rowm(name, 'H', H, fid);
            rowm(name, 'G', G, fid);
        catch ME
            fprintf(fid, '%s,message,%s\n', name, strtrim(regexprep(ME.message, '[\s,]+', ' ')));
        end
        warning(w);
    end
end
fclose(fid);
fprintf('make_engine_fixtures: done\n');

function rowm(name, object, value, fid)
    fx('row', fid, sprintf('%s,%s,%d,%d', name, object, size(value, 1), size(value, 2)), value);
end
