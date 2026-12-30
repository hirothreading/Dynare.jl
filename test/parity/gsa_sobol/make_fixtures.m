% MATLAB Dynare 7.2 reference numbers of the Sobol sequence, the MEX qmc_sequence (README.md). Run through run_matlab.sh. No expected value is typed in.
% Output (OUT_DIR): points.csv    d,seed,n,next seed,<digest>,...: for n points from the point `seed` on in dimension d, a number for each dimension that shows
%                                 (nearly) any difference: weighted sums of the parts of the numbers times 2^53, modulo 2^53 (below; no sum reaches 2^64, where MATLAB saturates)
%                   values.csv    d,seed,type,n,extra,v,v,...  the numbers themselves, column by column (%.17g)
%                   timings.txt   not a fixture: median times of the MEX
outdir = getenv('OUT_DIR');
header = sprintf('# MATLAB %s, %s, Dynare %s; qmc_sequence of %s', version, computer, dynare_version(), regexprep(which('qmc_sequence'), '^.*/mex/', 'mex/'));
fid = fopen(fullfile(outdir, 'points.csv'), 'w'); fprintf(fid, '%s\n', header);
% every dimension is in the last case; the long ones reach the high direction numbers
for c = [1 1 5000; 2 0 4096; 9 1 200000; 31 7 3000; 36 1 2048; 100 65535 9000; 500 1 2048; 1000 123456 1500; 1111 1 20000; 1111 1048570 40]'
    clear qmc_sequence
    [a, s] = qmc_sequence(c(1), int64(c(2)), 0, c(3));
    b = uint64(a*2^53);
    assert(isequal(double(b)/2^53, a));
    % one digest for each dimension, in order
    k = uint64(mod((1:c(3))*2654435761, 2^20));
    dig = zeros(c(1), 1, 'uint64');
    for i = 1:c(1), dig(i) = mod(sum(mod(b(i, :), 2^20).*k, 'native') + sum(mod(bitshift(b(i, :), -20), 2^20).*k, 'native')*3 + sum(bitshift(b(i, :), -40), 'native')*7, 2^53); end
    fprintf(fid, '%d,%d,%d,%d', c(1), c(2), c(3), s); fprintf(fid, ',%d', dig); fprintf(fid, '\n');
end
fclose(fid);
fid = fopen(fullfile(outdir, 'values.csv'), 'w'); fprintf(fid, '%s\n', header);
L = [1 0 0; 0.5 2 0; -0.3 0.1 0.7];
cases = {3, 0, 0, 40, []; 5, 1, 0, 60, []; 2, 1, 0, 20, [0 2; -1 2]; 3, 1, 1, 200, []; 3, 0, 1, 5, []; 3, 5, 1, 50, L; 4, 1, 2, 50, []; 4, 3, 2, 20, pi; 1, 1, 1, 1000, []};
for k = 1:size(cases, 1)
    clear qmc_sequence
    [d, seed, type, n, extra] = cases{k, :};
    if isempty(extra), a = qmc_sequence(d, int64(seed), type, n); else, a = qmc_sequence(d, int64(seed), type, n, extra); end
    fprintf(fid, '%d,%d,%d,%d,%s', d, seed, type, n, strjoin(compose('%.17g', extra(:)'), ' ')); fprintf(fid, ',%.17g', a); fprintf(fid, '\n');
end
fclose(fid);
fid = fopen(fullfile(outdir, 'timings.txt'), 'w'); fprintf(fid, '%s\n', header);
for c = [5 2048; 36 2048; 100 20000; 1111 2048]'
    a = qmc_sequence(c(1), int64(1), 0, c(2))'; t = zeros(51, 1);
    for i = 1:51, tic; a = qmc_sequence(c(1), int64(1), 0, c(2))'; t(i) = toc; end
    fprintf(fid, 'd = %d, n = %d: %.4f ms\n', c(1), c(2), 1e3*median(t));
end
fclose(fid);
disp('make_fixtures: done')
