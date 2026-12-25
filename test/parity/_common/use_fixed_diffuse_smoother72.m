function status = use_fixed_diffuse_smoother72(varargin)
% Makes MATLAB run Dynare 7.2's diffuse smoothers with some of their bugs corrected, for the fixture scripts of the
% parity folders: Dynare.jl gives the right numbers there (the user's decision of 2026-12-25), and the corrected
% MATLAB is what they are compared with. Hand-written; no expected value is typed in here. Never writes under the
% install, and no copy of Dynare's files is in this repository: this file only quotes the lines that it replaces, from
%   matlab/kalman/missing_DiffuseKalmanSmootherH3_Z.m, matlab/kalman/missing_DiffuseKalmanSmootherH1_Z.m
%   (Dynare 7.2, Copyright (C) Dynare Team, GPL-3+).
%
%   status = use_fixed_diffuse_smoother72('h3_n1')
%       missing_DiffuseKalmanSmootherH3_Z.m (univariate; kalman_algo 4, OccBin, and kalman_algo 3 after code 420 or
%       421), one line: at an observation with Finf = 0 in a diffuse period N_1 is multiplied by L_i (stock: unchanged).
%       N_1 is the covariance of r1 and r0; r0 becomes Z_i'*v_i/Fstar_i + L_i'*r0 and r1 stays, so N_1 becomes N_1*L_i
%       (the univariate form of N1_{t-1} = T'*N1_t*L_t for Finf = 0, Durbin and Koopman (2012), section 5.3).
%   status = use_fixed_diffuse_smoother72('h1')
%       missing_DiffuseKalmanSmootherH1_Z.m (multivariate; kalman_algo 3), four corrections, all in the diffuse periods
%       with Finf = 0 or without observations (DK: Durbin and Koopman):
%       1. Finf = 0: the updated state atilde = a + Kstar*v is set, Kstar = Pstar*Z'*inv(Fstar) (DK (2012), eq. 5.13 with
%          5.15; stock: atilde stays 0, and the prediction a_{t+1} = T*atilde after the if block is 0 too);
%       2. Finf = 0: r0_{t-1} = Z'*inv(Fstar)*v + Lstar'*r0_t (DK (2003), eq. 14; stock: - Lstar'*r0_t);
%       3. Finf = 0: N2_{t-1} = T'*N2_t*T (DK (2003), eq. 14; stock: T'*N2_t*T');
%       4. no observations: r0_{t-1} = T'*r0_t and Nj_{t-1} = T'*Nj_t*T, j = 0, 1, 2 (the recursions with Z = 0, DK (2012),
%          section 4.10, as this file has them after the diffuse periods; stock: r0 and the Nj stay 0);
%       Not corrected, from reading only, no fixture depends on them: Finf = 0 and Fstar = 0 together (atilde stays 0 there
%       too); no observations (the k-step ahead predictions aK are not set and stay 0).
%   status = use_fixed_diffuse_smoother72('h1', 'h3_n1')
%       Both.
%   status = use_fixed_diffuse_smoother72('off')
%       Removes the corrected copies from the current folder (only files that this function wrote) and checks that
%       the installed files are the ones MATLAB will call.
%   Each call starts from the installed files: the sets named in it are corrected, no other.
%
% It reads the installed file, replaces each text by exact match (an error unless it is there exactly once), and writes
% the result under the same name into the current folder, which precedes every folder of the path; checked with which.
% Returns a text for a fixture header. Call it in a temporary folder, after use_stock_dynare72 (which puts the
% install's folders on the path).

names = {'missing_DiffuseKalmanSmootherH3_Z', 'missing_DiffuseKalmanSmootherH1_Z'};
mark = '% CORRECTED COPY written by use_fixed_diffuse_smoother72.m';
sets = varargin;
if isempty(sets), error('use_fixed_diffuse_smoother72: name a set (h3_n1, h1) or off'); end
if isequal(sets, {'off'}), sets = {}; end
dynare_m = which('dynare');
if isempty(dynare_m), error('use_fixed_diffuse_smoother72: dynare is not on the MATLAB path'); end
root = fileparts(dynare_m);                 % <install>/matlab
here = pwd;
install = canonical(fileparts(root));
if strncmp(canonical(here), install, numel(install))
    error('use_fixed_diffuse_smoother72: the current folder %s is inside the Dynare install; run in a temporary folder', here);
end
% start from the installed files
for k = 1:numel(names)
    f = fullfile(here, [names{k} '.m']);
    if isfile(f)
        if ~contains(fileread(f), mark), error('use_fixed_diffuse_smoother72: %s was not written by this function', f); end
        delete(f);
    end
end
texts = cell(1, numel(names));
what = {};
for s = 1:numel(sets)
    [k, edits, description] = corrections(sets{s});
    if isempty(texts{k}), texts{k} = fileread(fullfile(root, 'kalman', [names{k} '.m'])); end
    for e = 1:size(edits, 1)
        n = numel(strfind(texts{k}, edits{e, 1}));
        if n ~= 1
            error('use_fixed_diffuse_smoother72: a line to correct is %d times in %s.m, not once: %s', n, names{k}, strtrim(edits{e, 1}));
        end
        corrected = strrep(texts{k}, edits{e, 1}, edits{e, 2});
        % nothing else has changed
        assert(strcmp(strrep(corrected, edits{e, 2}, edits{e, 1}), texts{k}), 'use_fixed_diffuse_smoother72: ambiguous replacement');
        texts{k} = corrected;
    end
    what{end+1} = description; %#ok<AGROW>
end
for k = 1:numel(names)
    if isempty(texts{k}), continue, end
    f = fopen(fullfile(here, [names{k} '.m']), 'w');
    fwrite(f, [texts{k} newline mark newline]);
    fclose(f);
end
clear functions; %#ok<CLFUNC> forget the compiled versions, and re-read the folders
rehash path;
for k = 1:numel(names)
    expected = fullfile(root, 'kalman', [names{k} '.m']);
    if ~isempty(texts{k}), expected = fullfile(here, [names{k} '.m']); end
    if ~strcmp(canonical(which(names{k})), canonical(expected))
        error('use_fixed_diffuse_smoother72: MATLAB will call %s, not %s', which(names{k}), expected);
    end
end
if isempty(what)
    status = 'the installed diffuse smoothers';
else
    status = ['Dynare 7.2 with ' strjoin(what, ' and ') ' corrected (use_fixed_diffuse_smoother72.m)'];
end
end

function [k, edits, description] = corrections(set)
% the file (position in names), {text of Dynare 7.2, corrected text; ...} and a description
switch set
    case 'h3_n1'
        k = 1;
        description = 'the N_1 line of missing_DiffuseKalmanSmootherH3_Z.m';
        old = 'N_0(:,:,t)=Z(i,:)''/Fstar(i,t)*Z(i,:)+L_i''*N_0(:,:,t)*L_i;';
        edits = {old, [old ' N_1(:,:,t)=N_1(:,:,t)*L_i;']};
    case 'h1'
        k = 2;
        description = 'four lines of missing_DiffuseKalmanSmootherH1_Z.m (Finf = 0 or no observations)';
        a = 'T*(a(:,t)+Kstar(:,di,t)*v(di,t));';
        r1 = 'r1(:,t) = Linf(:,:,t)''*r1(:,t+1);';
        edits = {a, [a ' atilde(:,t) = a(:,t)+Kstar(:,di,t)*v(di,t);'];
                 '-Lstar(:,:,t)''*r0(:,t+1);', '+Lstar(:,:,t)''*r0(:,t+1);';
                 'N_2(:,:,t)=T''*N_2(:,:,t+1)*T'';', 'N_2(:,:,t)=T''*N_2(:,:,t+1)*T;';
                 r1, [r1 ' r0(:,t) = T''*r0(:,t+1); if state_uncertainty_flag, N(:,:,t) = T''*N(:,:,t+1)*T; ' ...
                      'N_1(:,:,t) = T''*N_1(:,:,t+1)*T; N_2(:,:,t) = T''*N_2(:,:,t+1)*T; end']};
    otherwise
        error('use_fixed_diffuse_smoother72: unknown set %s', set);
end
end

function c = canonical(p)
% the absolute path with symbolic links resolved (/private/tmp vs /tmp on macOS), as in use_stock_dynare72.m
c = p;
if isempty(p), return, end
try
    c = char(java.io.File(p).getCanonicalPath());
catch
    c = p;
end
end
