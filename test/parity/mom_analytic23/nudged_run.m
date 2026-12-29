function nudged_run()
% Puts a copy of +mom/run.m that calls nudge_start.m (../gmm_smm) into the current folder, for make_noise.m and make_behaviour_noise.m. Before the first MEX file runs (corrected_moments.m).
src = fileread(fullfile(fileparts(which('dynare')), '+mom', 'run.m'));
anchor = 'estim_params_ = get_matrix_entries_for_psd_check(M_,estim_params_);';
assert(numel(strfind(src, anchor)) == 1, 'nudged_run: anchor not found in +mom/run.m');
if ~isfolder('+mom'), mkdir('+mom'); end
fid = fopen(fullfile('+mom', 'run.m'), 'w');
fwrite(fid, strrep(src, anchor, ['[M_.params, xparam0] = nudge_start(M_.params, xparam0);' newline anchor]));
fclose(fid);
clear functions
rehash
assert(startsWith(which('mom.run'), pwd), 'the copy of mom.run is not used');
end
