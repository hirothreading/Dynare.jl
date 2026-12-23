% Diagnostic (see README.md): MATLAB's second and third derivatives of the dynamic model at the steady
% state after "dynare o3": writes dump_o3/g2.txt and g3.txt (rows: equation, variable indices, value, %.17g)
addpath(pwd);
evalin('base', 'dynare o3 noclearall nograph nolog');
M_ = evalin('base', 'M_'); oo_ = evalin('base', 'oo_');
ys = oo_.dr.ys; exo_ss = [oo_.exo_steady_state; oo_.exo_det_steady_state]; y = repmat(ys, 3, 1);
[g1, T_order, T] = feval([M_.fname '.dynamic_g1'], y, exo_ss, M_.params, ys, ...
    M_.dynamic_g1_sparse_rowval, M_.dynamic_g1_sparse_colval, M_.dynamic_g1_sparse_colptr);
[g2, T_order, T] = feval([M_.fname '.dynamic_g2'], y, exo_ss, M_.params, ys, T_order, T);
[g3, T_order, T] = feval([M_.fname '.dynamic_g3'], y, exo_ss, M_.params, ys, T_order, T);
w(fullfile('dump_o3', 'g2.txt'), [double(M_.dynamic_g2_sparse_indices) g2(:)]);
w(fullfile('dump_o3', 'g3.txt'), [double(M_.dynamic_g3_sparse_indices) g3(:)]);
fprintf('g23: done\n');
function w(file, A)
    fid = fopen(file, 'w');
    for i = 1:size(A, 1)
        fprintf(fid, '%.17g', A(i, 1)); fprintf(fid, ',%.17g', A(i, 2:end)); fprintf(fid, '\n');
    end
    fclose(fid);
end
