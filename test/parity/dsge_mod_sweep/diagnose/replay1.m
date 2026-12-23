% Diagnostic (see README.md): replay of matlab/stochastic_solver/dyn_first_order_solver.m (Dynare 7.2, task 0, QZ branch)
% after "dynare o1", dumping its intermediate objects (%.17g) into replay_o1/; checks that the replay
% gives oo_.dr.ghx, ghu bit for bit.
addpath(pwd);
evalin('base', 'dynare o1 noclearall nograph nolog');
M_ = evalin('base', 'M_'); oo_ = evalin('base', 'oo_'); options_ = evalin('base', 'options_');
dr = oo_.dr; ys = dr.ys;
exo_ss = [oo_.exo_steady_state; oo_.exo_det_steady_state];
g1 = feval([M_.fname '.dynamic_g1'], repmat(ys, 3, 1), exo_ss, M_.params, ys, ...
    M_.dynamic_g1_sparse_rowval, M_.dynamic_g1_sparse_colval, M_.dynamic_g1_sparse_colptr);
maximum_lag = M_.maximum_endo_lag; nfwrd = M_.nfwrd; nboth = M_.nboth; npred = M_.npred;
nstatic = M_.nstatic; ndynamic = M_.ndynamic; nspred = M_.nspred; nsfwrd = M_.nsfwrd;
exo_nbr = M_.exo_nbr; order_var = dr.order_var; nd = npred+nfwrd+2*nboth;
lli = M_.lead_lag_incidence; nz = nnz(lli);
lead_id = find(lli(maximum_lag+2,:)); lag_id = find(lli(1,:));
both_id = intersect(lead_id,lag_id); no_both_lag_id = setdiff(lag_id,both_id);
innovations_idx = nz+(1:exo_nbr);
index_c = nonzeros(lli(maximum_lag+1,:)); n_current = length(index_c);
index_s = npred+nboth+(1:nstatic); indexi_0 = npred+nboth;
npred0 = nnz(lli(maximum_lag+1,no_both_lag_id)); index_0m = indexi_0+nstatic+(1:npred0);
nfwrd0 = nnz(lli(maximum_lag+1,lead_id)); index_0p = indexi_0+nstatic+npred0+(1:nfwrd0);
index_m = 1:(npred+nboth); index_p = npred+nboth+n_current+(1:nfwrd+nboth);
row_indx_de_1 = 1:ndynamic; row_indx_de_2 = ndynamic+(1:nboth); row_indx = nstatic+row_indx_de_1;
index_d = [index_0m index_p]; llx = lli(:,order_var);
index_d1 = [find(llx(maximum_lag+1,nstatic+(1:npred))), npred+nboth+(1:nsfwrd) ];
index_d2 = npred+(1:nboth); index_e = [index_m index_0p];
index_e1 = [1:npred+nboth, npred+nboth+find(llx(maximum_lag+1,nstatic+npred+(1:nsfwrd)))];
index_e2 = npred+nboth+(1:nboth);
[~,cols_b] = find(lli(maximum_lag+1, order_var));
reorder = [order_var(nstatic+(1:nspred)); M_.endo_nbr+order_var(cols_b); 2*M_.endo_nbr+order_var(nstatic+npred+(1:nsfwrd)); 3*M_.endo_nbr+(1:exo_nbr)'];
jacobia = full(g1(:,reorder));
[Q, ~] = qr(jacobia(:,index_s)); aa = Q'*jacobia;
B(:,cols_b) = aa(:,index_c); C = aa(:,index_p); A = aa(:,index_m);
DD = zeros(ndynamic+nboth); EE = zeros(ndynamic+nboth);
DD(row_indx_de_1,index_d1) = aa(row_indx,index_d); DD(row_indx_de_2,index_d2) = eye(nboth);
EE(row_indx_de_1,index_e1) = -aa(row_indx,index_e); EE(row_indx_de_2,index_e2) = eye(nboth);
[ss, tt, w, sdim, eigval, info1] = mjdgges(EE, DD, options_.qz_criterium, options_.qz_zero_threshold);
indx_stable_root = 1: (nd - nsfwrd); indx_explosive_root = npred + nboth + 1:nd;
Z = w'; Z11 = Z(indx_stable_root, indx_stable_root); Z21 = Z(indx_explosive_root, indx_stable_root);
Z22 = Z(indx_explosive_root, indx_explosive_root);
[minus_gx,rc] = linsolve(Z22,Z21); gx = -minus_gx;
opts.UT = true; opts.TRANSA = true;
hx1 = linsolve(tt(indx_stable_root, indx_stable_root),Z11,opts)';
hx2 = linsolve(Z11,ss(indx_stable_root, indx_stable_root)')';
hx = hx1*hx2; k1 = 1:(npred+nboth); k2 = 1:(nfwrd+nboth);
ghx = [hx(k1,:); gx(k2(nboth+1:end),:)];
temp = - C(1:nstatic,:)*gx*hx; b(:,cols_b) = aa(:,index_c);
b10 = b(1:nstatic, 1:nstatic); b11 = b(1:nstatic, nstatic+1:end);
temp(:,index_m) = temp(:,index_m)-A(1:nstatic,:); temp = b10\(temp-b11*ghx);
ghx = [temp; ghx];
A_ = real([B(:,1:nstatic) C*gx+B(:,nstatic+1:nstatic+npred+nboth) B(:,nstatic+npred+nboth+1:end)]);
fu = Q' * jacobia(:,innovations_idx); ghu = - A_ \ fu;
fprintf('REPLAY ghx bitwise equal: %d, ghu: %d, max |diff| %.3e\n', isequal(ghx, dr.ghx), isequal(ghu, dr.ghu), max(abs(ghx(:)-dr.ghx(:))));
d = 'replay_o1'; if ~exist(d, 'dir'), mkdir(d); end
wm(fullfile(d,'g1.txt'), full(g1)); wm(fullfile(d,'jacobia.txt'), jacobia); wm(fullfile(d,'aa.txt'), aa);
wm(fullfile(d,'D.txt'), DD); wm(fullfile(d,'E.txt'), EE); wm(fullfile(d,'ss.txt'), ss); wm(fullfile(d,'tt.txt'), tt);
wm(fullfile(d,'w.txt'), w); wm(fullfile(d,'gx.txt'), gx); wm(fullfile(d,'hx.txt'), hx); wm(fullfile(d,'ghx.txt'), ghx); wm(fullfile(d,'ghu.txt'), ghu);
wm(fullfile(d,'reorder.txt'), reorder); wm(fullfile(d,'sizes.txt'), [nstatic npred nboth nfwrd ndynamic]);
fprintf('replay1: done\n');
function wm(file, A)
    fid = fopen(file, 'w'); A = full(double(A));
    for i = 1:size(A, 1)
        fprintf(fid, '%.17g', A(i, 1));
        if size(A, 2) > 1, fprintf(fid, ',%.17g', A(i, 2:end)); end
        fprintf(fid, '\n');
    end
    fclose(fid);
end
