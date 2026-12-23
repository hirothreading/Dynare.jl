% Diagnostic (see README.md): does the first order of the k_order_perturbation MEX repeat? 6 calls of k_order_pert on the
% same dr/M_/options_ after one dynare run of o3; writes the max |diff| of ghx, ghu, ghxx, ghxxx vs call 1
addpath(pwd);
evalin('base', 'dynare o3 noclearall nograph nolog');
M_ = evalin('base', 'M_'); oo_ = evalin('base', 'oo_'); options_ = evalin('base', 'options_');
dr0 = oo_.dr;
f = {'ghx','ghu','ghxx','ghxu','ghxxx','ghxxu','ghxss'};
R = {};
for r = 1:6
    [dr, info] = k_order_pert(dr0, M_, options_);
    R{r} = dr;
end
for r = 2:6
    s = sprintf('call %d vs 1:', r);
    for k = 1:numel(f)
        a = R{r}.(f{k}); b = R{1}.(f{k});
        s = [s sprintf(' %s %.2e', f{k}, max(abs(a(:)-b(:))./max(1,abs(b(:)))))];
    end
    fprintf('%s\n', s);
end
fprintf('repeat3: done\n');
