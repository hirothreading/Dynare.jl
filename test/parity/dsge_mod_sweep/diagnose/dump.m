% Diagnostic dump (see README.md): for each case of env CASES (e.g. "o1,o3") in the current folder, run
% dynare and write at full precision (%.17g) into dump_<case>/: params, ys, g1 (dense Jacobian at ys,
% 3n+nx columns as stochastic_solvers.m builds it), ghx, ghu, order_var, static residual at ys, and the
% higher-order fields when present.
addpath(pwd);
cases = strsplit(getenv('CASES'), ',');
for k = 1:numel(cases)
    cs = cases{k};
    evalin('base', sprintf('dynare %s noclearall nograph nolog', cs));
    M_ = evalin('base', 'M_'); oo_ = evalin('base', 'oo_'); options_ = evalin('base', 'options_');
    d = ['dump_' cs]; if ~exist(d, 'dir'), mkdir(d); end
    ys = oo_.dr.ys;
    exo_ss = [oo_.exo_steady_state; oo_.exo_det_steady_state];
    [g1, T_order, T] = feval([M_.fname '.dynamic_g1'], repmat(ys, 3, 1), exo_ss, M_.params, ys, ...
        M_.dynamic_g1_sparse_rowval, M_.dynamic_g1_sparse_colval, M_.dynamic_g1_sparse_colptr);
    wm(fullfile(d, 'params.txt'), M_.params);
    wm(fullfile(d, 'ys.txt'), ys);
    wm(fullfile(d, 'g1.txt'), full(g1));
    wm(fullfile(d, 'order_var.txt'), oo_.dr.order_var);
    r = feval([M_.fname '.static_resid'], ys, exo_ss, M_.params);
    wm(fullfile(d, 'static_resid.txt'), r);
    rd = feval([M_.fname '.dynamic_resid'], repmat(ys, 3, 1), exo_ss, M_.params, ys);
    wm(fullfile(d, 'dynamic_resid.txt'), rd);
    fields = {'ghx', 'ghu', 'ghxx', 'ghxu', 'ghuu', 'ghs2', 'ghxxx', 'ghxxu', 'ghxuu', 'ghuuu', 'ghxss', 'ghuss'};
    for f = 1:numel(fields)
        if isfield(oo_.dr, fields{f}) && ~isempty(oo_.dr.(fields{f}))
            wm(fullfile(d, [fields{f} '.txt']), oo_.dr.(fields{f}));
        end
    end
    if isfield(oo_.dr, 'eigval'), wm(fullfile(d, 'eigval_abs.txt'), abs(oo_.dr.eigval)); end
    fprintf('DUMPED %s\n', cs);
end
fprintf('dump: done\n');

function wm(file, A)
    fid = fopen(file, 'w');
    A = full(double(A));
    for i = 1:size(A, 1)
        fprintf(fid, '%.17g', A(i, 1));
        if size(A, 2) > 1, fprintf(fid, ',%.17g', A(i, 2:end)); end
        fprintf(fid, '\n');
    end
    fclose(fid);
end
