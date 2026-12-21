% Decision-rule fixtures of the DSGE_mod sweep (README.md) for ONE model: runs every o<K>.mod of the
% current folder (copied there by run_matlab.sh from models/<id>/) with MATLAB Dynare and writes
% $OUT_DIR/<id>.csv. Uses Dynare's own results only; no value is typed in here.
%
% Environment: MODEL (the id, = folder name under models/), OUT_DIR (where the fixture goes).
%
% Fixture rows (case = o1, o2, o3): `case,status,<ok | error message>`, `case,seconds,,t`,
% `case,order,,options_.order after the run` (MATLAB solves at order 1 when the Hessian is zero),
% `case,endo_names,,names...` (declaration order), `case,order_var,,...`, `case,state_var,,...` (order_var(nstatic + (1:nspred))),
% `case,ys,,...` (oo_.dr.ys, declaration order), and for each decision-rule field F of oo_.dr
% (ghx ghu ghxx ghxu ghuu ghs2 ghxxx ghxxu ghxuu ghuuu ghxss ghuss): `case,F,dims,rows,cols`,
% `case,F,stride,s`, `case,F,values,...` = F(1:s:end) in MATLAB's column-major order (all entries
% when numel(F) <= CAP, otherwise every s-th, s = ceil(numel/CAP)), `case,F,summary,sum,sumabs,maxabs`
% over all entries.

addpath(pwd);
model = getenv('MODEL');
outdir = getenv('OUT_DIR');
assert(~isempty(model) && ~isempty(outdir), 'MODEL and OUT_DIR must be set');
CAP = 2000;
fields = {'ghx', 'ghu', 'ghxx', 'ghxu', 'ghuu', 'ghs2', 'ghxxx', 'ghxxu', 'ghxuu', 'ghuuu', 'ghxss', 'ghuss'};
mods = dir('o*.mod');
names = sort({mods.name});
% written in place: run_matlab.sh accepts the file only when this script's last line is in the log
outfile = fullfile(outdir, [model '.csv']);
fid = fopen(outfile, 'w');
fx('header', fid, sprintf('%s: steady state and decision rules of stoch_simul(order=K, irf=0, periods=0, nograph, nomoments, noprint) on the reduced copy models/%s (see README.md for the row format)', model, model), 'make_fixtures.m');
fprintf(fid, 'case,field,kind,values\n');
for k = 1:numel(names)
    cs = names{k}(1:end-4);
    fx('clear');
    t0 = tic;
    status = 'ok';
    try
        evalin('base', sprintf('dynare %s noclearall nograph nolog', cs));
    catch ME
        status = ['error: ' regexprep(ME.message, '[\r\n,]+', ' ')];
    end
    sec = toc(t0);
    fprintf(fid, '%s,status,%s\n', cs, status);
    fx('row', fid, [cs ',seconds,'], sec);
    fprintf('CASE %s %s (%.1f s)\n', cs, status, sec);
    if ~strcmp(status, 'ok'), continue; end
    M_ = evalin('base', 'M_'); oo_ = evalin('base', 'oo_'); options_ = evalin('base', 'options_');
    fx('row', fid, [cs ',order,'], options_.order);
    fprintf(fid, '%s,endo_names,,%s\n', cs, strjoin(M_.endo_names(:)', ','));
    fx('row', fid, [cs ',order_var,'], oo_.dr.order_var);
    % oo_.dr.state_var is not set by the k-order solver (order 3): the same from order_var
    fx('row', fid, [cs ',state_var,'], oo_.dr.order_var(M_.nstatic + (1:M_.nspred)));
    fx('row', fid, [cs ',ys,'], oo_.dr.ys);
    for f = 1:numel(fields)
        if ~isfield(oo_.dr, fields{f}) || isempty(oo_.dr.(fields{f})), continue; end
        A = oo_.dr.(fields{f});
        n = numel(A);
        s = max(1, ceil(n / CAP));
        fx('row', fid, sprintf('%s,%s,dims', cs, fields{f}), size(A));
        fx('row', fid, sprintf('%s,%s,stride', cs, fields{f}), s);
        fx('row', fid, sprintf('%s,%s,values', cs, fields{f}), A(1:s:n));
        fx('row', fid, sprintf('%s,%s,summary', cs, fields{f}), [sum(A(:)), sum(abs(A(:))), max(abs(A(:)))]);
    end
end
fclose(fid);
fprintf('make_fixtures: done %s\n', model);
