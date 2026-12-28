# `discretionary_policy`: the fallback Sylvester solver solves the equation with `H1` where `H1'` is meant

## Summary
When the doubling algorithm diverges in `discretionary_policy_engine.m`, the fallback solves a different equation. This changes the path of the iterations, and can change the outcome: below, Dynare reports an unstable solution (info 62) where the corrected iterations find a stable rule.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
The script takes the fallback solver out of the installed file (it is a subfunction) and then calls the engine on a small problem.

```matlab
% The fallback solver of discretionary_policy_engine.m, SylvesterHessenbergSchur(d,g,h), solves v = d + g'*v*h (its
% comment), and the engine calls it with g = beta*H1'. The script takes the subfunctions out of the installed file (they
% can't be called from outside), calls the fallback as the engine does and prints the residual of both equations.
% Run: addpath <dynare>/matlab; dynare_config; sylvester_check
text = fileread(which('discretionary_policy_engine'));
text = text(regexp(text, 'function v = SylvesterHessenbergSchur', 'once'):end);
fid = fopen('SylvesterHessenbergSchur.m', 'w'); fwrite(fid, text); fclose(fid);
rehash
beta = 0.99;
H1 = [1.2 0.5; 0 0.3];                 % an explosive iterate: the doubling algorithm diverges on it
d = [1 0.2; 0.2 2];
v = SylvesterHessenbergSchur(d, beta*H1', H1);        % line 116 of discretionary_policy_engine.m
fprintf('CHECK residual of v = d + beta*H1''*v*H1 (the equation wanted):  %.3g\n', norm(v - d - beta*H1'*v*H1));
fprintf('CHECK residual of v = d + beta*H1*v*H1  (H1 for H1''):           %.3g\n', norm(v - d - beta*H1*v*H1));
v = SylvesterHessenbergSchur(d, beta*H1, H1);         % with g = beta*H1
fprintf('CHECK with g = beta*H1: residual of the equation wanted:         %.3g\n', norm(v - d - beta*H1'*v*H1));

% The effect on the engine: a problem (3 equations, 4 variables, the last one the instrument) on which it reaches the
% fallback. The model is AAlag*y(-1) + AA0*y + AAlead*y(+1) + BB*e = 0, the loss y'*y, beta = 0.99.
AAlag = [-0.1 -0.4 -2.7 0; 0.1 -0.1 0.2 0; 1 0.2 -0.1 0];
AA0 = [1.1 0 0.1 0.2; -0.2 0.9 0.4 0.1; 0.3 0 0.9 0.2];
AAlead = [0.1 0.1 0.3 -0.1; 0.1 0.1 0.3 0.2; -0.2 0.1 0.1 0];
[H, ~, retcode] = discretionary_policy_engine(AAlag, AA0, AAlead, [1; 1; 1], eye(4), 4, 0.99, 3000, 1e-10, 1.000001, []);
fprintf('CHECK engine: retcode %d\n', retcode(1));
if retcode(1) == 0
    fprintf('CHECK engine: largest root of the rule %.4f, residual of the model equations %.3g\n', max(abs(eig(H))), norm(AAlag + AA0*H + AAlead*H*H));
else
    fprintf('CHECK engine: largest root of the rule %.4f (info 62: unstable)\n', retcode(2)/100);
end
```

Output (the prefix `CHECK` of each line is left out):

```
== sylvester_check
residual of v = d + beta*H1'*v*H1 (the equation wanted):  1.93
residual of v = d + beta*H1*v*H1  (H1 for H1'):           4.46e-16
with g = beta*H1: residual of the equation wanted:         4.44e-16
engine: retcode 62
engine: largest root of the rule 2.3697 (info 62: unstable)
```

The first three lines call the fallback alone; the last two call the installed engine.

## Analysis
`matlab/discretionary_policy/discretionary_policy_engine.m`, lines 114-116:

```matlab
    P=SylvesterDoubling(W+beta*F1'*Q*F1,beta*H1',H1,discretion_tol,solve_maxit);
    if any(any(isnan(P))) || any(any(isinf(P)))
        P=SylvesterHessenbergSchur(W+beta*F1'*Q*F1,beta*H1',H1);
```

`SylvesterDoubling(d,g,h)` solves `v = d + g*v*h`. `SylvesterHessenbergSchur(d,g,h)` solves `v = d + g'*v*h` (lines 255-262). Both get `g = beta*H1'`, so the fallback solves `v = d + beta*H1*v*H1`.

## Proposed fix
```diff
--- a/matlab/discretionary_policy/discretionary_policy_engine.m	2026-12-28 00:54:31
+++ b/matlab/discretionary_policy/discretionary_policy_engine.m	2026-12-28 00:54:31
@@ -113,7 +113,7 @@
     iter=iter+1;
     P=SylvesterDoubling(W+beta*F1'*Q*F1,beta*H1',H1,discretion_tol,solve_maxit);
     if any(any(isnan(P))) || any(any(isinf(P)))
-        P=SylvesterHessenbergSchur(W+beta*F1'*Q*F1,beta*H1',H1);
+        P=SylvesterHessenbergSchur(W+beta*F1'*Q*F1,beta*H1,H1); % solves v = d + g'*v*h
         if any(any(isnan(P))) || any(any(isinf(P)))
             retcode=2;
             return
```

With the patch (the first three lines of the script call the solver directly, so they do not change):

```
== sylvester_check
residual of v = d + beta*H1'*v*H1 (the equation wanted):  1.93
residual of v = d + beta*H1*v*H1  (H1 for H1'):           4.46e-16
with g = beta*H1: residual of the equation wanted:         4.44e-16
engine: retcode 0
engine: largest root of the rule 0.5807, residual of the model equations 1.11e-12
```
