# `sylvester3.m` gives a wrong solution when a 2 x 2 block of the Schur form begins at column n

## Summary
`sylvester3` solves `a*x + b*x*c = d`. If `c` has more columns than `a` has rows (`n`) and a pair of complex eigenvalues falls on columns `n` and `n+1` of its Schur form, the solution is wrong, without a message.

This fault is entry 101 of the bug list of pydynare, a Python port of Dynare (`DYNARE_BUGS.md` in github.com/harry-jackson/pydynare), found there under Octave. It is confirmed here with MATLAB.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
```matlab
% sylvester3.m solves a*x + b*x*c = d. The residual when a 2 x 2 block of the real Schur form of c begins at column n, the number of rows of a.
% Run: addpath <dynare>/matlab; dynare_config; sylvester_blocks
n = 3;
rng(1);
a = eye(n) + 0.1*randn(n); b = 0.3*randn(n);
d = randn(n, 5);
for first = 1:4
    t = diag([0.5 0.4 0.3 0.35 0.2]) + 0.1*triu(ones(5), 1);
    t(first:first+1, first:first+1) = [0.3 0.6; -0.6 0.3];
    x = sylvester3(a, b, t, d);
    fprintf('CHECK 2 x 2 block at column %d, n = %d: largest residual %.2e\n', first, n, max(max(abs(a*x + b*x*t - d))));
end
```

Output (the prefix `CHECK` of each line is left out):

```
== sylvester_blocks
2 x 2 block at column 1, n = 3: largest residual 2.22e-15
2 x 2 block at column 2, n = 3: largest residual 2.22e-15
2 x 2 block at column 3, n = 3: largest residual 1.20e-01
2 x 2 block at column 4, n = 3: largest residual 2.44e-15
```

## Analysis
`sylvester3.m`, lines 63-72:

```matlab
        if i == n
            c = zeros(n,1,p);
            c1 = zeros(n,1,p);
        else
            for j=1:p
                c(:,:,j) = bb*(x(:,1:i-1,j)*t(1:i-1,i));
```

The first branch is for the first column, where there is nothing to subtract: line 54, for a real eigenvalue, has `if i == 1`. With `i == n` the terms of the columns already solved are dropped.

## Proposed fix
```diff
--- a/matlab/matrix_solver/sylvester3.m
+++ b/matlab/matrix_solver/sylvester3.m
@@ -61,7 +61,7 @@
         x(:,i,:)=(aa+bb*t(i,i))\squeeze(d(:,i,:)-c);
         i = i+1;
     else
-        if i == n
+        if i == 1
             c = zeros(n,1,p);
             c1 = zeros(n,1,p);
         else
```

With the patch:

```
== sylvester_blocks
2 x 2 block at column 1, n = 3: largest residual 2.22e-15
2 x 2 block at column 2, n = 3: largest residual 2.22e-15
2 x 2 block at column 3, n = 3: largest residual 2.44e-15
2 x 2 block at column 4, n = 3: largest residual 2.44e-15
```
