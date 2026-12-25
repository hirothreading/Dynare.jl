# Multivariate diffuse smoother (`kalman_algo=3`): wrong results in diffuse periods with `Finf = 0` or without observations

## Summary
`missing_DiffuseKalmanSmootherH1_Z.m` has four errors in the diffuse periods in which `Finf = 0` or nothing is observed. The updated variables of the periods with `Finf = 0` are 0, the next prediction is 0, and the smoothed variables and `State_uncertainty` are wrong. No message is printed.

Affected: `diffuse_filter` with the default algorithm (`kalman_algo=3`), when in some diffuse period only stationary variables are observed, or nothing is. Typical case: the nonstationary series start later than the others.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
`dynare diffuse_multi`. `z` has a unit root and is first observed in period 4; `y` is stationary, observed with an error, in periods 2 and 3; nothing is observed in period 1; `x` is the lag of `z`. The file compares Dynare's results with the exact conditional means and variances, computed without any recursion from the joint Gaussian distribution of the sample (flat prior on `z_0`).

```
// The multivariate diffuse smoother (kalman_algo = 3) against the exact conditional means and variances.
// y is stationary and observed with an error, z has a unit root, x is the lag of z. Nothing is observed
// in period 1, only y in periods 2 and 3 (Finf = 0), only z in period 4: periods 1 to 4 are diffuse.
var y z x;
varexo e w;
parameters rho;
rho = 0.6;
model(linear);
y = rho*y(-1) + e;
z = z(-1) + 0.5*y + w;
x = z(-1);
end;
steady_state_model;
y = 0;
z = 0;
x = 0;
end;
shocks;
var e; stderr 1;
var w; stderr 1;
var y; stderr 0.5;          // measurement error
end;
varobs y z;

Yobs = [NaN 1 -0.5 NaN 0.8 1.2 NaN 0.4; NaN NaN NaN 3 2.5 NaN 4 3.6];     % rows y, z; columns periods
fid = fopen('diffuse_data.csv', 'w');
fprintf(fid, 'y,z\n'); fprintf(fid, '%g,%g\n', Yobs);
fclose(fid);
stoch_simul(order=1, irf=0, nograph);
calib_smoother(datafile='diffuse_data.csv', diffuse_filter, kalman_algo=3, smoothed_state_uncertainty);

verbatim;
% Independent check, without any recursion: all states are linear in the Gaussian vector
% u = (y_0, e_1..e_n, w_1..w_n) and in z_0, which has a flat prior: states = C*u + D*z_0,
% in the order y_1..y_n, z_1..z_n, x_1..x_n.
n = size(Yobs, 2); r = 0.6; m = 2*n + 1;
V = blkdiag(1/(1 - r^2), eye(2*n));
C = zeros(3*n, m); cy = [1 zeros(1, 2*n)]; cz = zeros(1, m);
for t = 1:n
    C(2*n + t, :) = cz;                     % x_t - z_0 = z_{t-1} - z_0
    cy = r*cy; cy(1 + t) = 1;               % y_t as a combination of u
    cz = cz + 0.5*cy; cz(1 + n + t) = 1;    % z_t - z_0
    C([t, n + t], :) = [cy; cz];
end
D = [zeros(n, 1); ones(2*n, 1)];
o = [Yobs(1, :)'; Yobs(2, :)'; NaN(n, 1)];  % the observations
H = diag([0.25*ones(n, 1); zeros(2*n, 1)]); % the variances of their errors
xu = NaN(3*n, 1);
for t = 1:n                                 % information up to t; the last pass is the whole sample
    k = ~isnan(o) & repmat((1:n)' <= t, 3, 1);
    S = C(k, :)*V*C(k, :)' + H(k, k);
    G = C*V*C(k, :)'/S;
    Vz0 = pinv(D(k)'*(S\D(k)));             % 0 while z has not been observed: only y is used then
    b = Vz0*(D(k)'*(S\o(k)));
    xs = G*(o(k) - D(k)*b) + D*b;
    Vs = C*V*C' - G*C(k, :)*V*C' + (D - G*D(k))*Vz0*(D - G*D(k))';
    xu(t) = xs(t);
    if any(k(n+1:end)), xu([n + t, 2*n + t]) = xs([n + t, 2*n + t]); end
end
xs = reshape(xs, n, 3); xu = reshape(xu, n, 3); vs = reshape(diag(Vs), n, 3);
names = {'y', 'z', 'x'}; sm = zeros(n, 3); up = zeros(n, 3); vd = zeros(n, 3);
for i = 1:3
    sm(:, i) = oo_.SmoothedVariables.(names{i});
    up(:, i) = oo_.UpdatedVariables.(names{i});
    vd(:, i) = squeeze(oo_.Smoother.State_uncertainty(i, i, :));
end
objects = {'smoothed', sm, xs; 'updated', up, xu; 'variance of smoothed', vd, vs};
fprintf('CHECK kalman_algo = %d\n', options_.kalman_algo);
for j = 1:3
    fprintf('CHECK %s\n', objects{j, 1});
    fprintf('CHECK   t  y: Dynare     exact  z: Dynare     exact  x: Dynare     exact\n');
    A = [objects{j, 2}(:, 1), objects{j, 3}(:, 1), objects{j, 2}(:, 2), objects{j, 3}(:, 2), objects{j, 2}(:, 3), objects{j, 3}(:, 3)];
    fprintf('CHECK %3d  %9.4f %9.4f  %9.4f %9.4f  %9.4f %9.4f\n', [1:n; round(A', 10) + 0]);
end
fprintf('CHECK largest gap: smoothed %.1e, updated %.1e, variances %.1e\n', max(abs(sm(:) - xs(:))), max(abs(up(:) - xu(:))), max(abs(vd(:) - vs(:))));
end;
```

Output (the prefix `CHECK` of each line is left out; `NaN`: `z` and `x` are not identified before `z` is observed):

```
kalman_algo = 3
smoothed
  t  y: Dynare     exact  z: Dynare     exact  x: Dynare     exact
  1     0.0000    0.4607     2.8220    2.6635     2.8220    2.4332
  2     0.9150    0.7679     3.5541    3.0474     3.0966    2.6635
  3    -0.4414   -0.2678     2.5590    2.9135     2.7797    3.0474
  4     0.3135    0.1729     3.0000    3.0000     2.8432    2.9135
  5     0.6750    0.6598     2.5000    2.5000     3.0000    3.0000
  6     1.0814    1.0797     3.3353    3.3350     2.5000    2.5000
  7     0.7404    0.7398     4.0000    4.0000     3.3353    3.3350
  8     0.3513    0.3512     3.6000    3.6000     4.0000    4.0000
updated
  t  y: Dynare     exact  z: Dynare     exact  x: Dynare     exact
  1     0.0000    0.0000     0.0000       NaN     0.0000       NaN
  2     0.0000    0.8621     0.0000       NaN     0.0000       NaN
  3     0.0000   -0.3084     0.0000       NaN     0.0000       NaN
  4     0.0000   -0.1851     3.0000    3.0000     3.0000    3.0925
  5     0.5934    0.5773     2.5000    2.5000     3.0000    3.0000
  6     1.0405    1.0386     3.0202    3.0193     2.5000    2.5000
  7     0.7918    0.7911     4.0000    4.0000     3.3235    3.3233
  8     0.3513    0.3512     3.6000    3.6000     4.0000    4.0000
variance of smoothed
  t  y: Dynare     exact  z: Dynare     exact  x: Dynare     exact
  1     1.5625    1.0730     1.3906    3.3681     0.0000    4.7078
  2     0.2029    0.2029     7.0077    2.2999     8.0759    3.3681
  3     0.1996    0.1996     5.9115    1.2038     7.0077    2.2999
  4     0.8150    0.8150     0.0000    0.0000     1.2038    1.2038
  5     0.1900    0.1900     0.0000    0.0000     0.0000    0.0000
  6     0.1902    0.1902     0.5494    0.5494     0.0000    0.0000
  7     0.7274    0.7274     0.0000    0.0000     0.5494    0.5494
  8     0.2000    0.2000     0.0000    0.0000     0.0000    0.0000
largest gap: smoothed 5.1e-01, updated 8.6e-01, variances 4.7e+00
```

## Expected and actual
- Updated `y` in periods 2, 3 and 4: 0 instead of 0.8621, -0.3084 and -0.1851.
- Smoothed `y`: 0 instead of 0.4607 in period 1, 0.9150 instead of 0.7679 in period 2. The gaps shrink over time and are still visible in the fourth decimal in period 8.
- Variance of the smoothed `z` in period 2: 7.0077 instead of 2.2999. Variance of `x` in period 1: 0 instead of 4.7078.

## Analysis
Lines of `matlab/kalman/missing_DiffuseKalmanSmootherH1_Z.m`; the equation numbers are those of the comments in that file.

**1. `atilde` is not set when `Finf = 0`.** Line 234 computes the prediction

```matlab
                    a(:,t+1)        = T*(a(:,t)+Kstar(:,di,t)*v(di,t));       % (5.13) DK (2012)
```

but `atilde(:,t)` keeps its initial value 0, and line 248, after the `if` block, overwrites the prediction with 0:

```matlab
        a(:,t+1)            = T*atilde(:,t);
```

**2. Sign in the recursion for `r0` when `Finf = 0`** (line 427):

```matlab
                r0(:,t) = Z(di,:)'*iFstar(di,di,t)*v(di,t)-Lstar(:,:,t)'*r0(:,t+1); % DK (2003), eq. (14)
```

This step is an ordinary Kalman step with `Fstar`, so it must have the form of line 360, `r(:,t) = ZZ'*iF*v + L'*r(:,t+1)`, with a plus. Line 431 (`+Lstar'*N*Lstar`) and the univariate smoother (`missing_DiffuseKalmanSmootherH3_Z.m`, line 715) agree with that.

**3. Transpose in the recursion for `N_2` when `Finf = 0`** (line 433):

```matlab
                    N_2(:,:,t)=T'*N_2(:,:,t+1)*T';                                      % DK (2003), eq. (14)
```

`N_2` is the variance of `r1`, and line 428 has `r1(:,t) = T'*r1(:,t+1)`, so it must be `T'*N_2*T`.

**4. Diffuse period without observations** (lines 408-409):

```matlab
        if isempty(di)
            r1(:,t) = Linf(:,:,t)'*r1(:,t+1);
```

`r0`, `N`, `N_1` and `N_2` are not propagated and stay 0. After the diffuse periods the same case is treated correctly (lines 352-357).

## Proposed fix
```diff
--- a/matlab/kalman/missing_DiffuseKalmanSmootherH1_Z.m
+++ b/matlab/kalman/missing_DiffuseKalmanSmootherH1_Z.m
@@ -231,7 +231,7 @@
                     Pinf(:,:,t+1)   = T*Pinf(:,:,t)*transpose(T);           % DK (2012), 5.16
                     Lstar(:,:,t)    = T - T*Kstar(:,di,t)*ZZ;               %L^(0) in DK (2012), eq. 5.12
                     Pstar(:,:,t+1)  = T*Pstar(:,:,t)*Lstar(:,:,t)'+QQ;      % (5.17) DK (2012)
-                    a(:,t+1)        = T*(a(:,t)+Kstar(:,di,t)*v(di,t));       % (5.13) DK (2012)
+                    atilde(:,t)     = a(:,t)+Kstar(:,di,t)*v(di,t);           % (5.13) DK (2012); a(:,t+1)=T*atilde(:,t) is set below
                 end
             end
         else
@@ -406,7 +406,14 @@
     for t = d:-1:1
         di = data_index{t};
         if isempty(di)
+            % no observations: Linf is T, and the recursions reduce to a premultiplication by T'
+            r0(:,t) = Linf(:,:,t)'*r0(:,t+1);
             r1(:,t) = Linf(:,:,t)'*r1(:,t+1);
+            if state_uncertainty_flag
+                N(:,:,t) = Linf(:,:,t)'*N(:,:,t+1)*Linf(:,:,t);
+                N_1(:,:,t) = Linf(:,:,t)'*N_1(:,:,t+1)*Linf(:,:,t);
+                N_2(:,:,t) = Linf(:,:,t)'*N_2(:,:,t+1)*Linf(:,:,t);
+            end
         else
             if ~Finf_singular(1,t)
                 r0(:,t) = Linf(:,:,t)'*r0(:,t+1);                                   % DK (2012), eq. 5.21 where L^(0) is named Linf
@@ -424,13 +431,13 @@
                         + L_1'*N(:,:,t+1)*L_1;                            % DK (2012), eq. 5.29
                 end
             else
-                r0(:,t) = Z(di,:)'*iFstar(di,di,t)*v(di,t)-Lstar(:,:,t)'*r0(:,t+1); % DK (2003), eq. (14)
+                r0(:,t) = Z(di,:)'*iFstar(di,di,t)*v(di,t)+Lstar(:,:,t)'*r0(:,t+1); % DK (2003), eq. (14)
                 r1(:,t) = T'*r1(:,t+1);                                             % DK (2003), eq. (14)
                 if state_uncertainty_flag
                     N(:,:,t)=Z(di,:)'*iFstar(di,di,t)*Z(di,:)...
                         +Lstar(:,:,t)'*N(:,:,t+1)*Lstar(:,:,t);                     % DK (2003), eq. (14)
                     N_1(:,:,t)=T'*N_1(:,:,t+1)*Lstar(:,:,t);                            % DK (2003), eq. (14)
-                    N_2(:,:,t)=T'*N_2(:,:,t+1)*T';                                      % DK (2003), eq. (14)
+                    N_2(:,:,t)=T'*N_2(:,:,t+1)*T;                                       % DK (2003), eq. (14)
                 end
             end
         end
```

The same file with this change:

```
kalman_algo = 3
smoothed
  t  y: Dynare     exact  z: Dynare     exact  x: Dynare     exact
  1     0.4607    0.4607     2.6635    2.6635     2.4332    2.4332
  2     0.7679    0.7679     3.0474    3.0474     2.6635    2.6635
  3    -0.2678   -0.2678     2.9135    2.9135     3.0474    3.0474
  4     0.1729    0.1729     3.0000    3.0000     2.9135    2.9135
  5     0.6598    0.6598     2.5000    2.5000     3.0000    3.0000
  6     1.0797    1.0797     3.3350    3.3350     2.5000    2.5000
  7     0.7398    0.7398     4.0000    4.0000     3.3350    3.3350
  8     0.3512    0.3512     3.6000    3.6000     4.0000    4.0000
updated
  t  y: Dynare     exact  z: Dynare     exact  x: Dynare     exact
  1     0.0000    0.0000     0.0000       NaN     0.0000       NaN
  2     0.8621    0.8621     0.6897       NaN     0.2586       NaN
  3    -0.3084   -0.3084     0.4562       NaN     0.6104       NaN
  4    -0.1851   -0.1851     3.0000    3.0000     3.0925    3.0925
  5     0.5773    0.5773     2.5000    2.5000     3.0000    3.0000
  6     1.0386    1.0386     3.0193    3.0193     2.5000    2.5000
  7     0.7911    0.7911     4.0000    4.0000     3.3233    3.3233
  8     0.3512    0.3512     3.6000    3.6000     4.0000    4.0000
variance of smoothed
  t  y: Dynare     exact  z: Dynare     exact  x: Dynare     exact
  1     1.0730    1.0730     3.3681    3.3681     4.7078    4.7078
  2     0.2029    0.2029     2.2999    2.2999     3.3681    3.3681
  3     0.1996    0.1996     1.2038    1.2038     2.2999    2.2999
  4     0.8150    0.8150     0.0000    0.0000     1.2038    1.2038
  5     0.1900    0.1900     0.0000    0.0000     0.0000    0.0000
  6     0.1902    0.1902     0.5494    0.5494     0.0000    0.0000
  7     0.7274    0.7274     0.0000    0.0000     0.5494    0.5494
  8     0.2000    0.2000     0.0000    0.0000     0.0000    0.0000
largest gap: smoothed 3.6e-15, updated 3.6e-15, variances 1.9e-15
```

All results agree with the exact ones to 3.6e-15. Each of the four changes is needed: without the first, second, third or fourth, the largest gap in the smoothed variables or in the variances is 0.43, 0.20, 4.7 and 4.7.

## Seen from reading, not demonstrated
- `Finf = 0` and `Fstar = 0` together (lines 223-226): `atilde` is not set there either, so line 248 sets the prediction to 0.
- Diffuse period without observations (lines 188-195): `aK` is not set, so the k-step ahead predictions made in that period stay 0.

## Status in `master`
Still there: commit `9da5031c`, read on 2026-12-25. The corresponding lines of `missing_DiffuseKalmanSmootherH1_Z.m` are 277 and 302 (`atilde` is now `a_tgt`), 502, 508 and 483-484. Checked by reading, not by running `master`.
