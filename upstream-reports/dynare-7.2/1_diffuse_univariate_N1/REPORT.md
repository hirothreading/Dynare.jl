# Univariate diffuse smoother: wrong `State_uncertainty` when an observation has `Finf = 0` in a diffuse period (`N_1` not updated)

## Summary
In `missing_DiffuseKalmanSmootherH3_Z.m`, the backward recursion does not update `N_1` at an observation with `Finf = 0` and `Fstar > 0` in a diffuse period. `oo_.Smoother.State_uncertainty` is then wrong in the diffuse periods; in the example below a variance is negative. The smoothed variables are right.

Affected: `smoothed_state_uncertainty` with `diffuse_filter`, when the univariate smoother runs: `kalman_algo=4`, `kalman_algo=3` after "Switching to univariate filter", and, from the code (`DsgeSmoother.m`, lines 278-285, turn algorithm 3 into 4), the OccBin smoother.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
`dynare diffuse_n1`. `z` has a unit root and is first observed in period 3; `y` is stationary and observed from period 1. The file compares the variances with exact ones, computed without any recursion from the joint Gaussian distribution of the sample (flat prior on `z_0`).

```
// State_uncertainty of the univariate diffuse smoother (kalman_algo = 4) against the exact variances.
// y is stationary, z has a unit root. z is first observed in period 3: periods 1 to 3 are diffuse,
// and Finf = 0 for every observation of y in them.
var y z;
varexo e w;
parameters rho;
rho = 0.6;
model(linear);
y = rho*y(-1) + e;
z = z(-1) + 0.5*y + w;
end;
steady_state_model;
y = 0;
z = 0;
end;
shocks;
var e; stderr 1;
var w; stderr 1;
end;
varobs y z;

Yobs = [1 -0.5 0.8 NaN 1.2 0.4; NaN NaN 3 2.5 NaN 4];     % rows y, z; columns periods
fid = fopen('diffuse_data.csv', 'w');
fprintf(fid, 'y,z\n'); fprintf(fid, '%g,%g\n', Yobs);
fclose(fid);
stoch_simul(order=1, irf=0, nograph);
calib_smoother(datafile='diffuse_data.csv', diffuse_filter, kalman_algo=4, smoothed_state_uncertainty);

verbatim;
% Independent check, without any recursion: all states are linear in the Gaussian vector
% u = (y_0, e_1..e_n, w_1..w_n) and in z_0, which has a flat prior: states = C*u + D*z_0.
n = size(Yobs, 2); r = 0.6; m = 2*n + 1;
V = blkdiag(1/(1 - r^2), eye(2*n));
C = zeros(2*n, m); cy = [1 zeros(1, 2*n)]; cz = zeros(1, m);
for t = 1:n
    cy = r*cy; cy(1 + t) = 1;               % y_t as a combination of u
    cz = cz + 0.5*cy; cz(1 + n + t) = 1;    % z_t - z_0 as a combination of u
    C([t, n + t], :) = [cy; cz];
end
D = [zeros(n, 1); ones(n, 1)]; o = [Yobs(1, :)'; Yobs(2, :)'];
k = ~isnan(o);                              % the observed elements
S = C(k, :)*V*C(k, :)';
G = C*V*C(k, :)'/S;
Vz0 = 1/(D(k)'*(S\D(k)));                   % variance and mean of z_0 given the data
b = Vz0*(D(k)'*(S\o(k)));
xs = G*(o(k) - D(k)*b) + D*b;               % exact conditional mean and variance of the states
Vs = C*V*C' - G*C(k, :)*V*C' + (D - G*D(k))*Vz0*(D - G*D(k))';
U = oo_.Smoother.State_uncertainty;
fprintf("CHECK kalman_algo = %d\n", options_.kalman_algo);
fprintf("CHECK        var(y_t | sample)     var(z_t | sample)     cov(y_t,z_t | sample)\n");
fprintf("CHECK   t    Dynare     exact      Dynare     exact      Dynare     exact\n");
for t = 1:n
    fprintf("CHECK %3d %9.4f %9.4f   %9.4f %9.4f   %9.4f %9.4f\n", t, round([U(1,1,t), Vs(t,t), U(2,2,t), Vs(n+t,n+t), U(1,2,t), Vs(t,n+t)], 10) + 0);
end
gap = 0;
for t = 1:n, gap = max(gap, max(max(abs(U(:,:,t) - Vs([t n+t],[t n+t]))))); end
fprintf("CHECK largest gap: State_uncertainty %.1e, smoothed variables %.1e\n", gap, max(abs([oo_.SmoothedVariables.y; oo_.SmoothedVariables.z] - xs)));
end;
```

Output (the prefix `CHECK` of each line is left out):

```
kalman_algo = 4
       var(y_t | sample)     var(z_t | sample)     cov(y_t,z_t | sample)
  t    Dynare     exact      Dynare     exact      Dynare     exact
  1    0.0000    0.0000      0.4688    2.0000     -1.5312    0.0000
  2    0.0000    0.0000      0.2000    1.0000     -0.8000    0.0000
  3    0.0000    0.0000     -0.5000    0.0000     -0.5000    0.0000
  4    0.6211    0.6211      0.0000    0.0000      0.0000    0.0000
  5    0.0000    0.0000      0.5000    0.5000      0.0000    0.0000
  6    0.0000    0.0000      0.0000    0.0000      0.0000    0.0000
largest gap: State_uncertainty 1.5e+00, smoothed variables 1.3e-15
```

## Expected and actual
`z_3` is observed without error, so its variance given the sample is 0; Dynare gives -0.5. For `z_1` Dynare gives 0.4688 instead of 2, and for the covariance of `y_1` and `z_1` -1.5312 instead of 0, although `y_1` is observed without error.

With `kalman_algo=3` in the same file, Dynare switches to the univariate smoother and prints the same table.

## Analysis
`matlab/kalman/missing_DiffuseKalmanSmootherH3_Z.m`, lines 713-719:

```matlab
            elseif Fstar(i,t) > kalman_tol % step needed whe Finf == 0
                L_i=eye(mm) - Kstar(:,i,t)*Z(i,:)/Fstar(i,t);
                r0(:,t) = Z(i,:)'/Fstar(i,t)*v(i,t)+L_i'*r0(:,t);           % propagate r0 and keep r1 fixed
                if state_uncertainty_flag
                    N_0(:,:,t)=Z(i,:)'/Fstar(i,t)*Z(i,:)+L_i'*N_0(:,:,t)*L_i;   % propagate N_0 and keep N_1 and N_2 fixed
                end
            end
```

`N_0`, `N_1` and `N_2` are the variance of `r0`, the covariance of `r1` with `r0`, and the variance of `r1`. In this step `r1` is unchanged and `r0` becomes `Z_i'*v_i/Fstar_i + L_i'*r0`, where `v_i` is uncorrelated with the later innovations in `r0` and `r1`. So `N_2` stays as it is, but `N_1 = Cov(r1,r0)` becomes `N_1*L_i`.

The multivariate smoother has this factor: `missing_DiffuseKalmanSmootherH1_Z.m`, line 432, `N_1(:,:,t)=T'*N_1(:,:,t+1)*Lstar(:,:,t);`, with the reference "DK (2003), eq. (14)".

## Proposed fix
```diff
--- a/matlab/kalman/missing_DiffuseKalmanSmootherH3_Z.m
+++ b/matlab/kalman/missing_DiffuseKalmanSmootherH3_Z.m
@@ -714,7 +714,8 @@
                 L_i=eye(mm) - Kstar(:,i,t)*Z(i,:)/Fstar(i,t);
                 r0(:,t) = Z(i,:)'/Fstar(i,t)*v(i,t)+L_i'*r0(:,t);           % propagate r0 and keep r1 fixed
                 if state_uncertainty_flag
-                    N_0(:,:,t)=Z(i,:)'/Fstar(i,t)*Z(i,:)+L_i'*N_0(:,:,t)*L_i;   % propagate N_0 and keep N_1 and N_2 fixed
+                    N_0(:,:,t)=Z(i,:)'/Fstar(i,t)*Z(i,:)+L_i'*N_0(:,:,t)*L_i;   % propagate N_0 and keep N_2 fixed
+                    N_1(:,:,t)=N_1(:,:,t)*L_i;                                  % N_1 is the covariance of r1 (unchanged) and r0 (premultiplied by L_i')
                 end
             end
         end
```

The same file with this change:

```
kalman_algo = 4
       var(y_t | sample)     var(z_t | sample)     cov(y_t,z_t | sample)
  t    Dynare     exact      Dynare     exact      Dynare     exact
  1    0.0000    0.0000      2.0000    2.0000      0.0000    0.0000
  2    0.0000    0.0000      1.0000    1.0000      0.0000    0.0000
  3    0.0000    0.0000      0.0000    0.0000      0.0000    0.0000
  4    0.6211    0.6211      0.0000    0.0000      0.0000    0.0000
  5    0.0000    0.0000      0.5000    0.5000      0.0000    0.0000
  6    0.0000    0.0000      0.0000    0.0000      0.0000    0.0000
largest gap: State_uncertainty 1.8e-15, smoothed variables 1.3e-15
```

All variances and covariances now agree with the exact ones to 1.8e-15; the smoothed variables do not change.

## Status in `master`
Still there: commit `9da5031c`, read on 2026-12-25. `missing_DiffuseKalmanSmootherH3_Z.m`, lines 800-806, has the same code (line 804 is the `N_0` line). Checked by reading, not by running `master`.
