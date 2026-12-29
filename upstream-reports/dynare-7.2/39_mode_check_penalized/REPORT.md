# `mode_check` with `penalized_estimator`: the second curve adds the penalty in the place of removing it

## Summary
With `estimation`, `mode_check` draws the posterior and, as the second curve, the likelihood. For GMM and SMM with `penalized_estimator` the second curve should be the distance without the penalty. It has the penalty twice.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
`dynare mode_check_penalized` reads the numbers of the figure:

```
// mode_check with the penalized estimator of the method of moments: the second curve should be the objective without the penalty.
var y c;
varobs y c;
varexo e u;
parameters rho a;
rho = 0.8; a = 0.5;
model(linear);
y = rho*y(-1) + e;
c = a*y + 0.3*c(-1) + u;
end;
shocks;
var e; stderr 1;
var u; stderr 0.8;
end;
verbatim;
t = (1:60)';
writetable(table(sin(t) + 0.3*cos(2.1*t), cos(1.7*t) + 0.5*sin(t), 'VariableNames', {'y', 'c'}), 'data2.csv');
end;
estimated_params;
rho, 0.5, beta_pdf, 0.6, 0.1;
stderr u, 0.8, gamma_pdf, 1, 0.2;
end;
matched_moments;
y*y; c*c; y*c(-1); y*c;
end;
method_of_moments(mom_method=GMM, datafile='data2.csv', penalized_estimator, mode_compute=0, mode_check, mode_check_number_of_points=4, nodisplay);
verbatim;
r = load([M_.dname '/graphs/' M_.fname '_check_plot_data.mat']);
v = r.mcheck.cross.rho;                            % value of rho, objective, second curve
penalty = ((v(:,1) - 0.6)/0.1).^2 - ((0.5 - 0.6)/0.1)^2;  % of rho, less its value at the estimate
for i = 1:size(v, 1)
    fprintf('CHECK rho = %.4f: objective %9.4f, second curve %9.4f, objective without the penalty of rho %9.4f\n', v(i, :), v(i,2) - penalty(i));
end
end;
```

Output (the prefix `CHECK` of each line is left out):

```
== mode_check_penalized
rho = 0.2500: objective   14.0987, second curve   25.3487, objective without the penalty of rho    2.8487
rho = 0.3750: objective    6.3840, second curve   10.4465, objective without the penalty of rho    2.3215
rho = 0.5000: objective    2.0560, second curve    2.0560, objective without the penalty of rho    2.0560
rho = 0.6250: objective    2.0428, second curve    1.1053, objective without the penalty of rho    2.9803
rho = 0.7500: objective   11.3073, second curve   12.5573, objective without the penalty of rho   10.0573
```

## Analysis
`mode_check.m`, lines 140-163. For `estimation` the objective is `-(log likelihood + log prior)`, and `y(i,2) = (y(i,1)+lnprior-dy)` takes the prior out. For the penalized estimator the objective is the distance *plus* the penalty, and `lnprior` and `dy` are the penalty itself (lines 141 and 159), so the same line adds it again. The penalty corresponds to minus the log prior.

## Proposed fix
```diff
--- a/matlab/estimation/mode_check.m
+++ b/matlab/estimation/mode_check.m
@@ -138,7 +138,7 @@
         if ~options_.mode_check.nolik
             y = zeros(length(z),2);
             if isfield(options_,'mom') && ( (strcmp(options_.mom.mom_method,'GMM') || strcmp(options_.mom.mom_method,'SMM')) && options_.mom.penalized_estimator )
-                dy = (xx-bayestopt_.p1)'/diag(bayestopt_.p2.^2)*(xx-bayestopt_.p1);
+                dy = -(xx-bayestopt_.p1)'/diag(bayestopt_.p2.^2)*(xx-bayestopt_.p1);
             else
                 dy = priordens(xx,bayestopt_.pshape,bayestopt_.p6,bayestopt_.p7,bayestopt_.p3,bayestopt_.p4);
             end
@@ -156,7 +156,7 @@
             end
             if ~options_.mode_check.nolik
                 if isfield(options_,'mom') && ( (strcmp(options_.mom.mom_method,'GMM') || strcmp(options_.mom.mom_method,'SMM')) && options_.mom.penalized_estimator )
-                    lnprior = (xx-bayestopt_.p1)'/diag(bayestopt_.p2.^2)*(xx-bayestopt_.p1);
+                    lnprior = -(xx-bayestopt_.p1)'/diag(bayestopt_.p2.^2)*(xx-bayestopt_.p1);
                 else
                     lnprior = priordens(xx,bayestopt_.pshape,bayestopt_.p6,bayestopt_.p7,bayestopt_.p3,bayestopt_.p4);
                 end
```

With the patch:

```
== mode_check_penalized
rho = 0.2500: objective   14.0987, second curve    2.8487, objective without the penalty of rho    2.8487
rho = 0.3750: objective    6.3840, second curve    2.3215, objective without the penalty of rho    2.3215
rho = 0.5000: objective    2.0560, second curve    2.0560, objective without the penalty of rho    2.0560
rho = 0.6250: objective    2.0428, second curve    2.9803, objective without the penalty of rho    2.9803
rho = 0.7500: objective   11.3073, second curve   10.0573, objective without the penalty of rho   10.0573
```
