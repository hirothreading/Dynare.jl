# macOS arm64 package: `kalman_steady_state` cannot be loaded (`_sb02od_` missing), so `lik_init=4` does not work

## Summary
In the macOS arm64 package, the mex file `kalman_steady_state.mexmaca64` needs the SLICOT routine `sb02od`, which no file of the package provides, and MATLAB cannot load it. With `estimation(lik_init=4)` the likelihood then uses `lik_init=1`, with a message at each evaluation, and the smoother stops with an error.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64). The mex file of the 7.1 arm64 package has the same undefined symbol.

## Reproducer
`dynare riccati_arm64`

```
// The mex file kalman_steady_state of the macOS arm64 package cannot be loaded:
// estimation(lik_init = 4) uses lik_init = 1 in the likelihood, and its smoother stops.
var y;
varexo e;
parameters rho;
rho = 0.5;
model(linear);
y = rho*y(-1) + e;
end;
steady_state_model;
y = 0;
end;
shocks;
var e; stderr 1;
var y; stderr 0.5;       // measurement error
end;
varobs y;
estimated_params;
rho, 0.5, BETA_PDF, 0.5, 0.1;
end;

// 1. the mex file alone: P = a*P*a - (a*P)^2/(P+h) + q with a = 0.5, q = 1, h = 0.25
try
    P = kalman_steady_state(0.5, 1, 1, 0.25);
    fprintf('CHECK mex file: P = %.15g\n', P);
catch err
    fprintf('CHECK mex file, error: %s\n', err.message);
end
P4 = 1;
for it = 1:200, P4 = 0.25*P4 - 0.25*P4^2/(P4 + 0.25) + 1; end
fprintf('CHECK fixed point of the Riccati equation: P = %.15g\n', P4);

// 2. data: ten numbers
fid = fopen('riccati_data.csv', 'w');
fprintf(fid, 'y\n'); fprintf(fid, '%g\n', [3 1.2 -0.4 0.8 1.5 0.1 -1.1 -0.3 0.6 0.9]);
fclose(fid);

// 3. the command
try
estimation(datafile='riccati_data.csv', mode_compute=0, mh_replic=0, lik_init=4, smoother, nograph, plot_priors=0) y;
    fprintf('CHECK estimation(lik_init = 4): finished\n');
catch err
    fprintf('CHECK estimation(lik_init = 4), error: %s\n', err.message);
    fprintf('CHECK   in %s, line %d\n', err.stack(1).name, err.stack(1).line);
end

// 4. what the log posterior should be: the scalar Kalman filter, started from the fixed point (lik_init = 4)
//    and from the unconditional variance (lik_init = 1)
Yd = [3 1.2 -0.4 0.8 1.5 0.1 -1.1 -0.3 0.6 0.9];
lnprior = 22*log(0.5) - betaln(12, 12);     % the prior density: beta(12, 12), mean 0.5, standard deviation 0.1
for P0 = [P4, 1/(1 - 0.25)]
    a = 0; P = P0; L = lnprior;
    for t = 1:10
        F = P + 0.25; v = Yd(t) - a;
        L = L - 0.5*(log(2*pi) + log(F) + v^2/F);
        a = 0.5*(a + P/F*v); P = 0.25*(P - P^2/F) + 1;
    end
    fprintf('CHECK log posterior at rho = 0.5 from an initial variance of %.6f: %.6f\n', P0, L);
end
```

Output (`<dynare>` is the installation folder):

```
CHECK mex file, error: Invalid MEX-file '<dynare>/mex/matlab/maca64-23.2-26.1/kalman_steady_state.mexmaca64': dlopen(<dynare>/mex/matlab/maca64-23.2-26.1/kalman_steady_state.mexmaca64, 0x0006): symbol not found in flat namespace '_sb02od_'
CHECK fixed point of the Riccati equation: P = 1.05048525400276
Invalid MEX-file '<dynare>/mex/matlab/maca64-23.2-26.1/kalman_steady_state.mexmaca64': dlopen(<dynare>/mex/matlab/maca64-23.2-26.1/kalman_steady_state.mexmaca64, 0x0006): symbol not found in flat namespace '_sb02od_'
dsge_likelihood:: I am not able to solve the Riccati equation, so I switch to lik_init=1!
Initial value of the log posterior (or likelihood): -14.408
CHECK estimation(lik_init = 4), error: Invalid MEX-file '<dynare>/mex/matlab/maca64-23.2-26.1/kalman_steady_state.mexmaca64': dlopen(<dynare>/mex/matlab/maca64-23.2-26.1/kalman_steady_state.mexmaca64, 0x0006): symbol not found in flat namespace '_sb02od_'
CHECK   in DsgeSmoother, line 238
CHECK log posterior at rho = 0.5 from an initial variance of 1.050485: -14.922024
CHECK log posterior at rho = 0.5 from an initial variance of 1.333333: -14.408030
```

## Expected and actual
- `kalman_steady_state(0.5, 1, 1, 0.25)` should return the fixed point of the Riccati equation, 1.05048525400276. On the x86_64 package (macOS x86_64, MATLAB R2025b) the same call returns 1.05048525400276.
- The initial log posterior should be -14.922. Dynare prints -14.408, the value for `lik_init=1`.
- The smoother should run. It stops at `DsgeSmoother.m`, line 238.

## Analysis
`nm -m` on the mex file lists the symbol as undefined, without a library:

```
                 (undefined) external _sb02od_ (dynamically looked up)
```

`otool -L` lists only `libmx`, `libmex` and `libSystem`. The package contains no `.dylib` or `.a` file, and none of its 37 mex files defines `sb02od_`. So the SLICOT code was not linked in, and the linker did not report it: "dynamically looked up" means that undefined symbols were allowed.

The two callers treat the failure differently:
- `matlab/estimation/dsge_likelihood.m`, lines 408-419: a `try`/`catch` prints "I am not able to solve the Riccati equation, so I switch to lik_init=1!" and goes on. A file that cannot be loaded is treated like an equation without a solution.
- `matlab/kalman/DsgeSmoother.m`, line 238: no `try`/`catch`.

## Proposed fix
Link SLICOT into `kalman_steady_state.mexmaca64`. I cannot see from the package why it was left out.

A check of the package would catch this. Run in the folder of the mex files, this prints every symbol that no library provides:

```sh
for f in *.mexmaca64; do nm -m $f | grep 'dynamically looked up' | sed "s/^/$f/"; done
```

On the 7.2 arm64 package it prints one line, the one for `_sb02od_`; the other 36 mex files have none.

With a working solver the rest is right. With a MATLAB function of the same name, which iterates the Riccati equation to its fixed point, ahead of the mex file on the path, the same reproducer gives:

```
CHECK mex file: P = 1.05048525400276
CHECK fixed point of the Riccati equation: P = 1.05048525400276
Initial value of the log posterior (or likelihood): -14.922
CHECK estimation(lik_init = 4): finished
CHECK log posterior at rho = 0.5 from an initial variance of 1.050485: -14.922024
CHECK log posterior at rho = 0.5 from an initial variance of 1.333333: -14.408030
```

## Status in `master`
Not checked: no package built from `master` was examined. In the source of `master` (commit `9da5031c`, read on 2026-12-25) the two callers are unchanged in this respect (`dsge_likelihood.m`, lines 436-447; `DsgeSmoother.m`, line 310), and `macOS/deps/versions.mk` has the same SLICOT version as 7.2 (5.9.1).
