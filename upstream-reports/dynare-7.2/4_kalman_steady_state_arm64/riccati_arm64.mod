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
