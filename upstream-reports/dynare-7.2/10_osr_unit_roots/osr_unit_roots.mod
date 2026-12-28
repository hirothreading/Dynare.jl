// OSR with random walks among the weighted variables. r1 is a random walk, so the loss is infinite in every version.
// -DROOTS=1: r1 only; -DROOTS=2 (default): r1 and a second random walk r2, which has no weight.
// -DG0=0.5: a start at which the Taylor principle fails (indeterminacy).
@#ifndef ROOTS
@#define ROOTS=2
@#endif
@#ifndef G0
@#define G0=1.5
@#endif
@#ifndef WALK
@#define WALK=1
@#endif
var pi y i
@#if WALK
    r1
@#if ROOTS == 2
    r2
@#endif
@#endif
;
varexo e
@#if WALK
    e1
@#if ROOTS == 2
    e2
@#endif
@#endif
;
parameters g;
g = @{G0};
model(linear);
pi = 0.99*pi(+1) + 0.1*y + e;
y = y(+1) - (i - pi(+1));
i = g*pi;
@#if WALK
r1 = r1(-1) + e1;
@#if ROOTS == 2
r2 = r2(-1) + e2;
@#endif
@#endif
end;
shocks;
var e; stderr 1;
@#if WALK
var e1; stderr 1;
@#if ROOTS == 2
var e2; stderr 1;
@#endif
@#endif
end;
optim_weights;
pi 1;
y 1;
@#if WALK
r1 1;
@#endif
end;
osr_params g;
osr(order=1, irf=0, nograph, optim=('MaxIter', 3));

verbatim;
fprintf('CHECK objective at the end: %.6f, g = %.4f\n', oo_.osr.objective_function, oo_.osr.optim_params.g);
if @{WALK}
    fprintf('CHECK theoretical variance of r1 in stoch_simul: %g\n', oo_.var(strcmp('r1', M_.endo_names), strcmp('r1', M_.endo_names)));
end
end;
