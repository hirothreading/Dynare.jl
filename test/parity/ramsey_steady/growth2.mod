/* A small growth model written for this folder: the planner has two instruments (capital and hours), so the steady
 * state conditional on them is searched in two dimensions (dyn_ramsey_static.m calls dynare_solve, and the
 * residual is the QR projection of the first-order conditions).
 *   BLOCK=1  steady_state_model conditional on k and n; 0: numerical solution for all variables
 *   ORDER    order of the declarations: 1 (default): z first; 0: z last. With z last the first three first-order
 *            conditions (c, k, n) don't contain the multiplier of the third equation, and MATLAB's residual (the last
 *            row of the R factor of a QR decomposition without pivoting) is a constant: MATLAB finds no solution
 *   K0, N0   start values; ALGO: solve_algo of steady; TOLF, TOLX
 */
@#ifndef BLOCK
@#define BLOCK=1
@#endif
@#ifndef ORDER
@#define ORDER=1
@#endif
@#ifndef K0
@#define K0=8
@#endif
@#ifndef N0
@#define N0=0.7
@#endif
@#ifndef ALGO
@#define ALGO=4
@#endif
@#ifndef TOLF
@#define TOLF=6.055454452393343e-06
@#endif
@#ifndef TOLX
@#define TOLX=3.666852862501036e-11
@#endif
@#ifndef SIMUL
@#define SIMUL=1
@#endif
@#if ORDER
var z c k n y;
@#else
var c k n y z;
@#endif
varexo e;
parameters alpha delta rho beta chi eta;
alpha = 0.33;
delta = 0.1;
rho = 0.9;
beta = 0.96;
chi = 1.2;
eta = 1.5;
model;
y = exp(z)*k(-1)^alpha*n^(1-alpha);
c + k = y + (1-delta)*k(-1);
z = rho*z(-1) + e;
end;
@#if BLOCK
steady_state_model;
z = 0;
y = k^alpha*n^(1-alpha);
c = y - delta*k;
end;
@#endif
initval;
k = @{K0};
n = @{N0};
@#if !BLOCK
y = 1.4;
c = 0.9;
z = 0;
@#endif
end;
shocks;
var e; stderr 0.01;
end;
planner_objective ln(c) - chi*n^(1+eta)/(1+eta);
ramsey_model(instruments=(k,n), planner_discount=beta);
steady(solve_algo=@{ALGO}, tolf=@{TOLF}, tolx=@{TOLX});
@#if SIMUL
stoch_simul(order=1, irf=0, nograph);
@#endif
