/* The model of Dynare's tests/optimal_policy/OSR/OSR_planner_objective.mod and of the installed example
 * examples/optimal_policy/nk_ramsey_osr.mod with -DRamsey=0 (Christiano, Motto, Rostagno 2007, "Notes on Ramsey-Optimal
 * Monetary Policy", section 2; implementation by Johannes Pfeifer, Copyright (C) 2019 Dynare Team, GPL-3 or later), without
 * the long and TeX names. The commands of each case are in cases.txt and are added at the end of this file. Switches:
 *   COSTPUSH  1: a cost-push shock u in the firm's condition and a reaction phi_y to the output gap in the rule, so that the
 *             optimal rule isn't at infinity
 *   BLOCK     1 (default): the block of the example, whose formula of C lacks the factor phi, so that it solves the model at pi = 1
 *             only; 2: with the factor phi, so that pi_star can be optimized; 0: no block, numerical steady state
 */
@#ifndef COSTPUSH
@#define COSTPUSH=0
@#endif
@#ifndef BLOCK
@#define BLOCK=1
@#endif
var C pi h Z R log_C log_h pi_ann R_ann r_real y_nat y_gap;
varexo epsilon;
@#if COSTPUSH
var u;
varexo e_u;
parameters phi_y;
phi_y = 0.1;
@#endif
parameters beta theta tau chi phi rho pi_star alpha;
beta=0.99;
theta=5;
phi=100;
rho=0.9;
alpha=1.5;
pi_star=1;
tau=0;
chi=1;
model;
    [name='Euler equation']
    1/(1+R)=beta*C/(C(+1)*pi(+1));
    [name='Firm FOC']
@#if COSTPUSH
    (tau-1/(theta-1))*(1-theta)+theta*(chi*h*C/(exp(Z))-1)+u=phi*(pi-1)*pi-beta*phi*(pi(+1)-1)*pi(+1);
    u=0.8*u(-1)+e_u;
@#else
    (tau-1/(theta-1))*(1-theta)+theta*(chi*h*C/(exp(Z))-1)=phi*(pi-1)*pi-beta*phi*(pi(+1)-1)*pi(+1);
@#endif
    [name='Resource constraint']
    C*(1+phi/2*(pi-1)^2)=exp(Z)*h;
    [name='TFP process']
    Z=rho*Z(-1)+epsilon;
    [name='Taylor rule']
@#if COSTPUSH
    R=pi_star/beta-1+alpha*(pi-pi_star)+phi_y*y_gap;
@#else
    R=pi_star/beta-1+alpha*(pi-pi_star);
@#endif
    [name='Definition log consumption']
    log_C=log(C);
    [name='Definition log hours worked']
    log_h=log(h);
    [name='Definition annualized inflation rate']
    pi_ann=4*log(pi);
    [name='Definition annualized nominal interest rate']
    R_ann=4*R;
    [name='Definition annualized real interest rate']
    r_real=4*log((1+R)/pi(+1));
    [name='Definition natural output']
    y_nat=exp(Z)*sqrt((theta-1)/theta*(1+tau)/chi);
    [name='output gap']
    y_gap=log_C-log(y_nat);
end;
@#if BLOCK
steady_state_model;
    Z=0;
    R=pi_star/beta-1;
    pi=(R+1)*beta;
@#if BLOCK == 2
    C=sqrt((1+1/theta*((1-beta)*phi*(pi-1)*pi-(tau-1/(theta-1))*(1-theta)))/(chi*(1+phi/2*(pi-1)^2)));
@#else
    C=sqrt((1+1/theta*((1-beta)*(pi-1)*pi-(tau-1/(theta-1))*(1-theta)))/(chi*(1+phi/2*(pi-1)^2)));
@#endif
    h=C*(1+phi/2*(pi-1)^2);
    log_C=log(C);
    log_h=log(h);
    pi_ann=4*log(pi);
    R_ann=4*R;
    r_real=4*log((1+R)/pi);
    y_nat=sqrt((theta-1)/theta*(1+tau)/chi);
    y_gap=log_C-log(y_nat);
@#if COSTPUSH
    u=0;
@#endif
end;
@#else
initval;
    Z=0; R=1/beta-1; pi=1; C=0.9; h=0.9; log_C=log(0.9); log_h=log(0.9); pi_ann=0; R_ann=4*(1/beta-1); r_real=4*log(1/beta);
    y_nat=0.9; y_gap=0;
end;
@#endif
shocks;
    var epsilon = 0.01^2;
@#if COSTPUSH
    var e_u; stderr 0.05;
@#endif
end;
