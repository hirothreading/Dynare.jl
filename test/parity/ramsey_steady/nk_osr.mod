/* The Ramsey case (Optimal_policy=1, Ramsey=1) of Dynare 7.2's examples/optimal_policy/nk_ramsey_osr.mod
 * (Christiano, Motto, Rostagno 2007, "Notes on Ramsey-Optimal Monetary Policy", section 2; implementation by
 * Johannes Pfeifer, Copyright (C) Dynare Team, GPL-3 or later), without the other cases, the TeX names and the
 * commands after stoch_simul.
 *   R0       start value of the instrument R (default 1/beta-1, the solution)
 *   PARAM=1  the block also sets the parameter chi (hours of 1/3 in the efficient zero-inflation steady state)
 *   BAD      0: none; 1: the block does not solve the model; 2: NaN at the start; 3: complex at the start;
 *            4: the planner discount is NaN
 *   ORIG=1   the formula of C as in the installed example. It lacks the factor phi and so solves the firm's
 *            first-order condition only at pi = 1; ORIG=0 (default): with phi, right for every R
 */
@#ifndef PARAM
@#define PARAM=0
@#endif
@#ifndef ORIG
@#define ORIG=0
@#endif
@#ifndef BAD
@#define BAD=0
@#endif
@#ifndef SIMUL
@#define SIMUL=1
@#endif
var C pi h Z R log_C log_h pi_ann R_ann r_real y_nat y_gap;
varexo epsilon;
parameters beta theta tau chi phi rho
@#if BAD == 4
    nodisc
@#endif
;
beta=0.99;
theta=5;
phi=100;
rho=0.9;
tau=0;
chi=1;
@#if BAD == 4
nodisc=NaN;
@#endif
model;
    [name='Euler equation']
    1/(1+R)=beta*C/(C(+1)*pi(+1));
    [name='Firm FOC']
    (tau-1/(theta-1))*(1-theta)+theta*(chi*h*C/(exp(Z))-1)=phi*(pi-1)*pi-beta*phi*(pi(+1)-1)*pi(+1);
    [name='Resource constraint']
    C*(1+phi/2*(pi-1)^2)=exp(Z)*h;
    [name='TFP process']
    Z=rho*Z(-1)+epsilon;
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
steady_state_model;
    Z=0;
@#if PARAM
    chi=(theta-1)/theta*(1+tau)*9;
@#endif
    pi=(R+1)*beta;
@#if ORIG
    C=sqrt((1+1/theta*((1-beta)*(pi-1)*pi-(tau-1/(theta-1))*(1-theta)))/(chi*(1+phi/2*(pi-1)^2)));
@#else
    C=sqrt((1+1/theta*(phi*(1-beta)*(pi-1)*pi-(tau-1/(theta-1))*(1-theta)))/(chi*(1+phi/2*(pi-1)^2)));
@#endif
@#if BAD == 1
    C=1.01*C;
@#endif
@#if BAD == 2
    C=C+(pi-beta*(1+R))/R;
@#endif
@#if BAD == 3
    C=C+sqrt(R-0.02);
@#endif
    h=C*(1+phi/2*(pi-1)^2);
    log_C=log(C);
    log_h=log(h);
    pi_ann=4*log(pi);
    R_ann=4*R;
    r_real=4*log((1+R)/pi);
    y_nat=sqrt((theta-1)/theta*(1+tau)/chi);
    y_gap=log_C-log(y_nat);
end;
initval;
@#ifdef R0
    R=@{R0};
@#else
    R=1/beta-1;
@#endif
end;
shocks;
    var epsilon = 0.01^2;
end;
planner_objective log(C)-chi/2*h^2;
@#if BAD == 4
ramsey_model(instruments=(R),planner_discount=nodisc);
@#else
ramsey_model(instruments=(R),planner_discount=beta,planner_discount_latex_name=$\beta$);
@#endif
steady;
@#if SIMUL
stoch_simul(order=1,irf=0,nograph) pi_ann log_h R_ann log_C Z r_real;
@#endif
