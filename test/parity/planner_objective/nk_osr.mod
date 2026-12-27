/* The Ramsey case (Optimal_policy=1, Ramsey=1) of Dynare 7.2's examples/optimal_policy/nk_ramsey_osr.mod
 * (Christiano, Motto, Rostagno 2007, "Notes on Ramsey-Optimal Monetary Policy", section 2; implementation by
 * Johannes Pfeifer, Copyright (C) Dynare Team, GPL-3 or later), without the other cases, the long and TeX names.
 * The formula of C in the block is that of the example: it lacks the factor phi, so it solves the model only at pi = 1,
 * which is where the example starts.
 *   ORDER    order of stoch_simul (default 1); PERIODS: periods of stoch_simul (default 500, as the example)
 */
@#ifndef ORDER
@#define ORDER=1
@#endif
@#ifndef PERIODS
@#define PERIODS=500
@#endif
var C pi h Z R log_C log_h pi_ann R_ann r_real y_nat y_gap;
varexo epsilon;
parameters beta theta tau chi phi rho
;
beta=0.99;
theta=5;
phi=100;
rho=0.9;
tau=0;
chi=1;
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
    pi=(R+1)*beta;
    C=sqrt((1+1/theta*((1-beta)*(pi-1)*pi-(tau-1/(theta-1))*(1-theta)))/(chi*(1+phi/2*(pi-1)^2)));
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
    R=1/beta-1;
end;
shocks;
    var epsilon = 0.01^2;
end;
planner_objective log(C)-chi/2*h^2;
ramsey_model(instruments=(R),planner_discount=beta,planner_discount_latex_name=$\beta$);
stoch_simul(order=@{ORDER},irf=0,periods=@{PERIODS},nograph) pi_ann log_h R_ann log_C Z r_real;
evaluate_planner_objective;
