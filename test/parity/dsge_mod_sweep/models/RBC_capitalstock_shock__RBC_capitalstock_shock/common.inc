// Reduced copy of test/models/DSGE_mod/RBC_capitalstock_shock/RBC_capitalstock_shock.mod, written by make_models.py; do not edit.
// What was dropped: reduction.txt.

var y c k l z invest;

varexo eps_z eps_cap;

parameters beta psi delta alpha rho i_y k_y l_ss k_ss i_ss y_ss c_ss;

alpha   = 0.33;

i_y = 0.25;

k_y = 10.4;

rho     = 0.97;

model; 
  psi*exp(c)/(1-exp(l)) = (1-alpha)*exp(z)*(exp(k)/exp(l))^alpha;
  1/exp(c)= beta/exp(c(+1))*(alpha*exp(z(+1))*(exp(k(+1))/exp(l(+1)))^(alpha-1)+(1-delta));
  exp(k) = exp(-eps_cap)*(exp(invest(-1))+(1-delta)*exp(k(-1)));
  exp(y) = exp(z)*exp(k)^alpha*exp(l)^(1-alpha);
  z = rho*z(-1)+eps_z;
  exp(invest)=exp(y)-exp(c);
end;

steady_state_model;
    
    delta = i_y/k_y;
    beta = 1/(alpha/k_y+(1-delta));
    l_ss=0.33;
    k_ss = ((1/beta-(1-delta))/alpha)^(1/(alpha-1))*l_ss; 
    i_ss = delta*k_ss;
    y_ss=k_ss^alpha*l_ss^(1-alpha);
    c_ss = k_ss^(alpha)*l_ss^(1-alpha)-i_ss;
    psi=(1-alpha)*(k_ss/l_ss)^alpha*(1-l_ss)/c_ss;
    invest=log(i_ss);
    w = log((1-alpha)*y_ss/l_ss);
    r = 4*alpha*y_ss/k_ss;
    y = log(y_ss);
    k = log(k_ss);
    c = log(c_ss);
    l = log(l_ss);
    z = 0; 
    ghat =0;
end;

shocks;
var eps_z = 1;
var eps_cap = 1; 
end;
