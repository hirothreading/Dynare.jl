// Reduced copy of test/models/DSGE_mod/Caldara_et_al_2012/Caldara_et_al_2012.mod, written by make_models.py; do not edit.
// What was dropped: reduction.txt.

var V $V$
    y $y$
    c $c$
    k $k$
    invest $i$
    l $l$
    z $z$
    s $s$
    E_t_SDF_plus_1 ${E_t(SDF_{t+1}}$
    sigma $\sigma$
    E_t_R_k ${E_t(R^k_{t+1})}$
    R_f ${R^f}$;

varexo e $\varepsilon$
    omega $\omega$;

parameters beta $\beta$
    gamma $\gamma$
    delta $\delta$
    nu $\nu$
    psi $\psi$
    lambda $\lambda$
    zeta $\zeta$
    rho $\rho$
    sigma_bar ${\bar \sigma}$
    eta $\eta$;

beta = 0.991;

nu = 0.362184314170512;

zeta = 0.3;

delta = 0.0196;

lambda = 0.95;

psi = 0.5;

gamma = 40;

sigma_bar = log(0.021);

eta=0.1;

rho=0.9;

model;
#theta = (1 - gamma)/(1 - (1/psi));

V = ((1-beta)*((c^nu)*((1-l)^(1-nu)))^((1-gamma)/theta) + beta*s^(1/theta))^(theta/(1-gamma));

s =V(+1)^(1-gamma);

1 = beta*(((1-l(+1))/(1-l))^(1-nu)*(c(+1)/c)^nu)^((1-gamma)/theta)*c/c(+1)
    *((V(+1)^(1-gamma))/s)^(1-(1/theta))*(zeta*exp(z(+1))*k^(zeta-1)*l(+1)^(1-zeta) + 1 - delta); 

E_t_R_k=zeta*exp(z(+1))*k^(zeta-1)*l(+1)^(1-zeta) - delta;

E_t_SDF_plus_1=beta*(((1-l(+1))/(1-l))^(1-nu)*(c(+1)/c)^nu)^((1-gamma)/theta)*c/c(+1)
    *((V(+1)^(1-gamma))/s)^(1-(1/theta));

R_f=(1/E_t_SDF_plus_1-1);
    

((1-nu)/nu)*(c/(1-l)) = (1-zeta)*exp(z)*(k(-1)^(zeta))*(l^(-zeta)); 

c +invest = exp(z)*(k(-1)^(zeta))*(l^(1-zeta));

k = (1-delta)*k(-1) + invest;

z = lambda*z(-1) + exp(sigma)*e; 

y = exp(z)*(k(-1)^(zeta))*(l^(1-zeta));

sigma=(1-rho)*sigma_bar+rho*sigma(-1)+eta*omega;
end;

steady_state_model;








l = 1/3;
k = ((1-beta*(1-delta))/(zeta*beta))^(1/(zeta-1))*l;
c = k^zeta*l^(1-zeta)-delta*k;
nu = c/((1-zeta)*k^zeta*l^(-zeta)*(1-l)+c);
invest = k^zeta*l^(1 - zeta) - c;
V=c^nu*(1-l)^(1-nu);
s = V^(1-gamma);
z = 0;
y=k^zeta*l^(1-zeta);
E_t_SDF_plus_1=beta;
sigma=sigma_bar;
E_t_R_k=zeta*k^(zeta-1)*l^(1-zeta) - delta;
R_f=1/E_t_SDF_plus_1-1;
end;

shocks;
var e; stderr 1;
var omega; stderr 1;
end;
