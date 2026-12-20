// Caldara, Fernandez-Villaverde, Rubio-Ramirez and Yao (2012), Computing DSGE models with recursive preferences and
// stochastic volatility, in the DSGE_mod version of Johannes Pfeifer (test/models/DSGE_mod/Caldara_et_al_2012/Caldara_et_al_2012.mod,
// GPL-3, see there for the full header). Cleaned for test/parity/stoch_simul (README.md): the macro variable extreme_calibration
// is fixed at 0 (the @#if branch is expanded), no steady/check/stoch_simul/verbatim/plot code. Order 2 and 3 were what the
// original file used (stoch_simul(order=2) and stoch_simul(order=3), periods=100000).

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
nu = 0.362184314170512;  % typo in paper; fixed nu so that l=1/3 (according to their Fortran codes)
zeta = 0.3;
delta = 0.0196;
lambda = 0.95;

    psi = 0.5;
    gamma = 5;
    sigma_bar = log(0.007); % typo in paper; not log(sigma)=exp0.007
    eta=0.06;

rho=0.9;


model;
#theta = (1 - gamma)/(1 - (1/psi));
// Define Value function
V = ((1-beta)*((c^nu)*((1-l)^(1-nu)))^((1-gamma)/theta) + beta*s^(1/theta))^(theta/(1-gamma));

// Define an auxiliary variable s that captures E_t[V(+1)^sigma]
s =V(+1)^(1-gamma);

// Euler equation: was wrong in paper as labor term was missing
1 = beta*(((1-l(+1))/(1-l))^(1-nu)*(c(+1)/c)^nu)^((1-gamma)/theta)*c/c(+1)
    *((V(+1)^(1-gamma))/s)^(1-(1/theta))*(zeta*exp(z(+1))*k^(zeta-1)*l(+1)^(1-zeta) + 1 - delta); 

//define net return to capital
E_t_R_k=zeta*exp(z(+1))*k^(zeta-1)*l(+1)^(1-zeta) - delta;

//define expected value of stochastic discount factor
E_t_SDF_plus_1=beta*(((1-l(+1))/(1-l))^(1-nu)*(c(+1)/c)^nu)^((1-gamma)/theta)*c/c(+1)
    *((V(+1)^(1-gamma))/s)^(1-(1/theta));

//define net risk-free rate
R_f=(1/E_t_SDF_plus_1-1);
    
// Labor supply FOC
((1-nu)/nu)*(c/(1-l)) = (1-zeta)*exp(z)*(k(-1)^(zeta))*(l^(-zeta)); 

//Budget constraint
c +invest = exp(z)*(k(-1)^(zeta))*(l^(1-zeta));

// Law of motion of capital
k = (1-delta)*k(-1) + invest;

// Technology shock
z = lambda*z(-1) + exp(sigma)*e; 

// Output definition
y = exp(z)*(k(-1)^(zeta))*(l^(1-zeta));

// LOM Volatility
sigma=(1-rho)*sigma_bar+rho*sigma(-1)+eta*omega;
end;


steady_state_model;
%%steady state according to appendix, but not actually used; use this for
%%changing parameter that affect steady state, while keeping nu constant
%Omega=(1/zeta*(1/beta-(1-delta)))^(1/(zeta-1));
%Phi=nu/(1-nu)*(1-zeta)*Omega^zeta;
%l=Phi/(Omega^zeta-delta*Omega+Phi);
%k=Phi*Omega/(Omega^zeta-delta*Omega+Phi);
%c = k^zeta*l^(1-zeta)-delta*k;

%%steady state actually used; sets labor to 1/3 and adjusts nu accordingly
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
