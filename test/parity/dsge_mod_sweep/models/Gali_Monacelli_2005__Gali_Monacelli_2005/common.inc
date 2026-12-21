// Reduced copy of test/models/DSGE_mod/Gali_Monacelli_2005/Gali_Monacelli_2005.mod, written by make_models.py; do not edit.
// What was dropped: reduction.txt.

var pih ${\pi_h}$ (long_name='Domestic inflation')
    x $x$ (long_name='Output gap')
    y $y$ (long_name='Output')
    ynat ${\bar y}$ (long_name='Natural output')
    rnat ${\bar r}$ (long_name='Natural interest rate')
    r $r$ (long_name='Nominal interest rate')
    s $s$ (long_name='Terms of trade')
    pi ${\pi}$ (long_name='CPI inflation')
    p $p$ (long_name='CPI level')
    ph ${p_h}$ (long_name='Domestic price level')
    e $e$ (long_name='Exchange rate')
    ystar ${y^*}$ (long_name='World output')
    pistar ${\pi^{*}}$ (long_name='World inflation')
    n ${n}$ (long_name='Employment')
    nx ${nx}$ (long_name='Net Exports')
    real_wage ${w-p}$ (long_name='Real Wage')
    a $a$ (long_name='Risk aversion')
    c $c$ (long_name='Domestic consumption')
    deprec_rate $\Delta e_t$ (long_name='Nominal depr. rate')
    ;

varexo eps_star ${\varepsilon^{*}}$ (long_name='World output shock')
    eps_a ${\varepsilon^{a}}$ (long_name='World output shock');

parameters sigma $\sigma$ (long_name='risk aversion')
    eta $\eta$ (long_name='Substitution home foreign')
    gamma $\gamma$ (long_name='Substitution between foreign')
    phi $\varphi$ (long_name='Inverse Frisch elasticity')
    epsilon $\varepsilon$ (long_name='Elasticit of substitution')
    theta $\theta$ (long_name='Calvo parameter')
    beta $\beta$ (long_name='discount factor')
    alpha $\alpha$ (long_name='openness')
    phi_pi $\phi_\pi$ (long_name='Feedback Taylor rule inflation')
    rhoa $\rho_a$ (long_name='autocorrelation TFP')
    rhoy $\rho_y$ (long_name='autocorrelation foreign output')
;

sigma = 1;

eta = 1 ;

gamma = 1;

phi = 3;

epsilon = 6;

theta = 0.75;

beta  = 0.99;

alpha = 0.4;

phi_pi = 1.5;

rhoa = 0.9;

rhoy = 0.86;

model(linear);


#rho  = beta^(-1)-1;

#omega = sigma*gamma+(1-alpha)*(sigma*eta-1);

#sigma_a =sigma/((1-alpha)+alpha*omega);
#Theta=(sigma*gamma-1)+(1-alpha)*(sigma*eta-1);

#lambda = (1-(beta*theta))*(1-theta)/theta;

#kappa_a =lambda*(sigma_a+phi);

#Gamma = (1+phi)/(sigma_a+phi);
#Psi = -Theta*sigma_a/(sigma_a+phi);
[name='Equation (37), IS Curve']
x    = x(+1) - sigma_a^(-1)*(r - pih(+1) - rnat) ;                              
[name='Equation (36), Philips Curve']
pih  = beta * pih(+1)+ kappa_a*x;                                                
[name='Equation below (37)']
rnat = -sigma_a*Gamma*(1-rhoa)*a + alpha*sigma_a*(Theta+Psi)*(ystar(+1)-ystar);
[name='Equation (35), definition natural level of output']
ynat = Gamma*a + alpha*Psi*ystar;                                                 
[name='Equation above (35), definition output gap']
x    = y - ynat;                                                               
[name='Equation (29)']
y = ystar + sigma_a^(-1)*s;
[name='Equation (14)']
pi   = pih + alpha*(s-s(-1));
[name='Equation 15 (first difference)']
s    = s(-1) + e - e(-1) + pistar - pih;
[name='Constant world inflation, see p.724 (Given constant world prices)']
pistar = 0;
[name='Equation (22), employment']
y = a + n;
[name='Equation (31), net exports']
nx = alpha*(omega/sigma-1)*s;
[name='Equation (27), defines consumption']
y = c+alpha*omega/sigma*s;
[name='Above equation (11), defines real wage']
real_wage = sigma*c+phi*n;
[name='stochastic process for technology p. 723']
a    = rhoa*a(-1) + eps_a;
[name='stochastic process for foreign output p. 723']
ystar= rhoy*ystar(-1) + eps_star;

                [name='optimal policy']
                pih=0;
  
[name='definition consumer price level']
pi   = p - p(-1);
[name='definition domestic price level']
pih  = ph - ph(-1);
[name='definition nominal depreciation rate of exchange rate']
deprec_rate=e-e(-1);
end;

shocks;
var eps_a = 1; 
end;
