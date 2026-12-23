// Lines 1-396 of test/models/DSGE_mod/SGU_2003/SGU_2003.mod (DSGE_mod snapshot, see its SOURCE.md), unchanged
// (model 5, the nonstationary small open economy: debt d follows a random walk), then steady, its shocks
// block and a stoch_simul without graphs and with every moment instead of the file's MATLAB code (README.md).
/*
 * This file replicates the model studied in:
 * Schmitt-Grohé, Stephanie and Uribe, Martín (2003): "Closing small open economy 
 * models", Journal of International Economics, 61, pp. 163-185.
 * 
 * It provides a replication code for the main results of the original paper  
 * for Models 1 (debt elastic interest rate) to 4 (portfolio holding costs). 
 *
 * Notes:
 * - This file has been tested with Dynare 4.4.3
 * - SGU on page 169 define the trade balance as 1-(c+i)/y. This in principle neglects the resource costs 
 *      imposed by capital adjustment costs (thanks to Sidney Caetano for pointing this out). The present mod-
 *      file therefore uses the correct definition     
 *          tb_y = 1-(c+i+(phi/2)*(k-k(-1))^2)/y;
 *      Note that this change does not affect any of the results presented in the paper, because they were obtained at first order
 *      and the first order derivative of this term is 0.
 * - Thanks go to Camilo Marchesini for spotting a mistake.
 *   
 * This implementation was written by Johannes Pfeifer. If you spot any mistakes, 
 * email me at jpfeifer@gmx.de.
 * Please note that the following copyright notice only applies to this Dynare 
 * implementation of the model.
 */

/*
 * Copyright (C) 2015-2023 Johannes Pfeifer
 *
 * This is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * It is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * For a copy of the GNU General Public License,
 * see <http://www.gnu.org/licenses/>.
 */

% Endogenous discount factor
@#define model1 =0
% Endogenous discount factor without internalization
@#define model1a =0
%debt elastic interest rate premium
@#define model2 =0
%portfolio holding costs
@#define model3 =0 
%Complete markets
@#define model4 =0 
%nonstationary model
@#define model5 =1 

var  c h y i k a lambda ${\lambda}$ util;  
varexo e;                                    
                                             
parameters  gamma ${\gamma}$
            omega ${\omega}$
            rho ${\gamma}$
            sigma_tfp ${\sigma_{a}}$
            delta ${\delta}$
            psi_1 ${\psi_1}$
            psi_2 ${\psi_2}$
            alpha ${\alpha}$
            phi ${\phi}$
            psi_3 ${\psi_3}$
            psi_4 ${\psi_4}$
            r_bar ${\bar r}$
            d_bar ${\bar d}$;
            
%Table 1
gamma  = 2; %risk aversion
omega  = 1.455; %Frisch-elasticity parameter
psi_1  = 0; %set in steady state %elasticity discount factor w.r.t. to arguments of utility function
alpha  = 0.32; %labor share
phi    = 0.028; %capital adjustment cost parameter
r_bar    = 0.04; %world interest rate		
delta  = 0.1; %depreciation rate
rho    = 0.42; %autocorrelation TFP 
sigma_tfp = 0.0129; %standard deviation TFP

%Table 2
psi_2    = 0.000742;
d_bar  = 0.7442;


psi_3  = 0.00074; 
psi_4  = 0; %set in steady state; parameter complete markets case


@#if model1 == 1
var d tb_y, ca_y, r beta_fun, eta;   

model;
    [name='Eq. (4), Evolution of debt']
    d = (1+exp(r(-1)))*d(-1)- exp(y)+exp(c)+exp(i)+(phi/2)*(exp(k)-exp(k(-1)))^2;
    [name='Eq. (5), Production function']
    exp(y) = exp(a)*(exp(k(-1))^alpha)*(exp(h)^(1-alpha));
    [name='Eq. (6), Law of motion for capital']
    exp(k) = exp(i)+(1-delta)*exp(k(-1)); 

    [name='Eq. (8), Euler equation']
    exp(lambda)= beta_fun*(1+exp(r))*exp(lambda(+1)); 
    [name='Eq. (9), Definition marginal utility']
    exp(lambda)=(exp(c)-((exp(h)^omega)/omega))^(-gamma)-eta*(-psi_1*(1+exp(c)-omega^(-1)*exp(h)^omega)^(-psi_1-1));  
    [name='Eq. (10), Law of motion Lagrange mulitplier on discount factor equation']
    eta=-util(+1)+eta(+1)*beta_fun(+1);
    [name='Eq. (11), Labor FOC']
    ((exp(c)-(exp(h)^omega)/omega)^(-gamma))*(exp(h)^(omega-1)) + 
        eta*(-psi_1*(1+exp(c)-omega^(-1)*exp(h)^omega)^(-psi_1-1)*(-exp(h)^(omega-1))) = exp(lambda)*(1-alpha)*exp(y)/exp(h); 
    [name='Eq. (12), Investment FOC']
    exp(lambda)*(1+phi*(exp(k)-exp(k(-1)))) = beta_fun*exp(lambda(+1))*(alpha*exp(y(+1))/exp(k)+1-delta+phi*(exp(k(+1))-exp(k))); 
    [name='Eq. (14), Law of motion for TFP']
    a = rho*a(-1)+sigma_tfp*e; 

    [name='Definition endogenous discount factor, p. 168']
    beta_fun =(1+exp(c)-omega^(-1)*exp(h)^omega)^(-psi_1);
    [name='Definition felicity function']    
    util=(((exp(c)-omega^(-1)*exp(h)^omega)^(1-gamma))-1)/(1-gamma);
    [name='9. Eq. (23), country interest rate']
    exp(r) = r_bar;

    [name='11. p. 169, Definition of trade balance to ouput ratio']
    tb_y = 1-((exp(c)+exp(i)+(phi/2)*(exp(k)-exp(k(-1)))^2)/exp(y));
    ca_y = (1/exp(y))*(d(-1)-d);                                   
end;

steady_state_model;
    r     = log(r_bar);
    d     = d_bar;
    h     = log(((1-alpha)*(alpha/(r_bar+delta))^(alpha/(1-alpha)))^(1/(omega-1)));
    k     = log(exp(h)/(((r_bar+delta)/alpha)^(1/(1-alpha))));
    y     = log((exp(k)^alpha)*(exp(h)^(1-alpha)));
    i     = log(delta*exp(k));
    c     = log(exp(y)-exp(i)-r_bar*d);
    tb_y    = 1-((exp(c)+exp(i))/exp(y));
    util=(((exp(c)-omega^(-1)*exp(h)^omega)^(1-gamma))-1)/(1-gamma);
    psi_1=-log(1/(1+r_bar))/(log((1+exp(c)-omega^(-1)*exp(h)^omega)));
    beta_fun =(1+exp(c)-omega^(-1)*exp(h)^omega)^(-psi_1);
    eta=-util/(1-beta_fun);
    lambda=log((exp(c)-((exp(h)^omega)/omega))^(-gamma)-eta*(-psi_1*(1+exp(c)-omega^(-1)*exp(h)^omega)^(-psi_1-1)));
    a     = 0;
    ca_y    = 0;
end;

@# endif

@#if model1a == 1
var d tb_y, ca_y, r beta_fun;   

model;
    [name='Eq. (4), Evolution of debt']
    d = (1+exp(r(-1)))*d(-1)- exp(y)+exp(c)+exp(i)+(phi/2)*(exp(k)-exp(k(-1)))^2;
    [name='Eq. (5), Production function']
    exp(y) = exp(a)*(exp(k(-1))^alpha)*(exp(h)^(1-alpha));
    [name='Eq. (6), Law of motion for capital']
    exp(k) = exp(i)+(1-delta)*exp(k(-1)); 

    [name='Eq. (17), Euler equation']
    exp(lambda)= beta_fun*(1+exp(r))*exp(lambda(+1)); 
    [name='Eq. (18), Definition marginal utility']
    exp(lambda)=(exp(c)-((exp(h)^omega)/omega))^(-gamma);  
    [name='Eq. (11), Labor FOC']
    ((exp(c)-(exp(h)^omega)/omega)^(-gamma))*(exp(h)^(omega-1))= exp(lambda)*(1-alpha)*exp(y)/exp(h); 
    [name='Eq. (12), Investment FOC']
    exp(lambda)*(1+phi*(exp(k)-exp(k(-1)))) = beta_fun*exp(lambda(+1))*(alpha*exp(y(+1))/exp(k)+1-delta+phi*(exp(k(+1))-exp(k))); 
    [name='Eq. (14), Law of motion for TFP']
    a = rho*a(-1)+sigma_tfp*e; 

    [name='Definition endogenous discount factor, p. 168']
    beta_fun =(1+exp(c)-omega^(-1)*exp(h)^omega)^(-psi_1);
    [name='Definition felicity function']    
    util=(((exp(c)-omega^(-1)*exp(h)^omega)^(1-gamma))-1)/(1-gamma);
    [name='Eq. (23), country interest rate']
    exp(r) = r_bar;

    [name='p. 169, Definition of trade balance to ouput ratio']
    tb_y = 1-((exp(c)+exp(i)+(phi/2)*(exp(k)-exp(k(-1)))^2)/exp(y));
    [name='Definition of current account to ouput ratio']
    ca_y = (1/exp(y))*(d(-1)-d);                                   
end;

steady_state_model;
    r     = log(r_bar);        
    d     = d_bar;
    h     = log(((1-alpha)*(alpha/(r_bar+delta))^(alpha/(1-alpha)))^(1/(omega-1)));
    k     = log(exp(h)/(((r_bar+delta)/alpha)^(1/(1-alpha))));
    y     = log((exp(k)^alpha)*(exp(h)^(1-alpha)));
    i     = log(delta*exp(k));
    c     = log(exp(y)-exp(i)-r_bar*d);
    tb_y    = 1-((exp(c)+exp(i))/exp(y));
    util=(((exp(c)-omega^(-1)*exp(h)^omega)^(1-gamma))-1)/(1-gamma);
    psi_1=-log(1/(1+r_bar))/(log((1+exp(c)-omega^(-1)*exp(h)^omega)));
    beta_fun =(1+exp(c)-omega^(-1)*exp(h)^omega)^(-psi_1);
    lambda= log((exp(c)-((exp(h)^omega)/omega))^(-gamma));
    a     = 0;
    ca_y    = 0;
end;

@# endif

@#if model2 == 1
var d tb_y, ca_y, r riskpremium;
parameters beta ${\beta}$;

model;
    [name='Eq. (4), Evolution of debt']
    d = (1+exp(r(-1)))*d(-1)- exp(y)+exp(c)+exp(i)+(phi/2)*(exp(k)-exp(k(-1)))^2;
    [name='Eq. (5), Production function']
    exp(y) = exp(a)*(exp(k(-1))^alpha)*(exp(h)^(1-alpha));
    [name='Eq. (6), Law of motion for capital']
    exp(k) = exp(i)+(1-delta)*exp(k(-1)); 

    [name='Eq. (24), Euler equation']
    exp(lambda)= beta*(1+exp(r))*exp(lambda(+1)); 
    [name='Eq. (25), Definition marginal utility']
    (exp(c)-((exp(h)^omega)/omega))^(-gamma)   = exp(lambda);  
    [name='Eq. (26), Labor FOC']
    ((exp(c)-((exp(h)^omega)/omega))^(-gamma))*(exp(h)^(omega-1))  = exp(lambda)*(1-alpha)*exp(y)/exp(h); 
    [name='Eq. (27), Investment FOC']
    exp(lambda)*(1+phi*(exp(k)-exp(k(-1)))) = beta*exp(lambda(+1))*(alpha*exp(y(+1))/exp(k)+1-delta+phi*(exp(k(+1))-exp(k))); 
    [name='Eq. (14), Law of motion for TFP']
    a = rho*a(-1)+sigma_tfp*e; 
    [name='Eq. (23), country interest rate']
    exp(r) = r_bar+riskpremium;
    [name='p. 171 below Eq. (28), definition risk premia']
    riskpremium = psi_2*(exp(d-d_bar)-1);

    [name='p. 169, Definition of trade balance to ouput ratio']
    tb_y = 1-((exp(c)+exp(i)+(phi/2)*(exp(k)-exp(k(-1)))^2)/exp(y));
    ca_y = (1/exp(y))*(d(-1)-d);                                   
    [name='Definition felicity function']    
    util=(((exp(c)-omega^(-1)*exp(h)^omega)^(1-gamma))-1)/(1-gamma);
end;

steady_state_model;
    beta  = 1/(1+r_bar);
    r     = log((1-beta)/beta);
    d     = d_bar;
    h     = log(((1-alpha)*(alpha/(r_bar+delta))^(alpha/(1-alpha)))^(1/(omega-1)));
    k     = log(exp(h)/(((r_bar+delta)/alpha)^(1/(1-alpha))));
    y     = log((exp(k)^alpha)*(exp(h)^(1-alpha)));
    i     = log(delta*exp(k));
    c     = log(exp(y)-exp(i)-r_bar*d);
    tb_y    = 1-((exp(c)+exp(i))/exp(y));
    util=(((exp(c)-omega^(-1)*exp(h)^omega)^(1-gamma))-1)/(1-gamma);
    lambda= log((exp(c)-((exp(h)^omega)/omega))^(-gamma));
    a     = 0;
    ca_y    = 0;
    riskpremium = 0;
end;

@# endif



@#if model3 == 1
var d tb_y, ca_y, r;
parameters beta ${\beta}$;

model;
    [name='Eq. (29), Evolution of debt']
    d = (1+exp(r(-1)))*d(-1)- exp(y)+exp(c)+exp(i)+(phi/2)*(exp(k)-exp(k(-1)))^2+psi_3/2*(d-d_bar)^2;
    [name='Eq. (5), Production function']
    exp(y) = exp(a)*(exp(k(-1))^alpha)*(exp(h)^(1-alpha));
    [name='Eq. (6), Law of motion for capital']
    exp(k) = exp(i)+(1-delta)*exp(k(-1)); 

    [name='Eq. (30),  Euler equation']
    exp(lambda)*(1-psi_3*(d-d_bar))= beta*(1+exp(r))*exp(lambda(+1)); 
    [name='Eq. (25), Definition marginal utility']
    (exp(c)-((exp(h)^omega)/omega))^(-gamma)   = exp(lambda);  
    [name='Eq. (26), Labor FOC']
    ((exp(c)-((exp(h)^omega)/omega))^(-gamma))*(exp(h)^(omega-1))  = exp(lambda)*(1-alpha)*exp(y)/exp(h); 
    [name='Eq. (27), Investment FOC']
    exp(lambda)*(1+phi*(exp(k)-exp(k(-1)))) = beta*exp(lambda(+1))*(alpha*exp(y(+1))/exp(k)+1-delta+phi*(exp(k(+1))-exp(k))); 
    [name='Eq. (14), Law of motion for TFP']
    a = rho*a(-1)+sigma_tfp*e; 
    [name='Eq. (13), country interest rate']
    exp(r) = r_bar;

    [name='p. 169, Definition of trade balance to ouput ratio']
    tb_y = 1-((exp(c)+exp(i)+(phi/2)*(exp(k)-exp(k(-1)))^2)/exp(y));
    ca_y = (1/exp(y))*(d(-1)-d); 
    [name='Definition felicity function']    
    util=(((exp(c)-omega^(-1)*exp(h)^omega)^(1-gamma))-1)/(1-gamma);
end;

steady_state_model;
    beta  = 1/(1+r_bar);
    r     = log((1-beta)/beta);
    d     = d_bar;
    h     = log(((1-alpha)*(alpha/(r_bar+delta))^(alpha/(1-alpha)))^(1/(omega-1)));
    k     = log(exp(h)/(((r_bar+delta)/alpha)^(1/(1-alpha))));
    y     = log((exp(k)^alpha)*(exp(h)^(1-alpha)));
    i     = log(delta*exp(k));
    c     = log(exp(y)-exp(i)-r_bar*d);
    tb_y    = 1-((exp(c)+exp(i))/exp(y));
    util=(((exp(c)-omega^(-1)*exp(h)^omega)^(1-gamma))-1)/(1-gamma);
    lambda= log((exp(c)-((exp(h)^omega)/omega))^(-gamma));
    a     = 0;
    ca_y    = 0;
end;

@# endif

@#if model4 == 1
    var tb_y;
parameters beta ${\beta}$;

model;
    [name='Eq. (5), Production function']
    exp(y) = exp(a)*(exp(k(-1))^alpha)*(exp(h)^(1-alpha));
    [name='Eq. (6), Law of motion for capital']
    exp(k) = exp(i)+(1-delta)*exp(k(-1)); 
    [name='Eq. (25), Definition marginal utility']
    (exp(c)-((exp(h)^omega)/omega))^(-gamma)   = exp(lambda);  
    [name='Eq. (26), Labor FOC']
    ((exp(c)-((exp(h)^omega)/omega))^(-gamma))*(exp(h)^(omega-1))  = exp(lambda)*(1-alpha)*exp(y)/exp(h); 
    [name='Eq. (27), Investment FOC']
    exp(lambda)*(1+phi*(exp(k)-exp(k(-1)))) = beta*exp(lambda(+1))*(alpha*exp(y(+1))/exp(k)+1-delta+phi*(exp(k(+1))-exp(k))); 
    [name='Eq. (35),  Euler equation']
    exp(lambda)= psi_4; 
    [name='Eq. (14), Law of motion for TFP']
    a = rho*a(-1)+sigma_tfp*e; 
    [name='p. 169, Definition of trade balance to ouput ratio']
    tb_y = 1-((exp(c)+exp(i)+(phi/2)*(exp(k)-exp(k(-1)))^2)/exp(y));
    [name='Definition felicity function']
    util=(((exp(c)-omega^(-1)*exp(h)^omega)^(1-gamma))-1)/(1-gamma);
end;

steady_state_model;
    beta  = 1/(1+r_bar);
    h     = log(((1-alpha)*(alpha/(r_bar+delta))^(alpha/(1-alpha)))^(1/(omega-1)));
    k     = log(exp(h)/(((r_bar+delta)/alpha)^(1/(1-alpha))));
    y     = log((exp(k)^alpha)*(exp(h)^(1-alpha)));
    i     = log(delta*exp(k));
    c     = 0.110602; %from incomplete markets case
    lambda= log((exp(c)-((exp(h)^omega)/omega))^(-gamma));
    psi_4=exp(lambda);
    tb_y    = 1-((exp(c)+exp(i))/exp(y));
    util=(((exp(c)-omega^(-1)*exp(h)^omega)^(1-gamma))-1)/(1-gamma);
    a     = 0;
end;

@# endif

@#if model5 == 1
var d tb_y, ca_y, r;
parameters beta ${\beta}$;

model;
    [name='Eq. (4), Evolution of debt']
    d = (1+exp(r(-1)))*d(-1)- exp(y)+exp(c)+exp(i)+(phi/2)*(exp(k)-exp(k(-1)))^2;
    [name='Eq. (5), Production function']
    exp(y) = exp(a)*(exp(k(-1))^alpha)*(exp(h)^(1-alpha));
    [name='Eq. (6), Law of motion for capital']
    exp(k) = exp(i)+(1-delta)*exp(k(-1)); 

    [name='Eq. (24), Euler equation']
    exp(lambda)= beta*(1+exp(r))*exp(lambda(+1)); 
    [name='Eq. (25), Definition marginal utility']
    (exp(c)-((exp(h)^omega)/omega))^(-gamma)   = exp(lambda);  
    [name='Eq. (26), Labor FOC']
    ((exp(c)-((exp(h)^omega)/omega))^(-gamma))*(exp(h)^(omega-1))  = exp(lambda)*(1-alpha)*exp(y)/exp(h); 
    [name='Eq. (27), Investment FOC']
    exp(lambda)*(1+phi*(exp(k)-exp(k(-1)))) = beta*exp(lambda(+1))*(alpha*exp(y(+1))/exp(k)+1-delta+phi*(exp(k(+1))-exp(k))); 
    [name='Eq. (14), Law of motion for TFP']
    a = rho*a(-1)+sigma_tfp*e; 
    [name='Eq. (23), country interest rate']
    exp(r) = r_bar;
    [name='p. 169, Definition of trade balance to ouput ratio']
    tb_y = 1-((exp(c)+exp(i)+(phi/2)*(exp(k)-exp(k(-1)))^2)/exp(y));
    ca_y = (1/exp(y))*(d(-1)-d);                                   
    [name='Definition felicity function']    
    util=(((exp(c)-omega^(-1)*exp(h)^omega)^(1-gamma))-1)/(1-gamma);
end;

steady_state_model;
    beta  = 1/(1+r_bar);
    r     = log((1-beta)/beta);
    d     = d_bar;
    h     = log(((1-alpha)*(alpha/(r_bar+delta))^(alpha/(1-alpha)))^(1/(omega-1)));
    k     = log(exp(h)/(((r_bar+delta)/alpha)^(1/(1-alpha))));
    y     = log((exp(k)^alpha)*(exp(h)^(1-alpha)));
    i     = log(delta*exp(k));
    c     = log(exp(y)-exp(i)-r_bar*d);
    tb_y    = 1-((exp(c)+exp(i))/exp(y));
    util=(((exp(c)-omega^(-1)*exp(h)^omega)^(1-gamma))-1)/(1-gamma);
    lambda= log((exp(c)-((exp(h)^omega)/omega))^(-gamma));
    a     = 0;
    ca_y    = 0;
end;

@# endif

steady;

shocks;
    var e; stderr 1;
end;

stoch_simul(order=1, irf=0, nograph, ar=3, contemporaneous_correlation, conditional_variance_decomposition=[1 4]);
