// Reduced copy of test/models/DSGE_mod/Gali_2008/Gali_2008_chapter_5_commitment.mod, written by make_models.py; do not edit.
// What was dropped: reduction.txt.

var pi ${\pi}$ (long_name='inflation')
    y_gap ${tilde y}$ (long_name='output gap')
    y_nat ${y^{nat}}$ (long_name='natural output')
    y ${y}$ (long_name='output')
    r_e  ${r^{e}}$ (long_name='efficient interest rate')
    y_e  ${y^{nat}}$ (long_name='efficient output') 
    x ${x}$ (long_name='welfare-relevant output gap')
    r_nat ${r^{nat}}$ (long_name='natural interest rate')
    r_real ${r^r}$ (long_name='real interest rate')     
    i ${i}$ (long_name='nominal interest rate')
    n ${n}$ (long_name='hours worked')
    m_growth_ann ${\Delta m}$ (long_name='money growth')
    u ${u}$ (long_name='AR(1) cost push shock process')
    a  ${a}$ (long_name='AR(1) technology shock process')
    r_real_ann ${r^{r,ann}}$ (long_name='annualized real interest rate')
    i_ann ${i^{ann}}$ (long_name='annualized nominal interest rate')
    r_nat_ann ${r^{nat,ann}}$ (long_name='annualized natural interest rate')
    pi_ann ${\pi^{ann}}$ (long_name='annualized inflation rate')
    p ${p}$ (long_name='price level')
    ;

varexo eps_a ${\varepsilon_a}$   (long_name='technology shock')
       eps_u ${\varepsilon_u}$   (long_name='cost push shock');

parameters alppha ${\alpha}$ (long_name='capital share')
    betta ${\beta}$ (long_name='discount factor')
    rho_a ${\rho_a}$ (long_name='autocorrelation technology shock')
    rho_u ${\rho_{u}}$ (long_name='autocorrelation cost push shock')
    siggma ${\sigma}$ (long_name='log utility')
    phi ${\phi}$ (long_name='unitary Frisch elasticity')
    phi_y ${\phi_{y}}$ (long_name='output feedback Taylor Rule')
    eta ${\eta}$ (long_name='semi-elasticity of money demand')
    epsilon ${\epsilon}$ (long_name='demand elasticity')
    theta ${\theta}$ (long_name='Calvo parameter')
    ;

siggma = 1;

phi=1;

phi_y  = .5/4;

theta=2/3;

rho_u = 0;

rho_a  = 0.9;

betta = 0.99;

eta  =4;

alppha=1/3;

epsilon=6;

model; 

#Omega=(1-alppha)/(1-alppha+alppha*epsilon);  
#psi_n_ya=(1+phi)/(siggma*(1-alppha)+phi+alppha); 
#lambda=(1-theta)*(1-betta*theta)/theta*Omega; 
#kappa=lambda*(siggma+(phi+alppha)/(1-alppha));  
#alpha_x=kappa/epsilon; 
#phi_pi=(1-rho_u)*kappa*siggma/(alpha_x)+rho_u; 

r_e=siggma*(y_e(+1)-y_e);

y_e=psi_n_ya*a;

y_gap=x+(y_e-y_nat);

pi=betta*pi(+1)+kappa*x + u;

x=-1/siggma*(i-pi(+1)-r_e)+x(+1);

r_nat=siggma*psi_n_ya*(a(+1)-a);

r_real=i-pi(+1);

y_nat=psi_n_ya*a;

y_gap=y-y_nat;

u=rho_u*u(-1)+eps_u;

a=rho_a*a(-1)+eps_a;

y=a+(1-alppha)*n;

m_growth_ann=4*(y-y(-1)-eta*(i-i(-1))+pi);

i_ann=4*i;

r_real_ann=4*r_real;

r_nat_ann=4*r_nat;

pi_ann=4*pi;

pi=p-p(-1);


end;

shocks;
var eps_u = 1;
end;

planner_objective pi^2 +(((1-theta)*(1-betta*theta)/theta*((1-alppha)/(1-alppha+alppha*epsilon)))*(siggma+(phi+alppha)/(1-alppha)))/epsilon*y_gap^2;

ramsey_model(instruments=(i),planner_discount=betta);
