// Reduced copy of test/models/DSGE_mod/Gali_2008/Gali_2008_chapter_2.mod, written by make_models.py; do not edit.
// What was dropped: reduction.txt.

var C ${C}$ (long_name='Consumption')
    W_real ${\frac{W}{P}}$ (long_name='Real Wage')
    Pi ${\Pi}$ (long_name='inflation')
    A  ${A}$   (long_name='AR(1) technology process')
    N ${N}$   (long_name='Hours worked')
    R ${R^n}$    (long_name='Nominal Interest Rate') 
    realinterest ${R^{r}}$ (long_name='Real Interest Rate')
    Y ${Y}$ (long_name='Output') 
    m_growth_ann ${\Delta M}$ (long_name='money growth');

varexo eps_A ${\varepsilon_A}$   (long_name='technology shock')
       eps_m ${\varepsilon_m}$ (long_name='monetary policy shock')
       ;

parameters alppha ${\alpha}$ (long_name='capital share')
    betta ${\beta}$ (long_name='discount factor')
    rho ${\rho}$ (long_name='autocorrelation technology shock')
    siggma ${\sigma}$ (long_name='log utility')
    phi ${\phi}$ (long_name='unitary Frisch elasticity')
    phi_pi ${\phi_{\pi}}$ (long_name='inflation feedback Taylor Rule')
    eta ${\eta}$ (long_name='semi-elasticity of money demand')
    ;

alppha=0.33;

betta=0.99;

rho=0.9;

siggma=1;

phi=1;

phi_pi=1.5;

eta  =4;

model;

W_real=C^siggma*N^phi;

1/R=betta*(C(+1)/C)^(-siggma)/Pi(+1);

A*N^(1-alppha)= C;

W_real=(1-alppha)*A*N^(-alppha);

realinterest=R/Pi(+1);

R=1/betta*Pi^phi_pi+eps_m;

C=Y;

log(A)=rho*log(A(-1))+eps_A;

m_growth_ann=4*(log(Y)-log(Y(-1))-eta*(log(R)-log(R(-1)))+log(Pi));
end;

shocks;
var eps_A; stderr 1;
var eps_m; stderr 1;
end;

steady_state_model;
A=1;
R=1/betta;
Pi=1;
realinterest=R;
N=(1-alppha)^(1/((1-siggma)*alppha+phi+siggma));
C=A*N^(1-alppha);
W_real=(1-alppha)*A*N^(-alppha);
Y=C;
m_growth_ann=0;
end;
