// Reduced copy of test/models/DSGE_mod/Ireland_2004/Ireland_2004.mod, written by make_models.py; do not edit.
// What was dropped: reduction.txt.

var a ${a}$ (long_name='preference shock')
    e ${e}$ (long_name='cost push shock')
    z ${az}$ (long_name='TFP shock')
    x ${x}$ (long_name='output gap')
    pihat ${\hat p}$ (long_name='inflation deviation from trend')
    yhat ${\hat y}$ (long_name='output deviations from trend')
    ghat ${\hat g}$ (long_name='output growth')
    rhat ${\hat r}$ (long_name='interest deviations from trend')
    gobs ${g^{obs}}$ (long_name='observed output growth')
    robs ${r^{obs}}$ (long_name='observed interest deviations from trend')
    piobs ${\pi^{obs}}$ (long_name='observed inflation deviations from trend')
    r_annual ${r^{ann}}$ (long_name='annualized interest rate')
    pi_annual ${\pi^{ann}}$ (long_name='annualized inflation rate')
        ;

varexo eps_a ${\varepsilon_a}$ (long_name='preference innovation')
        eps_e ${\varepsilon_e}$ (long_name='cost push innovation')
        eps_z ${\varepsilon_z}$ (long_name='TFP innovation')
        eps_r ${\varepsilon_r}$ (long_name='monetary policy innovation')
        ;

parameters beta ${\beta}$ (long_name= 'discount factor')
        alpha_x ${\alpha}$
        alpha_pi ${\alpha_\pi}$
        rho_a ${\rho_a}$
        rho_e ${\rho_e}$
        omega ${\omega}$
        psi ${\psi}$
        rho_pi ${\rho_\pi}$ (long_name= 'inflation feedback')
        rho_g ${\rho_g}$ (long_name= 'output growth feedback')
        rho_x ${\rho_x}$ (long_name= 'output gap feedback')
        ;

beta = 0.99;

psi = 0.1;

omega=0.0581;

alpha_x = 0.00001;

alpha_pi = 0.00001;

rho_pi = 0.3866;

rho_g = 0.3960;

rho_x= 0.1654;

rho_a= 0.9048;

rho_e= 0.9907;

model(linear);
[tag='temporary preference shock (15)']
a=rho_a*a(-1)+eps_a; 
[tag='temporary cost-push shock (16)']
e=rho_e*e(-1)+eps_e; 
[tag='technology shock (17)']
z=eps_z;
[tag='New Keynesian IS curve (23)']
x=alpha_x*x(-1)+(1-alpha_x)*x(+1)-(rhat-pihat(+1))+(1-omega)*(1-rho_a)*a;
[tag='New Keynesian PC curve (24)']
pihat=beta*(alpha_pi*pihat(-1)+(1-alpha_pi)*pihat(+1))+psi*x-e; 
[tag='output gap (20)']
x=yhat-omega*a;
[tag='growth rate of output (21)']
ghat=yhat-yhat(-1)+z; 
[tag='policy rule (22)']
rhat-rhat(-1)=rho_pi*pihat+rho_g*ghat+rho_x*x+eps_r;
[tag='observation equation g']
gobs=ghat;
[tag='observation equation r']
robs=rhat;
[tag='observation equation pi']
piobs=pihat;
[tag='definition annualized interest rate']
r_annual=4*rhat;
[tag='definition annualized inflation rate']
pi_annual=4*pihat;        
end;

shocks;
    var eps_a; stderr 0.0302;
    var eps_e; stderr 0.0002;
    var eps_z; stderr 0.0089;
    var eps_r; stderr 0.0028;
end;
