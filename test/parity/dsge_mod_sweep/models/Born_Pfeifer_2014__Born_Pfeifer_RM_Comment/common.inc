// Reduced copy of test/models/DSGE_mod/Born_Pfeifer_2014/Born_Pfeifer_RM_Comment.mod, written by make_models.py; do not edit.
// What was dropped: reduction.txt.

// inline MATLAB variables of the original file, declared as parameters by make_models.py
parameters replications estimation_replications;

replications = 10000;

estimation_replications = 200;

var sigma_r sigma_tb eps_r eps_tb X  D K lambda C H Y  I phi r NX NX_Y CA CA_Y NX_Y_quarterly;

varexo u_x u_tb u_r u_sigma_tb u_sigma_r;

predetermined_variables K D;

parameters r_bar rho_eps_r sigma_r_bar rho_sigma_r eta_r 
           rho_eps_tb sigma_tb_bar rho_sigma_tb eta_tb
            delta alppha nu rho_x betta
            Phi phipar sigma_x D_bar thetheta eta;

rho_eps_tb=0.95;

sigma_tb_bar=-8.06;

rho_sigma_tb=0.94;

eta_tb=0.13;

nu=5;

eta=1000;

delta=0.014;

alppha = 0.32;

rho_x=0.95;

rho_eps_r=0.97;

sigma_r_bar=-5.71;

rho_sigma_r=0.94;

eta_r=0.46;

r_bar=log(0.02);

betta = 1/(1+exp(r_bar));

Phi=0.001;

D_bar= 4;

phipar=95;

sigma_x=log(0.015);

thetheta=1;

model;
(exp(C))^-nu=exp(lambda);
exp(lambda)/(1+r)=exp(lambda)*Phi*((D(+1))-D_bar)+betta*exp(lambda(+1));
-exp(phi)+betta*((1-delta)*exp(phi(+1))+alppha*exp(Y(+1))/exp(K(+1))*exp(lambda(+1)))=0;
thetheta*exp(H)^eta=(1-alppha)*exp(Y)/exp(H)*exp(lambda);
exp(phi)*(1-phipar/2*((exp(I)-exp(I(-1)))/exp(I(-1)))^2-phipar*exp(I)/exp(I(-1))*((exp(I)-exp(I(-1)))/exp(I(-1))))+betta*exp(phi(+1))*phipar*(exp(I(+1))/exp(I))^2*((exp(I(+1))-exp(I))/exp(I))=exp(lambda);
exp(Y)=exp(K)^alppha*(exp(X)*exp(H))^(1-alppha);
X=rho_x*X(-1)+exp(sigma_x)*u_x;
exp(K(+1))=(1-delta)*exp(K)+(1-phipar/2*(exp(I)/exp(I(-1))-1)^2)*exp(I);
NX=exp(Y)-exp(C)-exp(I);
NX_Y=NX/exp(Y);
CA=D-D(+1);
CA_Y=CA/exp(Y);
NX_Y_quarterly=(NX+NX(-1)+NX(-2))/(exp(Y)+exp(Y(-1))+exp(Y(-2)));
exp(Y)-exp(C)-exp(I)=(D)-(D(+1))/(1+r)+Phi/2*((D(+1))-D_bar)^2;
r=exp(r_bar)+eps_tb+eps_r;
eps_tb=rho_eps_tb*eps_tb(-1)+exp(sigma_tb)*u_tb;   
sigma_tb=(1-rho_sigma_tb)*sigma_tb_bar+rho_sigma_tb*sigma_tb(-1)+eta_tb*u_sigma_tb;
eps_r=rho_eps_r*eps_r(-1)+exp(sigma_r)*u_r;   
sigma_r=(1-rho_sigma_r)*sigma_r_bar+rho_sigma_r*sigma_r(-1)+eta_r*u_sigma_r;
end;

initval;
sigma_tb=sigma_tb_bar;
sigma_r=sigma_r_bar;
eps_r=0;
eps_tb=0;
D=D_bar;

C=0.8779486025329908;
K=3.293280327636415;
lambda=-4.389743012664954;
H=-0.0037203652717462993;
phi=-4.389743012664954;
I=-0.9754176217303792;
Y=1.0513198564588924;
r=exp(r_bar);
NX=exp(Y)-exp(C)-exp(I); 
NX_Y=NX/exp(Y);
NX_Y_quarterly=NX_Y;
CA=0;
CA_Y=0;
end;

shocks;
var u_x; stderr 1;
var u_r; stderr 1;
var u_tb; stderr 1;
var u_sigma_tb; stderr 1;
var u_sigma_r; stderr 1;
end;
