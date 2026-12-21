// Reduced copy of test/models/DSGE_mod/Stock_SIR_2020/Stock_SIR_2020.mod, written by make_models.py; do not edit.
// What was dropped: reduction.txt.

var S                   $S$                     (long_name='population share of susceptible')
    I                   $I$                     (long_name='population share of infected')
    R                   $R$                     (long_name='population share of recovered')
    P_I_given_symptoms  ${P(I|Symptomatic)}$    (long_name='probability of infection given symptoms')
    P_symptomatic       ${P(Symptomatic)}$      (long_name='probability of being symptomatic')
    R_0                 ${R_0)}$                (long_name='basic reproduction number')
    Total_infected      ${I+R}$                 (long_name='total number of infected')
    P_I_and_Symptoms    ${P(I and S)}$          (long_name='Share of infected and symptomatic')
    junk                ${junk}$                (long_name='dummy forward-looking variable')
;

varexo beta
;

parameters
N_total     ${N}$               (long_name='Total population')
gamma       ${\gamma}$          (long_name='recovery rate')
pi_a        ${\pi_a}$           (long_name='share of asymptomatic')
s_0         ${s_0}$             (long_name='baseline rate of symptoms')
;

gamma=0.55;

pi_a=0.3;

s_0=0.02;

N_total=329000000;

model;
[mcp='S>0',name='LOM susceptible']
S-S(-1)=-beta*I(-1)*S(-1);
[mcp='R<1',name='LOM recovered']
R-R(-1)=gamma*I(-1);
[mcp='I<1',name='LOM infected']
I-I(-1)=beta*I(-1)*S(-1)-gamma*I(-1);
[name='Definition total number of people ever infected']
P_I_given_symptoms=(1-pi_a)*I/P_symptomatic;
[name='Share of people showing symptoms']
P_symptomatic=P_I_and_Symptoms+s_0*(S+R);
[name='Definition number of people infected and symptomatic']
P_I_and_Symptoms=(1-pi_a)*I;
[name='Definition total number of people ever infected']
Total_infected=I+R;
[name='Definition basic reproduction number']
R_0=beta/gamma;
[name='dummy equation to work around Dynare limitation']
junk=junk(+1);
end;

initval;
I=50/N_total;
R=0/N_total;
S=1-I-R;
beta=2.1;
P_I_and_Symptoms=(1-pi_a)*I;
P_symptomatic=P_I_and_Symptoms+s_0*(S+R);
R_0=beta/gamma;
end;
