// Reduced copy of test/models/DSGE_mod/Ramsey_Cass_Koopmans/Ramsey_Cass_Koopmans.mod, written by make_models.py; do not edit.
// What was dropped: reduction.txt.

var C       ${C}$ (long_name='consumption')
    K       ${K}$ (long_name='capital')
    Y       ${Y}$ (long_name='output')
    invest  ${I}$ (long_name='investment')
    log_C       ${\log C}$ (long_name='log consumption')
    log_K       ${\log K}$ (long_name='log capital')
    log_Y       ${\log Y}$ (long_name='log output')
    log_invest  ${\log I}$ (long_name='log investment')
    g_K_aggregate       ${\Delta K}$ (long_name='Growth rate aggregate capital')
    g_K_per_capita      ${\Delta \tilde k}$ (long_name='Growth rate capital per capita')
    g_K_intensive       ${\Delta k}$ (long_name='Growth rate capital in intensive form')
    g_Y_aggregate       ${\Delta Y}$ (long_name='Growth rate aggregate output')
    g_Y_per_capita      ${\Delta \tilde Y}$ (long_name='Growth rate output per capita')
    g_Y_intensive       ${\Delta Y}$ (long_name='Growth rate output in intensive form')
        ;

varexo  A    ${A}$ (long_name='Labor augmenting technology')
        L    ${L}$ (long_name='Aggregate labor')
    ;

parameters alpha        ${\alpha}$      (long_name='capital share production function')
    beta                ${\beta}$       (long_name='discount factor')
    delta               ${\delta}$      (long_name='depreciation rate')
    n                   ${n}$           (long_name='population growth rate')
    g                   ${g}$           (long_name='technology growth rate')
    ;

alpha=0.3;

delta=0.1;

beta=0.99;

n=0.01;

g=0.02;

model;
    [name='Law of motion capital']
    K=(1-delta)*K(-1)+invest;
    [name='resource constraint']
    invest+C=Y;
    [name='behavioral rule savings']
    1/C=beta*1/C(+1)*(alpha*Y(+1)/K+(1-delta));
    [name='production function']
    Y=K(-1)^alpha*(A*L)^(1-alpha);
    [name='Definition log output']
    log_Y=log(Y);
    [name='Definition log consumption']
    log_C=log(C);
    [name='Definition log investment']
    log_invest=log(invest);
    [name='Definition capital decided upon today']
    log_K=log(K);
    [name='Definition aggregate capital growth rate']
    g_K_aggregate=(K-K(-1))/K(-1);
    [name='Definition capital per capita growth rate']
    g_K_per_capita=(K/L-K(-1)/L(-1))/(K(-1)/L(-1)); 
    [name='Definition capital growth rate']
    g_K_intensive=(K/(A*L)-K(-1)/(A(-1)*L(-1)))/(K(-1)/(A(-1)*L(-1))); 
    [name='Definition aggregate output growth rate']
    g_Y_aggregate=(Y-Y(-1))/Y(-1);
    [name='Definition output per capita growth rate']
    g_Y_per_capita=(Y/L-Y(-1)/L(-1))/(Y(-1)/L(-1)); 
    [name='Definition output growth rate']
    g_Y_intensive=(Y/(A*L)-Y(-1)/(A(-1)*L(-1)))/(Y(-1)/(A(-1)*L(-1))); 
end;

initval;
    A=1*(1+g)^0; 
    L=1*(1+n)^0; 
    
    
    K=0.9*(A*L)*(1+n)*(1+g)*((1/beta*(1+n)*(1+g)-(1-delta))/(alpha))^(1/(alpha-1)); 
    
    
    Y=(K/(1+n+g+n*g))^alpha*(A*L)^(1-alpha); 
    invest=(1-(1-delta)/(1+n+g+n*g))*K;
    C=Y-invest;
    log_Y=log(Y);
    log_C=log(C);
    log_invest=log(invest);
    log_K=log(K);
    g_K_aggregate=n+g+n*g;
    g_K_per_capita=g; 
    g_K_intensive=0; 
    g_Y_aggregate=n+g+n*g;
    g_Y_per_capita=g; 
    g_Y_intensive=0; 
end;
