// Reduced copy of test/models/DSGE_mod/Solow_model/Solow_nonstationary.mod, written by make_models.py; do not edit.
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

predetermined_variables K;

varexo  A    ${A}$ (long_name='Labor augmenting technology')
        L    ${L}$ (long_name='Aggregate labor')
    ;

parameters s    ${s}$ (long_name='saving rate')
    alpha       ${\alpha}$ (long_name='capital share production function')
    delta       ${\delta}$ (long_name='depreciation rate')
    n               ${n}$       (long_name='population growth rate')
    g               ${g}$       (long_name='technology growth rate')
    ;

s=0.2;

alpha=0.3;

delta=0.1;

n=0.01;

g=0.02;

model;
    [name='Law of motion capital']
    K(+1)=(1-delta)*K+invest;
    [name='resource constraint']
    invest+C=Y;
    [name='behavioral rule savings']
    C=(1-s)*Y;
    [name='production function']
    Y=K^alpha*(A*L)^(1-alpha);
    [name='Definition log output']
    log_Y=log(Y);
    [name='Definition log consumption']
    log_C=log(C);
    [name='Definition log investment']
    log_invest=log(invest);
    [name='Definition capital decided upon today']
    log_K=log(K(+1));
    [name='Definition aggregate capital growth rate between today and tomorrow']
    g_K_aggregate=(K(+1)-K)/K; 
    [name='Definition capital per capita growth rate between today and tomorrow']
    g_K_per_capita=(K(+1)/L(+1)-K/L)/(K/L); 
    [name='Definition capital growth rate between today and tomorrow ']
    g_K_intensive=(K(+1)/(A(+1)*L(+1))-K/(A*L))/(K/(A*L)); 
    [name='Definition aggregate output growth rate between today and tomorrow']
    g_Y_aggregate=(Y(+1)-Y)/Y; 
    [name='Definition output per capita growth rate between today and tomorrow']
    g_Y_per_capita=(Y(+1)/L(+1)-Y/L)/(Y/L); 
    [name='Definition output growth rate between today and tomorrow ']
    g_Y_intensive=(Y(+1)/(A(+1)*L(+1))-Y/(A*L))/(Y/(A*L)); 
end;

initval;
    A=1*(1+g)^0; 
    L=1*(1+n)^0; 
    
    
    K=0.9*(A*L)*(1+n+g+n*g)*((delta+n+g+n*g)/s)^(1/(alpha-1)); 
    
    
    
    Y=(K/(1+n+g+n*g))^alpha*(A*L)^(1-alpha); 
    C=(1-s)*Y;
    invest=Y-C;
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
