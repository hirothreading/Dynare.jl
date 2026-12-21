// Reduced copy of test/models/DSGE_mod/Solow_model/Solow_growth_rate_changes.mod, written by make_models.py; do not edit.
// What was dropped: reduction.txt.

var c           ${c}$ (long_name='consumption (intensive form)')
    k           ${k}$ (long_name='capital (intensive form)')
    y           ${y}$ (long_name='output (intensive form)')
    invest      ${i}$ (long_name='investment (intensive form)')
    log_c       ${\log c}$ (long_name='log consumption (intensive form)')
    log_k       ${\log k}$ (long_name='log capital (intensive form)')
    log_y       ${\log y}$ (long_name='log output (intensive form)')
    log_invest  ${\log i}$ (long_name='log investment (intensive form)')
    g_k_aggregate       ${\Delta K}$ (long_name='Growth rate aggregate capital')
    g_k_per_capita      ${\Delta \tilde k}$ (long_name='Growth rate capital per capita')
    g_k_intensive       ${\Delta k}$ (long_name='Growth rate capital in intensive form')
    ;

predetermined_variables k;

varexo n    ${n}$ (long_name='population growth rate')
       g    ${g}$ (long_name='technology growth rate')
    ;

parameters s    ${s}$ (long_name='saving rate')
    alpha       ${\alpha}$ (long_name='capital share production function')
    delta       ${\delta}$ (long_name='depreciation rate')
    n_initial   ${n_0}$ (long_name='initial population growth rate')
    g_initial   ${g_0}$ (long_name='initial technology growth rate')
    ;

s=0.2;

alpha=0.3;

delta=0.1;

n_initial=0.01;

g_initial=0.02;

model;
[name='Law of motion capital']
(1+n+g+n*g)*k(+1)=(1-delta)*k+invest;
[name='resource constraint']
invest+c=y;
[name='behavioral rule savings']
c=(1-s)*y;
[name='production function']
y=k^alpha;
[name='Definition log output']
log_y=log(y);
[name='Definition log consumption']
log_c=log(c);
[name='Definition log investment']
log_invest=log(invest);
[name='Definition capital decided upon today']
log_k=log(k(+1));
[name='Definition capital growth rate between today and tomorrow ']
g_k_intensive=log(k(+1))-log(k); 
[name='Definition capital per capita growth rate between today and tomorrow']
g_k_per_capita=g_k_intensive+g; 
[name='Definition aggregate capital growth rate between today and tomorrow']
g_k_aggregate=g_k_intensive+g+n; 
end;

initval;
        g=g_initial;
        n=n_initial;
        k=((delta+n+g_initial+n*g_initial)/s)^(1/(alpha-1));
        y=k^alpha;
        c=(1-s)*y;
        invest=y-c;
        log_y=log(y);
        log_c=log(c);
        log_invest=log(invest);
        log_k=log(k);
        g_k_intensive=0;
        g_k_per_capita=g_k_intensive+g; 
        g_k_aggregate=g_k_intensive+g+n;
    end;
