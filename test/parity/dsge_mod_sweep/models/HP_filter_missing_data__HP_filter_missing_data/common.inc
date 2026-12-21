// Reduced copy of test/models/DSGE_mod/HP_filter_missing_data/HP_filter_missing_data.mod, written by make_models.py; do not edit.
// What was dropped: reduction.txt.

var y   (long_name='observed data') 
    g   (long_name='trend') 
    ;

varexo v (long_name='cyclical component')
    c (long_name='cyclical component')
    ;

parameters lambda (long_name='smoothing parameter')
    ;

lambda=1600;

model(linear);
    [name='observation equation']
    y=g+sqrt(lambda)*c;
    [name='evolution of trend']
    g-g(-1)=g(-1)-g(-2)+v;
end;

steady_state_model;
y=1;
g=1;
end;

shocks;
    var v=1;
    var c=1;
end;
