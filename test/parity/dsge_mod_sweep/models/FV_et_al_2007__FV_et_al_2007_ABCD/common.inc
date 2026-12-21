// Reduced copy of test/models/DSGE_mod/FV_et_al_2007/FV_et_al_2007_ABCD.mod, written by make_models.py; do not edit.
// What was dropped: reduction.txt.

var y c y_m_c;

varexo w;

parameters R sigma_w;

sigma_w=1;

R= 1.2;

model;
c=c(-1)+sigma_w*(1-R^(-1))*w;
y_m_c=-c(-1)+sigma_w*R^(-1)*w;
y_m_c=y-c;
end;

steady_state_model;
c=0;
y=0;
y_m_c=0;
end;

shocks;
    var w=1;
end;
