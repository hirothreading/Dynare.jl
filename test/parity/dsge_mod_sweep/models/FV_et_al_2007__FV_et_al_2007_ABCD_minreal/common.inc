// Reduced copy of test/models/DSGE_mod/FV_et_al_2007/FV_et_al_2007_ABCD_minreal.mod, written by make_models.py; do not edit.
// What was dropped: reduction.txt.

var c y_pt s;

varexo w;

parameters R sigma_w;

sigma_w=1;

R= 1.2;

model;
c=c(-1)+sigma_w*(1-R^(-1))*w;
y_pt=sigma_w*w;
s=y_pt-c;
end;

steady_state_model;
c=0;
y_pt=0;
s=0;
end;

shocks;
    var w=1;
end;
