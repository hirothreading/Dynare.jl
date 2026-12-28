// model_info of a model whose every variable appears with a lag or a lead: no purely static variable
var x y;
varexo e;
model;
x = .5*x(-1) + e;
y = .9*y(+1) + x(-1);
end;
