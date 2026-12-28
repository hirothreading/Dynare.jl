// model_info of a model with auxiliary variables: diff operators (purely static ones among them), leads
// of an endogenous and an exogenous variable beyond one
var y z w;
varexo e;
model;
y = .5*y(-1) + e + 1;
z = diff(log(y)) + diff(y(-1));
w = y(+2) + e(+2);
end;
initval;
y = 2;
end;
