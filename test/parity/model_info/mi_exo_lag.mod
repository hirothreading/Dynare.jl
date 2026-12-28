// model_info of a model whose only lag is an exogenous one (its auxiliary variable, listed with its
// original expression)
var y;
varexo e;
model;
y = .5*y(+1) + e(-1);
end;
