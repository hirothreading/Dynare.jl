// model_info of a model with variables declared var(log): their auxiliary variables (log transform), one
// with a lag, one purely static (w)
var(log) y w;
var c;
varexo e;
model;
y = 0.5*y(-1) + e + 1;
c = y + c(+1)*0.5;
w = 2 + e;
end;
