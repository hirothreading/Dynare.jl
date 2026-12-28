// model_info(block_dynamic, incidence) of a model(block) without lags or leads (a single incidence)
var y c;
varexo e;
model(block);
y = .5*c + e;
c = 2 + e;
end;
