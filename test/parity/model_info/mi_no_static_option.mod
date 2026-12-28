// model_info(block_static) of a model(no_static): no M_.block_structure_stat, the display skipped
var y c;
varexo e;
parameters a;
a = .5;
model(no_static);
y = a*y(-1) + e;
c = .5*y(+1);
end;
