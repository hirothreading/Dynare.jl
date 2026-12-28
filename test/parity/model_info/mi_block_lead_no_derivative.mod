// model_info(block_dynamic) of a model(block) whose only lead is inside steady_state(): the largest
// lead counted, but no derivative with respect to it (no incidence of the lead)
var y c;
varexo e;
model(block);
y = .5*y(-1) + e + steady_state(c(+1));
c = 2*y;
end;
