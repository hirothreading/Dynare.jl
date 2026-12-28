// model_info(block_dynamic) of a model whose dynamic model has no block decomposition (x never in
// the current period: no normalization), so no M_.block_structure: Dynare 7.2 skips the display,
// 6.5 (its test of M_.block_structure inverted) reads the missing field
var y x;
varexo e;
model;
y = 0.5*y(+1) + 0.2*y(-1) + x(-1) + e;
x(-1) = 0.9*y(-1) + 0.1*y;
end;
