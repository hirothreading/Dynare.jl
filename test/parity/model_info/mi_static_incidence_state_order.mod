// model_info(block_static, incidence) of a model whose state variables (in declaration order) are in
// blocks of decreasing order: Dynare 6.5's walk over the blocks of the state variables does not
// start again for each one and passes the last block
var x y;
varexo e;
model;
x = 0.5*x(-1) + y;
y = 0.9*y(-1) + e;
end;
