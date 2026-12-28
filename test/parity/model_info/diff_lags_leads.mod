// diff of lags and leads (auxiliary variables diffLag and diffLead) and an expectation, static or not
var y z w v;
varexo e;
model;
y = 0.5*y(-1) + e;
z = diff(y) + diff(y(-1)) + diff(y(-2));
w = 0.5*w(-1) + z;
v = 0.2*w + EXPECTATION(-1)(y(+1));
end;
