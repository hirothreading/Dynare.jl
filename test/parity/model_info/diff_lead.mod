// diff of leads
var y z;
varexo e;
model;
y = 0.5*y(-1) + e;
z = 0.5*z(-1) + diff(y(+2)) + diff(y(+1)) + diff(y);
end;
