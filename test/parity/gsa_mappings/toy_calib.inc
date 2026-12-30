// z has a unit root with UNIT = 1: its moments don't exist, so its restrictions are violated
irf_calibration;
w(1), e, [-a, -0.05];
y(1:2), e, [0.03, 0.2];
end;
moment_calibration;
x, x, [0.005, 0.05];
y, x, [0.9, 1.1];
z, z(-1), [0, 0.99];
end;
