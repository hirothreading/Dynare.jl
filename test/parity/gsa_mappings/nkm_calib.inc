irf_calibration(relative_irf);
pi(1:3), epsi, -;
yg(1), epsi, [-60, -20];
end;
moment_calibration;
pi, inom(-2:2), [0.2, 1];
yg, yg(1), [-0.2, 0.1];
yg, yg(2), -;
end;
