function [value, info, exit_flag, unused, unused2] = quadratic(x)
% A function whose gradient is known, with the first five outputs of dsge_likelihood.
value = x(1)*x(2) + x(2)*x(3) + x(1)*x(3);
info = 0;
exit_flag = 1;
unused = [];
unused2 = [];
end
