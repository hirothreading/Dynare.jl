// Small model for the test of the complex-arithmetic fallback (test_complex_fallback.jl): at points
// with c < 0, MATLAB's model functions return complex numbers where Julia's real ones raise a
// DomainError. Equation 1: A*c^alpha (the real 0 when A = 0); equation 2: logarithms whose
// imaginary parts cancel up to rounding; equation 3: genuinely complex (sqrt of a negative number);
// equation 4: real.
var y, w, v, c;
varexo A, e;
parameters alpha, rho;
alpha = 0.36;
rho = 0.3;
model;
y = A*c^alpha;
w = log(c) - rho*log(c(-1)) - (1-rho)*log(c(+1)) + e;
v = sqrt(c) + y(+1);
c = 0.9*c(-1) + e;
end;
initval;
c = 1;
y = 1;
A = 1;
end;
