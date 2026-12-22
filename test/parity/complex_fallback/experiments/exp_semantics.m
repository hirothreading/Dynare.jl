% MATLAB's handling of complex results (facts used by Dynare.jl's complex fallback). Prints one line per fact.
function exp_semantics()
h = -0.5; alpha = 0.36;
a = 0*h^(1-alpha);  fprintf('0*h^(1-alpha), h<0: value %g%+gi, isreal %d\n', real(a), imag(a), isreal(a));
b = h^(1-alpha);    fprintf('h^(1-alpha): %.17g%+.17gi, isreal %d\n', real(b), imag(b), isreal(b));
z = [1+2i, 3];      fprintf('z=[1+2i,3]: isreal(z(2)) %d\n', isreal(z(2)));
w = z(2)*1;         fprintf('z(2)*1: isreal %d\n', isreal(w));
u = -z(2);          fprintf('-z(2): %g%+gi (imag sign %d), isreal %d\n', real(u), imag(u), sign(1/imag(u)), isreal(u));
v = u^0.5;          fprintf('(-z(2))^0.5: %g%+gi\n', real(v), imag(v));
v2 = (-3)^0.5;      fprintf('(-3)^0.5: %g%+gi\n', real(v2), imag(v2));
c = complex(3, 0);  fprintf('complex(3,0): isreal %d; c*2 isreal %d; c+0 isreal %d\n', isreal(c), isreal(c*2), isreal(c+0));
r = zeros(2,1); r(1) = 0*h^0.5; fprintf('array assigned 0*complex: isreal %d\n', isreal(r));
r(2) = h^0.5;       fprintf('array assigned complex: isreal %d\n', isreal(r));
l = log(-2) - log(-2); fprintf('log(-2)-log(-2): isreal %d\n', isreal(l));
x = 0.3*log(-2) + 0.7*log(-2) - log(-2); fprintf('0.3*log(-2)+0.7*log(-2)-log(-2): %g%+gi isreal %d\n', real(x), imag(x), isreal(x));
s = sqrt(-4);       fprintf('sqrt(-4): %g%+gi\n', real(s), imag(s));
q = Inf*(h^0.5);    fprintf('Inf*h^0.5: %g%+gi\n', real(q), imag(q));
k = abs(h^0.5);     fprintf('abs(h^0.5): %.17g\n', k);
g = (h^0.5) > 0;    fprintf('(h^0.5) > 0: %d (compares real parts)\n', g);
m = max(abs([3; 4i])); fprintf('max(abs([3;4i])): %g\n', m);
try, e = erf(h^0.5); fprintf('erf(complex) %g\n', e); catch ME, fprintf('erf(complex): error %s\n', ME.identifier); end
end
