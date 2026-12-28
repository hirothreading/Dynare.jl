function fval = slice_objective(x, name)
% The analytic objectives of replays.txt: minus a log density (Inf where it is zero). test_slice_sampler.jl has the same operations in the
% same order (SL_OBJECTIVES). Hand-written.
global SL_COUNT
SL_COUNT = SL_COUNT + 1;
if SL_COUNT > 20000, error('slice_objective: limit'); end
a = x(1); b = x(2); c = x(3);
q = a*a + 0.5*(b*b) + 2*(c*c) + 0.8*(a*b) - 0.6*(b*c);
switch name
  case 'quadratic'
    fval = q;
  case 'narrow'
    fval = 1000*q;
  case 'wall'          % no solution above 1
    fval = q;
    if a > 1, fval = Inf; end
  case 'flat_edge'     % no solution within 1e-6 of the bounds of the first parameter
    fval = 0.01*q;
    if a > 1 - 1e-6 || a < -1 + 1e-6, fval = Inf; end
  case 'flat_wide_edge' % no solution in a larger distance than the search goes back
    fval = 0.01*q;
    if a > 0.9 || a < -0.9, fval = Inf; end
  case 'island'        % the density at the value 0 of the second parameter is far above its neighbours'
    fval = q;
    if b ~= 0, fval = q + 50; end
    if b > 0.8, fval = q - 1; end
  case 'two_modes'
    fval = min(8*((a - 1)*(a - 1) + (b - 1)*(b - 1) + c*c), 8*((a + 1)*(a + 1) + (b + 1)*(b + 1) + c*c) + 0.5);
end
end
