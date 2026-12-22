# The complex-arithmetic fallback of the model functions

`test_complex_fallback.jl` tests `DFunctions.complex_model_functions` (src/dynare_functions.jl):
when a real evaluation of the generated model functions raises a `DomainError` (the log or a
non-integer power of a negative number), Dynare.jl evaluates the model again in MATLAB's complex
arithmetic, as MATLAB Dynare does, and each caller does what the MATLAB code it ports does with a
complex value (PORTING_STATUS.md, "Complex arithmetic").

- `cplx.mod`: four equations: `A*c^alpha` (MATLAB's real 0 when `A = 0` and `c < 0`), logarithms
  whose imaginary parts cancel, `sqrt(c)` (genuinely complex for `c < 0`), a real one.
- `make_fixtures.m` (run with `./run_matlab.sh`; MATLAB R2026a, Dynare 7.2, Apple M4, 2026-12-22)
  writes `fixtures.csv`: at four points, the residuals and the dense Jacobian of the dynamic and
  static models in MATLAB's arithmetic (real and imaginary parts), and the residuals and Jacobian
  of the MEX file `perfect_foresight_problem` for one period (NaN where it turned a complex value
  into NaN). MATLAB ends with a segmentation violation at exit (status 137) after the MEX file has
  been used: the fixtures are written before.
- Tolerance: 1e-12 relative on the values; the pattern of real values and of NaN exactly.
