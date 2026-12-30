# The Sobol sequence of the sensitivity analysis

`src/gsa/sobol.jl` against the MEX `qmc_sequence` of MATLAB Dynare 7.2. Ported from the source of the MEX, `mex/sources/sobol/` of Dynare's repository (tag 7.2; the install has the
binary only): `sobol.f08` (John Burkardt, Dynare Team; LGPL-3 or later), `gaussian.hh`, `sobol.hh`, `qmc_sequence.cc` (Dynare Team; GPL-3 or later).

- `make_tables.py sobol.f08 > src/gsa/sobol_tables.jl` extracts the numbers of Joe and Kuo (2003). It checks that each of the 1111 dimensions has as many initial direction numbers as the
  degree of its polynomial.
- `make_fixtures.m`, run by `run_matlab.sh`: `points.csv`, up to 200000 uniform points in up to 1111 dimensions, as one number per dimension that depends on all of them, and `values.csv`,
  the numbers for the three types of the function. `timings.txt` is not a fixture.
- `test_gsa_sobol.jl`: the uniform numbers **exactly**; the normal ones and those on a sphere within `1e-13 max(1, |MATLAB|)`.

Fixtures: Mac Pro, MATLAB R2025b, Dynare 7.2 (x86_64); the header of each file says so.

The package Sobol.jl was considered (30 December 2026): it has the numbers of Joe and Kuo (2008) and gives other points from the third dimension on, so MATLAB's default sample could not be
reproduced with it.

What MATLAB does wrong, not reproduced: the function keeps its state between calls, and a call that goes on from the last point of the call before it (or from a later one) in another
dimension starts from a wrong state (from reading `sobol.f08`; `sensitivity` always starts at point 1, which is safe). A point at the centre of the cube has no projection on the sphere:
`NaN`, in both.
